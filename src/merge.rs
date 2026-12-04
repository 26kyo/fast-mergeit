//! Two-tier streaming N-way EIGENSTRAT / PACKEDANCESTRYMAP merger,
//! bit-accurate with AdmixTools v7.0.2 `mergeit`.

use crate::checkmatch::{checkmatch, flip_geno, MatchHistogram};
use crate::eig::{
    check_x_val, is_packed_file, load_indivs, load_snps_full, packed_rlen, parse_snp_line,
    scan_gpos, snp_sort_key, write_ind_file, write_snp_line, DatasetSpec, GenoReader, GenoRow,
    GenoWriter, Indiv, OutputFormat, SnpLine, IO_BUF_SIZE,
};
use crate::hash::{hash_step, hasharr, IdIndex, SnpIdArena};
use std::collections::HashSet;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::PathBuf;

#[derive(Debug, Clone)]
pub struct MergeConfig {
    pub inputs: Vec<DatasetSpec>,
    pub geno_out: PathBuf,
    pub snp_out: PathBuf,
    pub ind_out: PathBuf,
    pub format: OutputFormat,
    pub docheck: bool,
    pub strandcheck: bool,
    pub polarmode: bool,
    pub phasedmode: bool,
    pub malexhet: bool,
    pub allowdups: bool,
    pub hashcheck: bool,
    pub numchrom: i32,
    pub xchrom: Option<i32>,
    pub verbose: bool,
}

#[derive(Debug, Clone)]
pub struct MergeStats {
    pub num_snps_input: Vec<usize>,
    pub num_snps_output: usize,
    pub num_indivs_output: usize,
    pub histogram: MatchHistogram,
    pub used_fast_tier1: bool,
}

#[derive(Clone, Copy)]
struct KeptIndiv {
    dataset_idx: usize,
    local_idx: usize,
}

struct PreparedIndivs {
    raw_per_ds: Vec<Vec<Indiv>>,
    kept: Vec<KeptIndiv>,
    kept_per_ds: Vec<Vec<(usize, u8)>>, // (local_idx, gender)
    all_inputs_no_ignore: bool,
    has_males: bool,
    ihash: i32,
}

fn prepare_indivs(cfg: &MergeConfig) -> Result<PreparedIndivs, String> {
    let n_ds = cfg.inputs.len();
    let mut raw_per_ds = Vec::with_capacity(n_ds);
    let mut seen_active: HashSet<String> = HashSet::new();
    let mut kept = Vec::new();
    let mut kept_per_ds = vec![Vec::new(); n_ds];
    let mut all_inputs_no_ignore = true;
    let mut has_males = false;

    for (ds_idx, spec) in cfg.inputs.iter().enumerate() {
        let mut inds = load_indivs(&spec.ind)?;
        for (local_idx, ind) in inds.iter_mut().enumerate() {
            if ds_idx > 0 && seen_active.contains(&ind.id) {
                if !cfg.allowdups {
                    return Err(format!("dup ind: {}", ind.id));
                }
                if !ind.ignore {
                    ind.ignore = true;
                }
            }
            if !ind.ignore {
                seen_active.insert(ind.id.clone());
                if ind.gender == b'M' {
                    has_males = true;
                }
                kept.push(KeptIndiv {
                    dataset_idx: ds_idx,
                    local_idx,
                });
                kept_per_ds[ds_idx].push((local_idx, ind.gender));
            } else {
                all_inputs_no_ignore = false;
            }
        }
        raw_per_ds.push(inds);
    }

    let kept_refs: Vec<&Indiv> = kept
        .iter()
        .map(|k| &raw_per_ds[k.dataset_idx][k.local_idx])
        .collect();
    let ihash = hasharr(kept_refs.iter().map(|i| i.id.as_bytes()));
    write_ind_file(&cfg.ind_out, &kept_refs)?;

    Ok(PreparedIndivs {
        raw_per_ds,
        kept,
        kept_per_ds,
        all_inputs_no_ignore,
        has_males,
        ihash,
    })
}

pub fn merge_datasets(cfg: &MergeConfig) -> Result<MergeStats, String> {
    if cfg.inputs.len() < 2 {
        return Err("at least 2 input datasets are required".to_string());
    }
    let inds = prepare_indivs(cfg)?;

    if cfg.xchrom.is_none() {
        if let Some(stats) = try_tier1_lockstep(cfg, &inds)? {
            return Ok(stats);
        }
    }

    run_tier2_indexed(cfg, &inds)
}

struct PackedHeaderMeta {
    xnind: usize,
    xnsnp: usize,
    xihash: i32,
    xshash: i32,
}

fn read_packed_header(path: &PathBuf, nind: usize) -> Result<Option<PackedHeaderMeta>, String> {
    if !is_packed_file(path)? {
        return Ok(None);
    }
    let mut f = File::open(path).map_err(|e| format!("cannot open {}: {e}", path.display()))?;
    let rlen = packed_rlen(nind);
    let mut hdr = vec![0u8; rlen];
    f.read_exact(&mut hdr)
        .map_err(|e| format!("(inpack) bad header read in {}: {e}", path.display()))?;
    let end = hdr.iter().position(|&b| b == 0).unwrap_or(hdr.len());
    let s = std::str::from_utf8(&hdr[..end])
        .map_err(|_| format!("invalid GENO header in {}", path.display()))?;
    let parts: Vec<&str> = s.split_whitespace().collect();
    if parts.len() < 5 || parts[0] != "GENO" {
        return Err(format!("malformed GENO header in {}", path.display()));
    }
    Ok(Some(PackedHeaderMeta {
        xnind: parts[1].parse().unwrap_or(0),
        xnsnp: parts[2].parse().unwrap_or(0),
        xihash: u32::from_str_radix(parts[3], 16).unwrap_or(0) as i32,
        xshash: u32::from_str_radix(parts[4], 16).unwrap_or(0) as i32,
    }))
}

#[inline]
fn next_snp_record<R: BufRead>(
    reader: &mut R,
    buf: &mut String,
    numchrom: i32,
    row_counter: &mut usize,
) -> Result<Option<SnpLine>, String> {
    loop {
        buf.clear();
        let n = reader
            .read_line(buf)
            .map_err(|e| format!("snp read error: {e}"))?;
        if n == 0 {
            return Ok(None);
        }
        if let Some(snp) = parse_snp_line(buf, numchrom, *row_counter)? {
            *row_counter += 1;
            return Ok(Some(snp));
        }
    }
}

/// Tier 1: O(1)-RAM lockstep streaming fast path when all N inputs are row-aligned and sorted.
/// Returns `Ok(None)` cleanly without side effects (Tier 2 overwrites output files).
fn try_tier1_lockstep(
    cfg: &MergeConfig,
    inds: &PreparedIndivs,
) -> Result<Option<MergeStats>, String> {
    let n_ds = cfg.inputs.len();

    // Pre-scan gpos like C `readsnpdata`: all-zero gpos => gpos = 1e-8*physpos and (sticky) gpos
    // joins the sort key; cM input (gpos > 100) needs Morgan conversion => Tier 2.
    let mut derive_gpos = Vec::with_capacity(n_ds);
    let mut gdis_in_key = Vec::with_capacity(n_ds);
    let mut sticky = false;
    for spec in &cfg.inputs {
        let (maxg, over_100, rows) = scan_gpos(&spec.snp)?;
        if over_100 || rows == 0 {
            return Ok(None);
        }
        let derive = maxg <= 0.00001;
        sticky |= derive;
        derive_gpos.push(derive);
        gdis_in_key.push(sticky);
    }

    let mut snp_readers = Vec::with_capacity(n_ds);
    let mut geno_readers = Vec::with_capacity(n_ds);
    let mut packed_metas: Vec<Option<PackedHeaderMeta>> = Vec::with_capacity(n_ds);

    for (ds_idx, spec) in cfg.inputs.iter().enumerate() {
        let sf = File::open(&spec.snp)
            .map_err(|e| format!("cannot open {}: {e}", spec.snp.display()))?;
        snp_readers.push(BufReader::with_capacity(IO_BUF_SIZE, sf));

        let raw_inds = &inds.raw_per_ds[ds_idx];
        let pmeta = read_packed_header(&spec.geno, raw_inds.len())?;
        if let (true, Some(meta)) = (cfg.hashcheck, &pmeta) {
            if meta.xnind != raw_inds.len() {
                return Err(format!(
                    "OOPS number of individuals {} != {} in {}",
                    raw_inds.len(),
                    meta.xnind,
                    spec.geno.display()
                ));
            }
            let ds_ihash = hasharr(raw_inds.iter().map(|i| i.id.as_bytes()));
            if meta.xihash != ds_ihash {
                return Err(format!(
                    "OOPS indiv file has changed since genotype file was created: {}",
                    spec.geno.display()
                ));
            }
        }
        packed_metas.push(pmeta);
        // Open without upfront snp hashcheck; we verify xnsnp/xshash at EOF!
        geno_readers.push(GenoReader::open(&spec.geno, raw_inds, None, false)?);
    }

    let all_ascii_in = geno_readers.iter().all(|g| !g.is_packed());
    let fast_ascii_copy =
        all_ascii_in && cfg.format == OutputFormat::Eigenstrat && inds.all_inputs_no_ignore;

    let snp_file = File::create(&cfg.snp_out)
        .map_err(|e| format!("cannot create {}: {e}", cfg.snp_out.display()))?;
    let mut snp_writer = BufWriter::with_capacity(IO_BUF_SIZE, snp_file);
    let mut geno_writer = GenoWriter::create(
        &cfg.geno_out,
        cfg.format,
        inds.kept.len(),
        inds.ihash,
        None,
    )?;

    let mut line_bufs = vec![String::new(); n_ds];
    let mut row_counts = vec![0usize; n_ds];
    let mut prev_keys: Vec<(i32, i64, i64)> = vec![(i32::MIN, i64::MIN, i64::MIN); n_ds];
    let mut in_shashes = vec![0i32; n_ds];
    let mut in_nsnps = vec![0usize; n_ds];
    let mut out_shash = 0i32;
    let mut out_nsnps = 0usize;
    let mut hist = MatchHistogram::default();

    let mut scratch_ascii: Vec<u8> = Vec::with_capacity(inds.kept.len());
    let mut flips = vec![false; n_ds];

    loop {
        let mut first_opt: Option<SnpLine> = None;
        let mut eof_count = 0usize;

        for ds_idx in 0..n_ds {
            let opt = next_snp_record(
                &mut snp_readers[ds_idx],
                &mut line_bufs[ds_idx],
                cfg.numchrom,
                &mut row_counts[ds_idx],
            )?;
            match opt {
                None => eof_count += 1,
                Some(mut s) => {
                    if derive_gpos[ds_idx] {
                        s.genpos = 1.0e-8 * s.physpos;
                    }
                    let key = snp_sort_key(&s, gdis_in_key[ds_idx]);
                    if key < prev_keys[ds_idx] {
                        // Unsorted .snp triggers ipsortit in C; fall back to Tier 2
                        return Ok(None);
                    }
                    prev_keys[ds_idx] = key;
                    if !s.ignore {
                        in_shashes[ds_idx] = hash_step(in_shashes[ds_idx], s.id.as_bytes());
                        in_nsnps[ds_idx] += 1;
                    }

                    if ds_idx == 0 {
                        first_opt = Some(s);
                    } else if let Some(ref mut s1) = first_opt {
                        if s1.id != s.id {
                            return Ok(None);
                        }
                        if s.ignore {
                            s1.ignore = true;
                        }
                        if !s1.ignore {
                            let code = checkmatch(
                                &mut s1.alleles,
                                s.alleles,
                                cfg.docheck,
                                cfg.strandcheck,
                                cfg.polarmode,
                            );
                            hist.record(code);
                            if code <= 0 {
                                s1.ignore = true;
                            }
                            flips[ds_idx] = code == 2;
                        }
                    } else {
                        // Earlier reader hit EOF while this one did not
                        return Ok(None);
                    }
                }
            }
        }

        if eof_count == n_ds {
            break;
        }
        if eof_count != 0 {
            return Ok(None);
        }

        let s1 = first_opt.expect("all N readers yielded a SNP");

        // Advance all N geno readers by 1 row even when the SNP is dropped.
        if s1.ignore {
            for gr in &mut geno_readers {
                if gr.next_row()?.is_none() {
                    return Err("unexpected EOF in genotype file".to_string());
                }
            }
            continue;
        }

        let need_x_check = inds.has_males && !cfg.malexhet && s1.chrom == cfg.numchrom + 1;
        let any_flip = flips[1..].iter().any(|&f| f);

        if fast_ascii_copy && !any_flip && !need_x_check {
            scratch_ascii.clear();
            for gr in &mut geno_readers {
                let row = gr
                    .next_row()?
                    .ok_or_else(|| "unexpected EOF in genotype file".to_string())?;
                if let Some(raw) = row.raw_ascii() {
                    scratch_ascii.extend_from_slice(raw);
                } else {
                    // 'X' enhanced all-missing line in EIGENSTRAT
                    let nind_ds = match row {
                        GenoRow::AllMissing { nind } => nind,
                        _ => unreachable!(),
                    };
                    scratch_ascii.resize(scratch_ascii.len() + nind_ds, b'9');
                }
            }
            geno_writer.write_ascii_line(&scratch_ascii)?;
        } else {
            match cfg.format {
                OutputFormat::Eigenstrat => {
                    scratch_ascii.clear();
                    for (ds_idx, gr) in geno_readers.iter_mut().enumerate() {
                        let row = gr
                            .next_row()?
                            .ok_or_else(|| "unexpected EOF in genotype file".to_string())?;
                        let flip = flips[ds_idx];
                        for &(local_idx, gender) in &inds.kept_per_ds[ds_idx] {
                            let mut g = row.get(local_idx);
                            if need_x_check {
                                g = check_x_val(s1.chrom, cfg.numchrom, gender, g, cfg.malexhet);
                            }
                            if flip {
                                g = flip_geno(g, cfg.phasedmode)?;
                            }
                            scratch_ascii.push(match g {
                                0 => b'0',
                                1 => b'1',
                                2 => b'2',
                                _ => b'9',
                            });
                        }
                    }
                    geno_writer.write_ascii_line(&scratch_ascii)?;
                }
                OutputFormat::PackedAncestryMap => {
                    let row_buf = geno_writer.clear_packed_row();
                    let mut out_pos = 0usize;
                    for (ds_idx, gr) in geno_readers.iter_mut().enumerate() {
                        let row = gr
                            .next_row()?
                            .ok_or_else(|| "unexpected EOF in genotype file".to_string())?;
                        let flip = flips[ds_idx];
                        for &(local_idx, gender) in &inds.kept_per_ds[ds_idx] {
                            let mut g = row.get(local_idx);
                            if need_x_check {
                                g = check_x_val(s1.chrom, cfg.numchrom, gender, g, cfg.malexhet);
                            }
                            if flip {
                                g = flip_geno(g, cfg.phasedmode)?;
                            }
                            let byte_idx = out_pos >> 2;
                            let shift = (3 - (out_pos & 3)) << 1;
                            row_buf[byte_idx] |= g << shift;
                            out_pos += 1;
                        }
                    }
                    geno_writer.commit_packed_row()?;
                }
            }
        }

        write_snp_line(&mut snp_writer, &s1)
            .map_err(|e| format!("snp write error: {e}"))?;
        out_shash = hash_step(out_shash, s1.id.as_bytes());
        out_nsnps += 1;
    }

    // Verify packed header SNP counts/hashes if hashcheck is enabled
    if cfg.hashcheck {
        for (ds_idx, pmeta) in packed_metas.iter().enumerate() {
            if let Some(meta) = pmeta {
                if meta.xnsnp != in_nsnps[ds_idx] {
                    return Err(format!(
                        "OOPS number of SNPs {} != {} in input file: {}",
                        in_nsnps[ds_idx],
                        meta.xnsnp,
                        cfg.inputs[ds_idx].geno.display()
                    ));
                }
                if meta.xshash != in_shashes[ds_idx] {
                    return Err(format!(
                        "OOPS snp file has changed since genotype file was created: {}",
                        cfg.inputs[ds_idx].geno.display()
                    ));
                }
            }
        }
    }

    snp_writer
        .flush()
        .map_err(|e| format!("snp flush error: {e}"))?;
    let final_shash = if cfg.format == OutputFormat::PackedAncestryMap {
        Some(out_shash)
    } else {
        None
    };
    geno_writer.finish(final_shash)?;

    Ok(Some(MergeStats {
        num_snps_input: row_counts,
        num_snps_output: out_nsnps,
        num_indivs_output: inds.kept.len(),
        histogram: hist,
        used_fast_tier1: true,
    }))
}

/// Compact per-SNP metadata for P1 in Tier 2 (avoids heap String allocation per SNP).
struct P1SnpMeta {
    chrom: i32,
    chrmode: bool,
    genpos: f64,
    physpos: f64,
    alleles: [u8; 2],
    ignore: bool,
    input_row: u32,
}

/// Compact 2-bit packed in-memory storage for a non-monotonic dataset (kept SNPs × kept indivs only).
struct MemPackedGeno {
    data: Vec<u8>,
    rlen: usize,
}

impl MemPackedGeno {
    fn load(
        reader: &mut GenoReader,
        total_src_snps: usize,
        src_row_to_out_rank: &[u32], // len = total_src_snps, u32::MAX if unused
        n_kept_out: usize,
        kept_inds: &[(usize, u8)],
        chroms: &[i32],
        numchrom: i32,
        malexhet: bool,
        has_males: bool,
    ) -> Result<Self, String> {
        let rlen = ((kept_inds.len() * 2).div_ceil(8)).max(1);
        let mut data = vec![0u8; n_kept_out * rlen];

        for (_src_row, &out_rank) in src_row_to_out_rank.iter().enumerate().take(total_src_snps) {
            if out_rank == u32::MAX {
                reader.skip_rows(1)?;
                continue;
            }
            let row = reader
                .next_row()?
                .ok_or_else(|| "unexpected EOF in genotype file".to_string())?;
            let out_idx = out_rank as usize;
            let chrom = chroms[out_idx];
            let need_x = has_males && !malexhet && chrom == numchrom + 1;
            let base = out_idx * rlen;
            for (k, &(local_idx, gender)) in kept_inds.iter().enumerate() {
                let mut g = row.get(local_idx);
                if need_x {
                    g = check_x_val(chrom, numchrom, gender, g, malexhet);
                }
                data[base + (k >> 2)] |= g << ((3 - (k & 3)) << 1);
            }
        }
        Ok(Self { data, rlen })
    }

    #[inline]
    fn get(&self, out_rank: usize, kept_ind_pos: usize) -> u8 {
        let b = self.data[out_rank * self.rlen + (kept_ind_pos >> 2)];
        (b >> ((3 - (kept_ind_pos & 3)) << 1)) & 3
    }
}

enum Tier2Source {
    Stream {
        reader: GenoReader,
        cur_src_row: usize,
    },
    Memory(MemPackedGeno),
}

/// Tier 2: Compact flat-arena indexed N-way merge with monotonic `.geno` streaming.
fn run_tier2_indexed(cfg: &MergeConfig, inds: &PreparedIndivs) -> Result<MergeStats, String> {
    let n_ds = cfg.inputs.len();
    let mut num_snps_input = Vec::with_capacity(n_ds);

    // 1. Load P1 SNPs (normalized + sorted identically to C `getsnps`)
    let mut gdis_in_key = false;
    let (p1_snps, p1_ordered) = load_snps_full(&cfg.inputs[0].snp, cfg.numchrom, &mut gdis_in_key)?;
    let n1 = p1_snps.len();
    num_snps_input.push(n1);

    let mut arena = SnpIdArena::with_capacity(n1);
    let mut p1_meta = Vec::with_capacity(n1);
    let p1_need_hash = cfg.hashcheck && is_packed_file(&cfg.inputs[0].geno)?;
    let mut p1_in_nsnp = 0usize;
    let mut p1_in_shash = 0i32;

    for s in p1_snps {
        arena.push(s.id.as_bytes());
        let mut ignore = s.ignore;
        if p1_need_hash && !s.ignore {
            p1_in_nsnp += 1;
            p1_in_shash = hash_step(p1_in_shash, s.id.as_bytes());
        }
        if let Some(xc) = cfg.xchrom {
            if s.chrom != xc {
                ignore = true;
            }
        }
        p1_meta.push(P1SnpMeta {
            chrom: s.chrom,
            chrmode: s.chrmode,
            genpos: s.genpos,
            physpos: s.physpos,
            alleles: s.alleles,
            ignore,
            input_row: s.input_row as u32,
        });
    }

    let id_index = IdIndex::build(&arena);

    // match_rows[k][p1_idx] = src_row in dataset k (for k >= 1), u32::MAX if absent
    let mut match_rows: Vec<Vec<u32>> = (0..n_ds)
        .map(|k| {
            if k == 0 {
                Vec::new()
            } else {
                vec![u32::MAX; n1]
            }
        })
        .collect();
    // flip_flags[k][p1_idx] = true if dataset k must flip alleles at p1_idx
    let mut flip_flags: Vec<Vec<bool>> = (0..n_ds)
        .map(|k| {
            if k == 0 {
                Vec::new()
            } else {
                vec![false; n1]
            }
        })
        .collect();

    let mut hist = MatchHistogram::default();
    let mut ds_total_snps: Vec<usize> = Vec::with_capacity(n_ds);
    ds_total_snps.push(n1);
    let mut ds_snp_ordered: Vec<bool> = vec![p1_ordered];
    // For packed hashcheck on k >= 1, keep raw input SNP IDs only if packed + hashcheck
    let mut ds_hash_expected: Vec<Option<(usize, i32)>> = vec![
        if p1_need_hash {
            Some((p1_in_nsnp, p1_in_shash))
        } else {
            None
        },
    ];

    // 2. Match datasets 1..N against P1
    for ds_idx in 1..n_ds {
        let (snps_k, ordered_k) =
            load_snps_full(&cfg.inputs[ds_idx].snp, cfg.numchrom, &mut gdis_in_key)?;
        let nk = snps_k.len();
        num_snps_input.push(nk);
        ds_total_snps.push(nk);
        ds_snp_ordered.push(ordered_k);

        let need_hash = cfg.hashcheck && is_packed_file(&cfg.inputs[ds_idx].geno)?;
        let mut k_in_nsnp = 0usize;
        let mut k_in_shash = 0i32;

        for sk in snps_k {
            if need_hash && !sk.ignore {
                k_in_nsnp += 1;
                k_in_shash = hash_step(k_in_shash, sk.id.as_bytes());
            }
            if sk.ignore {
                continue;
            }
            if let Some(xc) = cfg.xchrom {
                if sk.chrom != xc {
                    continue;
                }
            }
            if let Some(p1_idx) = id_index.find(&arena, sk.id.as_bytes()) {
                let m1 = &mut p1_meta[p1_idx];
                if m1.ignore {
                    continue;
                }
                let code = checkmatch(
                    &mut m1.alleles,
                    sk.alleles,
                    cfg.docheck,
                    cfg.strandcheck,
                    cfg.polarmode,
                );
                hist.record(code);
                if code == 1 {
                    match_rows[ds_idx][p1_idx] = sk.input_row as u32;
                    flip_flags[ds_idx][p1_idx] = false;
                } else if code == 2 {
                    match_rows[ds_idx][p1_idx] = sk.input_row as u32;
                    flip_flags[ds_idx][p1_idx] = true;
                } else {
                    m1.ignore = true;
                }
            }
        }
        ds_hash_expected.push(if need_hash {
            Some((k_in_nsnp, k_in_shash))
        } else {
            None
        });
    }

    drop(id_index);

    // 3. Collect kept output SNPs (where P1 not ignored AND present in all k >= 1)
    let mut kept_p1_indices = Vec::new();
    for p1_idx in 0..n1 {
        if p1_meta[p1_idx].ignore {
            continue;
        }
        if (1..n_ds).all(|k| match_rows[k][p1_idx] != u32::MAX) {
            kept_p1_indices.push(p1_idx);
        }
    }

    let n_kept = kept_p1_indices.len();

    // 4. Write .snp & compute output shash
    let mut out_shash = 0i32;
    {
        let snp_file = File::create(&cfg.snp_out)
            .map_err(|e| format!("cannot create {}: {e}", cfg.snp_out.display()))?;
        let mut snp_w = BufWriter::with_capacity(IO_BUF_SIZE, snp_file);
        for &p1_idx in &kept_p1_indices {
            let m = &p1_meta[p1_idx];
            let id_str = std::str::from_utf8(arena.get(p1_idx))
                .map_err(|_| "invalid UTF-8 in SNP ID".to_string())?;
            let sl = SnpLine {
                id: id_str.to_string(),
                chrom: m.chrom,
                chrmode: m.chrmode,
                genpos: m.genpos,
                physpos: m.physpos,
                alleles: m.alleles,
                ignore: false,
                input_row: m.input_row as usize,
            };
            write_snp_line(&mut snp_w, &sl).map_err(|e| format!("snp write error: {e}"))?;
            out_shash = hash_step(out_shash, arena.get(p1_idx));
        }
        snp_w.flush().map_err(|e| format!("snp flush error: {e}"))?;
    }

    // 5. Open / load each dataset's .geno (stream monotonic datasets, pack non-monotonic ones)
    let kept_chroms: Vec<i32> = kept_p1_indices.iter().map(|&i| p1_meta[i].chrom).collect();
    let mut sources: Vec<Tier2Source> = Vec::with_capacity(n_ds);

    for ds_idx in 0..n_ds {
        let mut is_mono = true;
        let mut prev: i64 = -1;
        for &p1_idx in &kept_p1_indices {
            let r = if ds_idx == 0 {
                p1_meta[p1_idx].input_row
            } else {
                match_rows[ds_idx][p1_idx]
            } as i64;
            if r <= prev {
                is_mono = false;
                break;
            }
            prev = r;
        }

        let mut reader = GenoReader::open(
            &cfg.inputs[ds_idx].geno,
            &inds.raw_per_ds[ds_idx],
            ds_hash_expected[ds_idx],
            cfg.hashcheck,
        )?;

        if reader.is_packed() && !ds_snp_ordered[ds_idx] {
            // Note: AdmixTools `inpack` fails with failorder() if pordercheck && !snpordered
            return Err(format!(
                "packed input .snp is not ordered: {}",
                cfg.inputs[ds_idx].snp.display()
            ));
        }

        if is_mono {
            sources.push(Tier2Source::Stream {
                reader,
                cur_src_row: 0,
            });
        } else {
            let total = ds_total_snps[ds_idx];
            let mut src_to_out = vec![u32::MAX; total];
            for (out_rank, &p1_idx) in kept_p1_indices.iter().enumerate() {
                let r = if ds_idx == 0 {
                    p1_meta[p1_idx].input_row as usize
                } else {
                    match_rows[ds_idx][p1_idx] as usize
                };
                src_to_out[r] = out_rank as u32;
            }
            let mem = MemPackedGeno::load(
                &mut reader,
                total,
                &src_to_out,
                n_kept,
                &inds.kept_per_ds[ds_idx],
                &kept_chroms,
                cfg.numchrom,
                cfg.malexhet,
                inds.has_males,
            )?;
            sources.push(Tier2Source::Memory(mem));
        }
    }

    // 6. Single-pass merge across kept SNPs & write .geno
    let shash_init = if cfg.format == OutputFormat::PackedAncestryMap {
        Some((n_kept, out_shash))
    } else {
        None
    };
    let mut geno_writer = GenoWriter::create(
        &cfg.geno_out,
        cfg.format,
        inds.kept.len(),
        inds.ihash,
        shash_init,
    )?;

    let mut scratch_ascii = Vec::with_capacity(inds.kept.len());

    for (out_rank, &p1_idx) in kept_p1_indices.iter().enumerate() {
        let chrom = p1_meta[p1_idx].chrom;
        let need_x = inds.has_males && !cfg.malexhet && chrom == cfg.numchrom + 1;

        match cfg.format {
            OutputFormat::Eigenstrat => {
                scratch_ascii.clear();
                for ds_idx in 0..n_ds {
                    let flip = ds_idx > 0 && flip_flags[ds_idx][p1_idx];
                    match &mut sources[ds_idx] {
                        Tier2Source::Stream {
                            reader,
                            cur_src_row,
                        } => {
                            let target = if ds_idx == 0 {
                                p1_meta[p1_idx].input_row as usize
                            } else {
                                match_rows[ds_idx][p1_idx] as usize
                            };
                            let delta = target - *cur_src_row;
                            reader.skip_rows(delta)?;
                            let row = reader
                                .next_row()?
                                .ok_or_else(|| "unexpected EOF in genotype file".to_string())?;
                            *cur_src_row = target + 1;
                            for &(local_idx, gender) in &inds.kept_per_ds[ds_idx] {
                                let mut g = row.get(local_idx);
                                if need_x {
                                    g = check_x_val(chrom, cfg.numchrom, gender, g, cfg.malexhet);
                                }
                                if flip {
                                    g = flip_geno(g, cfg.phasedmode)?;
                                }
                                scratch_ascii.push(match g {
                                    0 => b'0',
                                    1 => b'1',
                                    2 => b'2',
                                    _ => b'9',
                                });
                            }
                        }
                        Tier2Source::Memory(mem) => {
                            for k in 0..inds.kept_per_ds[ds_idx].len() {
                                let mut g = mem.get(out_rank, k);
                                if flip {
                                    g = flip_geno(g, cfg.phasedmode)?;
                                }
                                scratch_ascii.push(match g {
                                    0 => b'0',
                                    1 => b'1',
                                    2 => b'2',
                                    _ => b'9',
                                });
                            }
                        }
                    }
                }
                geno_writer.write_ascii_line(&scratch_ascii)?;
            }
            OutputFormat::PackedAncestryMap => {
                let row_buf = geno_writer.clear_packed_row();
                let mut out_pos = 0usize;
                for ds_idx in 0..n_ds {
                    let flip = ds_idx > 0 && flip_flags[ds_idx][p1_idx];
                    match &mut sources[ds_idx] {
                        Tier2Source::Stream {
                            reader,
                            cur_src_row,
                        } => {
                            let target = if ds_idx == 0 {
                                p1_meta[p1_idx].input_row as usize
                            } else {
                                match_rows[ds_idx][p1_idx] as usize
                            };
                            let delta = target - *cur_src_row;
                            reader.skip_rows(delta)?;
                            let row = reader
                                .next_row()?
                                .ok_or_else(|| "unexpected EOF in genotype file".to_string())?;
                            *cur_src_row = target + 1;
                            for &(local_idx, gender) in &inds.kept_per_ds[ds_idx] {
                                let mut g = row.get(local_idx);
                                if need_x {
                                    g = check_x_val(chrom, cfg.numchrom, gender, g, cfg.malexhet);
                                }
                                if flip {
                                    g = flip_geno(g, cfg.phasedmode)?;
                                }
                                row_buf[out_pos >> 2] |= g << ((3 - (out_pos & 3)) << 1);
                                out_pos += 1;
                            }
                        }
                        Tier2Source::Memory(mem) => {
                            for k in 0..inds.kept_per_ds[ds_idx].len() {
                                let mut g = mem.get(out_rank, k);
                                if flip {
                                    g = flip_geno(g, cfg.phasedmode)?;
                                }
                                row_buf[out_pos >> 2] |= g << ((3 - (out_pos & 3)) << 1);
                                out_pos += 1;
                            }
                        }
                    }
                }
                geno_writer.commit_packed_row()?;
            }
        }
    }

    geno_writer.finish(None)?;

    Ok(MergeStats {
        num_snps_input,
        num_snps_output: n_kept,
        num_indivs_output: inds.kept.len(),
        histogram: hist,
        used_fast_tier1: false,
    })
}
