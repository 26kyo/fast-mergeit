//! Two-tier streaming N-way EIGENSTRAT / PACKEDANCESTRYMAP merger,
//! bit-accurate with AdmixTools v7.0.2 `mergeit`.

use crate::checkmatch::{checkmatch, flip_geno, MatchHistogram};
use crate::eig::{
    append_ascii_to_ascii, append_packed_to_ascii, buf_has_nonzero_gpos, check_x_val,
    is_all_zero_gpos, is_packed_file, load_indivs, nnint, pack_ascii_bytes, pack_packed_bytes,
    packed_rlen, parse_snp_bytes, snp_sort_key_fields, write_ind_file, write_snp_record,
    DatasetSpec, GenoReader, GenoRow, GenoWriter, Indiv, OutputFormat, RawSnp, GDISMUL, IO_BUF_SIZE,
};
use crate::hash::{hash_step, hasharr, IdIndex, SnpIdArena};
use std::collections::HashSet;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::PathBuf;

const FLIP_BIT: u32 = 0x8000_0000;
const ROW_MASK: u32 = 0x7FFF_FFFF;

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
    ds_no_ignore: Vec<bool>,
    ds_male_positions: Vec<Vec<usize>>,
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
    let mut ds_no_ignore = vec![true; n_ds];
    let mut ds_male_positions = vec![Vec::new(); n_ds];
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
                    ds_male_positions[ds_idx].push(kept_per_ds[ds_idx].len());
                }
                kept.push(KeptIndiv {
                    dataset_idx: ds_idx,
                    local_idx,
                });
                kept_per_ds[ds_idx].push((local_idx, ind.gender));
            } else {
                ds_no_ignore[ds_idx] = false;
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
        ds_no_ignore,
        ds_male_positions,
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

    if let Some(stats) = try_tier1_lockstep(cfg, &inds)? {
        return Ok(stats);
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
fn next_raw_snp<'a, R: BufRead>(
    reader: &mut R,
    buf: &'a mut Vec<u8>,
    numchrom: i32,
) -> Result<Option<RawSnp<'a>>, String> {
    loop {
        buf.clear();
        let n = reader
            .read_until(b'\n', buf)
            .map_err(|e| format!("snp read error: {e}"))?;
        if n == 0 {
            return Ok(None);
        }
        // Check first non-blank line; parse_snp_bytes borrows from `buf`.
        // Use a local check on slice before returning to satisfy the borrow checker.
        let has_snp = parse_snp_bytes(buf, numchrom)?.is_some();
        if has_snp {
            return parse_snp_bytes(buf, numchrom);
        }
    }
}

#[inline]
fn emit_row_to_ascii(
    row: &GenoRow<'_>,
    ds_no_ignore: bool,
    kept_inds: &[(usize, u8)],
    male_positions: &[usize],
    chrom: i32,
    numchrom: i32,
    malexhet: bool,
    need_x: bool,
    flip: bool,
    phasedmode: bool,
    out: &mut Vec<u8>,
) -> Result<(), String> {
    // Match AdmixTools mcio.c: ineigenstrat masks male X hets; inpack does not (cupt->gtypes == NULL).
    let need_x = need_x && matches!(row, GenoRow::Ascii(_));
    if ds_no_ignore && (!flip || !phasedmode) && (!need_x || !phasedmode) {
        let nind_ds = kept_inds.len();
        match row {
            GenoRow::Packed { bytes, .. } => {
                append_packed_to_ascii(bytes, nind_ds, flip, out);
                return Ok(());
            }
            GenoRow::Ascii(ascii) => {
                append_ascii_to_ascii(ascii, nind_ds, flip, male_positions, need_x, out);
                return Ok(());
            }
            GenoRow::AllMissing { .. } => {
                out.resize(out.len() + nind_ds, b'9');
                return Ok(());
            }
        }
    }

    for &(local_idx, gender) in kept_inds {
        let mut g = row.get(local_idx);
        if need_x {
            g = check_x_val(chrom, numchrom, gender, g, malexhet);
        }
        if flip {
            g = flip_geno(g, phasedmode)?;
        }
        out.push(match g {
            0 => b'0',
            1 => b'1',
            2 => b'2',
            _ => b'9',
        });
    }
    Ok(())
}

#[inline]
fn emit_row_to_packed(
    row: &GenoRow<'_>,
    ds_no_ignore: bool,
    kept_inds: &[(usize, u8)],
    chrom: i32,
    numchrom: i32,
    malexhet: bool,
    need_x: bool,
    flip: bool,
    phasedmode: bool,
    row_buf: &mut [u8],
    out_pos: &mut usize,
) -> Result<(), String> {
    // Match AdmixTools mcio.c: ineigenstrat masks male X hets; inpack does not (cupt->gtypes == NULL).
    let need_x = need_x && matches!(row, GenoRow::Ascii(_));
    if ds_no_ignore && !need_x && (!flip || !phasedmode) {
        let nind_ds = kept_inds.len();
        match row {
            GenoRow::Packed { bytes, .. } => {
                pack_packed_bytes(bytes, nind_ds, flip, row_buf, out_pos);
                return Ok(());
            }
            GenoRow::Ascii(ascii) => {
                pack_ascii_bytes(ascii, nind_ds, flip, row_buf, out_pos);
                return Ok(());
            }
            GenoRow::AllMissing { .. } => {
                for _ in 0..nind_ds {
                    let p = *out_pos;
                    row_buf[p >> 2] |= 3 << ((3 - (p & 3)) << 1);
                    *out_pos = p + 1;
                }
                return Ok(());
            }
        }
    }

    for &(local_idx, gender) in kept_inds {
        let mut g = row.get(local_idx);
        if need_x {
            g = check_x_val(chrom, numchrom, gender, g, malexhet);
        }
        if flip {
            g = flip_geno(g, phasedmode)?;
        }
        let p = *out_pos;
        row_buf[p >> 2] |= g << ((3 - (p & 3)) << 1);
        *out_pos = p + 1;
    }
    Ok(())
}

/// Owned snapshot of P1's current row in Tier 1 so `line_bufs` can stay independent.
struct Tier1Snp0 {
    id: [u8; 40],
    id_len: u8,
    chrom: i32,
    chrmode: bool,
    genpos: f64,
    physpos: i64,
    alleles: [u8; 2],
    ignore: bool,
}

impl Tier1Snp0 {
    #[inline]
    fn from_raw(s: RawSnp<'_>) -> Self {
        let mut id = [0u8; 40];
        let len = s.id.len();
        id[..len].copy_from_slice(s.id);
        Self {
            id,
            id_len: len as u8,
            chrom: s.chrom,
            chrmode: s.chrmode,
            genpos: s.genpos,
            physpos: s.physpos,
            alleles: s.alleles,
            ignore: s.ignore,
        }
    }

    #[inline]
    fn id_bytes(&self) -> &[u8] {
        &self.id[..self.id_len as usize]
    }
}

/// Tier 1: O(1)-RAM lockstep streaming fast path when all N inputs are row-aligned and sorted.
/// Checks SNP #1 alignment BEFORE any full-file scan or output creation so Tier 2 fallback is <1 ms.
fn try_tier1_lockstep(
    cfg: &MergeConfig,
    inds: &PreparedIndivs,
) -> Result<Option<MergeStats>, String> {
    let n_ds = cfg.inputs.len();
    let mut snp_readers = Vec::with_capacity(n_ds);
    let mut line_bufs = vec![Vec::with_capacity(256); n_ds];
    let mut first_gpos = vec![0.0_f64; n_ds];

    // 1. Open .snp files and read ONLY row 0 to validate lockstep alignment immediately.
    let mut first_id_0: Option<Vec<u8>> = None;
    for (ds_idx, spec) in cfg.inputs.iter().enumerate() {
        let sf = File::open(&spec.snp)
            .map_err(|e| format!("cannot open {}: {e}", spec.snp.display()))?;
        let mut reader = BufReader::with_capacity(IO_BUF_SIZE, sf);
        let opt = next_raw_snp(&mut reader, &mut line_bufs[ds_idx], cfg.numchrom)?;
        let Some(s) = opt else {
            return Ok(None);
        };
        if s.genpos > 100.0 {
            return Ok(None);
        }
        first_gpos[ds_idx] = s.genpos;
        if ds_idx == 0 {
            first_id_0 = Some(s.id.to_vec());
        } else if first_id_0.as_deref() != Some(s.id) {
            return Ok(None);
        }
        snp_readers.push(reader);
    }

    // 2. Only check all-zero gpos when row 0 actually had gpos <= 0.00001 (0 overhead otherwise!).
    let mut derive_gpos = Vec::with_capacity(n_ds);
    let mut gdis_in_key = Vec::with_capacity(n_ds);
    let mut sticky = false;
    for (ds_idx, spec) in cfg.inputs.iter().enumerate() {
        let derive = if first_gpos[ds_idx] <= 0.00001 {
            if buf_has_nonzero_gpos(snp_readers[ds_idx].buffer()) {
                false
            } else {
                is_all_zero_gpos(&spec.snp)?
            }
        } else {
            false
        };
        sticky |= derive;
        derive_gpos.push(derive);
        gdis_in_key.push(sticky);
    }

    // 3. Open .geno readers & output writers.
    let mut geno_readers = Vec::with_capacity(n_ds);
    let mut packed_metas: Vec<Option<PackedHeaderMeta>> = Vec::with_capacity(n_ds);

    for (ds_idx, spec) in cfg.inputs.iter().enumerate() {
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

    let mut row_counts = vec![0usize; n_ds];
    let mut prev_keys: Vec<(i32, i64, i64)> = vec![(i32::MIN, i64::MIN, i64::MIN); n_ds];
    let mut in_shashes = vec![0i32; n_ds];
    let mut in_nsnps = vec![0usize; n_ds];
    let mut out_shash = 0i32;
    let mut out_nsnps = 0usize;
    let mut hist = MatchHistogram::default();

    let mut scratch_ascii: Vec<u8> = Vec::with_capacity(inds.kept.len());
    let mut flips = vec![false; n_ds];
    let mut use_prefetched = true;

    loop {
        let mut first_opt: Option<Tier1Snp0> = None;
        let mut eof_count = 0usize;

        for ds_idx in 0..n_ds {
            let opt = if use_prefetched {
                parse_snp_bytes(&line_bufs[ds_idx], cfg.numchrom)?
            } else {
                next_raw_snp(&mut snp_readers[ds_idx], &mut line_bufs[ds_idx], cfg.numchrom)?
            };
            match opt {
                None => eof_count += 1,
                Some(mut s) => {
                    row_counts[ds_idx] += 1;
                    if s.genpos > 100.0 {
                        return Ok(None);
                    }
                    if derive_gpos[ds_idx] {
                        s.genpos = 1.0e-8 * (s.physpos as f64);
                    }
                    let key = snp_sort_key_fields(s.chrom, s.genpos, s.physpos, gdis_in_key[ds_idx]);
                    if key < prev_keys[ds_idx] {
                        return Ok(None);
                    }
                    prev_keys[ds_idx] = key;
                    in_shashes[ds_idx] = hash_step(in_shashes[ds_idx], s.id);
                    in_nsnps[ds_idx] += 1;

                    if let Some(xc) = cfg.xchrom {
                        if s.chrom != xc {
                            s.ignore = true;
                        }
                    }

                    if ds_idx == 0 {
                        first_opt = Some(Tier1Snp0::from_raw(s));
                    } else if let Some(ref mut s1) = first_opt {
                        if s1.id_bytes() != s.id {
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
                        return Ok(None);
                    }
                }
            }
        }
        use_prefetched = false;

        if eof_count == n_ds {
            break;
        }
        if eof_count != 0 {
            return Ok(None);
        }

        let s1 = first_opt.expect("all N readers yielded a SNP");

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
                        emit_row_to_ascii(
                            &row,
                            inds.ds_no_ignore[ds_idx],
                            &inds.kept_per_ds[ds_idx],
                            &inds.ds_male_positions[ds_idx],
                            s1.chrom,
                            cfg.numchrom,
                            cfg.malexhet,
                            need_x_check,
                            flips[ds_idx],
                            cfg.phasedmode,
                            &mut scratch_ascii,
                        )?;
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
                        emit_row_to_packed(
                            &row,
                            inds.ds_no_ignore[ds_idx],
                            &inds.kept_per_ds[ds_idx],
                            s1.chrom,
                            cfg.numchrom,
                            cfg.malexhet,
                            need_x_check,
                            flips[ds_idx],
                            cfg.phasedmode,
                            row_buf,
                            &mut out_pos,
                        )?;
                    }
                    geno_writer.commit_packed_row()?;
                }
            }
        }

        write_snp_record(
            &mut snp_writer,
            s1.id_bytes(),
            s1.chrom,
            s1.chrmode,
            s1.genpos,
            s1.physpos,
            s1.alleles,
        )
        .map_err(|e| format!("snp write error: {e}"))?;
        out_shash = hash_step(out_shash, s1.id_bytes());
        out_nsnps += 1;
    }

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

const FLAG_CHRMODE: u8 = 1;
const FLAG_IGNORE: u8 = 2;

/// Compact 24-byte per-SNP metadata for P1 in Tier 2 (no heap `String` per SNP).
#[derive(Clone, Copy)]
struct P1SnpMeta {
    genpos: f64,
    physpos: i64,
    input_row: u32,
    chrom: i16,
    alleles: [u8; 2],
    flags: u8,
}

impl P1SnpMeta {
    #[inline]
    fn chrmode(self) -> bool {
        (self.flags & FLAG_CHRMODE) != 0
    }
    #[inline]
    fn is_ignore(self) -> bool {
        (self.flags & FLAG_IGNORE) != 0
    }
    #[inline]
    fn set_ignore(&mut self) {
        self.flags |= FLAG_IGNORE;
    }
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
        src_row_to_out_rank: &[u32],
        n_kept_out: usize,
        kept_inds: &[(usize, u8)],
        chroms: &[i16],
        numchrom: i32,
        malexhet: bool,
        has_males: bool,
    ) -> Result<Self, String> {
        let rlen = ((kept_inds.len() * 2).div_ceil(8)).max(1);
        let mut data = vec![0u8; n_kept_out * rlen];
        let mask_x = has_males && !malexhet && !reader.is_packed();

        for (_src_row, &out_rank) in src_row_to_out_rank.iter().enumerate().take(total_src_snps) {
            if out_rank == u32::MAX {
                reader.skip_rows(1)?;
                continue;
            }
            let row = reader
                .next_row()?
                .ok_or_else(|| "unexpected EOF in genotype file".to_string())?;
            let out_idx = out_rank as usize;
            let chrom = chroms[out_idx] as i32;
            let need_x = mask_x && chrom == numchrom + 1;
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
    fn row_bytes(&self, out_rank: usize) -> &[u8] {
        let base = out_rank * self.rlen;
        &self.data[base..base + self.rlen]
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
    let mut line_buf = Vec::with_capacity(256);

    // 1. Stream P1 .snp directly into (SnpIdArena, Vec<P1SnpMeta>) without Vec<SnpLine>
    let p1_need_hash = cfg.hashcheck && is_packed_file(&cfg.inputs[0].geno)?;
    let mut p1_in_nsnp = 0usize;
    let mut p1_in_shash = 0i32;

    let mut arena = SnpIdArena::with_capacity(1 << 20);
    let mut p1_meta: Vec<P1SnpMeta> = Vec::with_capacity(1 << 20);
    let mut maxg_p1 = -9999.0_f64;
    let mut usecm_p1 = false;

    {
        let sf = File::open(&cfg.inputs[0].snp)
            .map_err(|e| format!("cannot open {}: {e}", cfg.inputs[0].snp.display()))?;
        let mut reader = BufReader::with_capacity(IO_BUF_SIZE, sf);
        while let Some(s) = next_raw_snp(&mut reader, &mut line_buf, cfg.numchrom)? {
            let row_idx = p1_meta.len();
            assert!(row_idx < ROW_MASK as usize, "too many SNPs in dataset 1");
            if s.genpos > 100.0 {
                usecm_p1 = true;
            }
            if s.genpos > maxg_p1 {
                maxg_p1 = s.genpos;
            }
            if p1_need_hash {
                p1_in_nsnp += 1;
                p1_in_shash = hash_step(p1_in_shash, s.id);
            }
            arena.push(s.id);
            let mut flags = if s.chrmode { FLAG_CHRMODE } else { 0 };
            if s.ignore {
                flags |= FLAG_IGNORE;
            }
            p1_meta.push(P1SnpMeta {
                genpos: s.genpos,
                physpos: s.physpos,
                input_row: row_idx as u32,
                chrom: s.chrom as i16,
                alleles: s.alleles,
                flags,
            });
        }
    }

    if p1_meta.is_empty() {
        return Err(format!("no snps found: {}", cfg.inputs[0].snp.display()));
    }
    let n1 = p1_meta.len();
    num_snps_input.push(n1);

    let mut gdis_in_key = false;
    if maxg_p1 <= 0.00001 {
        gdis_in_key = true;
        for m in &mut p1_meta {
            m.genpos = 1.0e-8 * (m.physpos as f64);
        }
    } else if usecm_p1 {
        for m in &mut p1_meta {
            m.genpos /= 100.0;
        }
    }

    // Check P1 sorted order in-place; allocate & permute only if unsorted.
    let mut prev_p1 = (i32::MIN, i64::MIN, i64::MIN);
    let mut p1_ordered = true;
    for m in &p1_meta {
        let k = snp_sort_key_fields(m.chrom as i32, m.genpos, m.physpos, gdis_in_key);
        if k < prev_p1 {
            p1_ordered = false;
            break;
        }
        prev_p1 = k;
    }

    if !p1_ordered {
        let mut order: Vec<u32> = (0..n1 as u32).collect();
        order.sort_by_key(|&i| {
            let m = &p1_meta[i as usize];
            snp_sort_key_fields(m.chrom as i32, m.genpos, m.physpos, gdis_in_key)
        });
        arena = arena.reorder(&order);
        let mut sorted_meta = Vec::with_capacity(n1);
        for &i in &order {
            sorted_meta.push(p1_meta[i as usize]);
        }
        p1_meta = sorted_meta;
    }

    if let Some(xc) = cfg.xchrom {
        for m in &mut p1_meta {
            if m.chrom as i32 != xc {
                m.set_ignore();
            }
        }
    }

    // Lazy hash index + packed match_u32 (bit 31 = flip, bits 0..30 = src_row, u32::MAX = absent).
    let mut id_index: Option<IdIndex> = None;
    let mut match_u32: Vec<Vec<u32>> = (0..n_ds)
        .map(|k| if k == 0 { Vec::new() } else { vec![u32::MAX; n1] })
        .collect();

    let mut hist = MatchHistogram::default();
    let mut ds_total_snps: Vec<usize> = Vec::with_capacity(n_ds);
    ds_total_snps.push(n1);
    let mut ds_snp_ordered: Vec<bool> = vec![p1_ordered];
    let mut ds_hash_expected: Vec<Option<(usize, i32)>> = vec![
        if p1_need_hash {
            Some((p1_in_nsnp, p1_in_shash))
        } else {
            None
        },
    ];

    // 2. Stream datasets 1..N .snp directly against P1 (zero Vec<SnpLine>)
    for ds_idx in 1..n_ds {
        let need_hash = cfg.hashcheck && is_packed_file(&cfg.inputs[ds_idx].geno)?;
        let mut k_in_nsnp = 0usize;
        let mut k_in_shash = 0i32;

        let mut nk = 0usize;
        let mut maxg_k = -9999.0_f64;
        let mut usecm_k = false;
        let mut prev_no_g = (i32::MIN, i64::MIN, i64::MIN);
        let mut prev_raw_g = (i32::MIN, i64::MIN, i64::MIN);
        let mut prev_cm_g = (i32::MIN, i64::MIN, i64::MIN);
        let mut prev_der_g = (i32::MIN, i64::MIN, i64::MIN);
        let (mut ord_no_g, mut ord_raw_g, mut ord_cm_g, mut ord_der_g) = (true, true, true, true);
        let mut cursor = 0usize;

        let sf = File::open(&cfg.inputs[ds_idx].snp)
            .map_err(|e| format!("cannot open {}: {e}", cfg.inputs[ds_idx].snp.display()))?;
        let mut reader = BufReader::with_capacity(IO_BUF_SIZE, sf);

        while let Some(s) = next_raw_snp(&mut reader, &mut line_buf, cfg.numchrom)? {
            let row_idx = nk;
            assert!(row_idx < ROW_MASK as usize, "too many SNPs in dataset");
            nk += 1;

            if s.genpos > 100.0 {
                usecm_k = true;
            }
            if s.genpos > maxg_k {
                maxg_k = s.genpos;
            }

            if ord_no_g {
                let k0 = (s.chrom, 0, s.physpos);
                if k0 < prev_no_g {
                    ord_no_g = false;
                }
                prev_no_g = k0;
            }
            if ord_raw_g {
                let k1 = (s.chrom, nnint(s.genpos * GDISMUL), s.physpos);
                if k1 < prev_raw_g {
                    ord_raw_g = false;
                }
                prev_raw_g = k1;
            }
            if ord_cm_g {
                let k2 = (s.chrom, nnint((s.genpos / 100.0) * GDISMUL), s.physpos);
                if k2 < prev_cm_g {
                    ord_cm_g = false;
                }
                prev_cm_g = k2;
            }
            if ord_der_g {
                let k3 = (
                    s.chrom,
                    nnint((1.0e-8 * (s.physpos as f64)) * GDISMUL),
                    s.physpos,
                );
                if k3 < prev_der_g {
                    ord_der_g = false;
                }
                prev_der_g = k3;
            }

            if need_hash {
                k_in_nsnp += 1;
                k_in_shash = hash_step(k_in_shash, s.id);
            }
            if s.ignore {
                continue;
            }
            if let Some(xc) = cfg.xchrom {
                if s.chrom != xc {
                    continue;
                }
            }

            let p1_opt = if let Some(idx) = arena.find_near(&mut cursor, s.id) {
                Some(idx)
            } else {
                let tbl = id_index.get_or_insert_with(|| IdIndex::build(&arena));
                let res = tbl.find(&arena, s.id);
                if let Some(idx) = res {
                    cursor = idx + 1;
                }
                res
            };

            if let Some(p1_idx) = p1_opt {
                if ds_idx >= 2 && match_u32[ds_idx - 1][p1_idx] == u32::MAX {
                    continue;
                }
                let m1 = &mut p1_meta[p1_idx];
                if m1.is_ignore() {
                    continue;
                }
                let code = checkmatch(
                    &mut m1.alleles,
                    s.alleles,
                    cfg.docheck,
                    cfg.strandcheck,
                    cfg.polarmode,
                );
                hist.record(code);
                if code == 1 {
                    match_u32[ds_idx][p1_idx] = row_idx as u32;
                } else if code == 2 {
                    match_u32[ds_idx][p1_idx] = (row_idx as u32) | FLIP_BIT;
                } else {
                    m1.set_ignore();
                }
            }
        }

        if nk == 0 {
            return Err(format!("no snps found: {}", cfg.inputs[ds_idx].snp.display()));
        }
        if maxg_k <= 0.00001 {
            gdis_in_key = true;
        }
        let ordered_k = if !gdis_in_key {
            ord_no_g
        } else if maxg_k <= 0.00001 {
            ord_der_g
        } else if usecm_k {
            ord_cm_g
        } else {
            ord_raw_g
        };

        num_snps_input.push(nk);
        ds_total_snps.push(nk);
        ds_snp_ordered.push(ordered_k);
        ds_hash_expected.push(if need_hash {
            Some((k_in_nsnp, k_in_shash))
        } else {
            None
        });
    }

    drop(id_index);

    // 3. Collect kept output SNPs (P1 not ignored AND present in all k >= 1)
    let mut kept_p1_indices: Vec<u32> = Vec::new();
    for p1_idx in 0..n1 {
        if p1_meta[p1_idx].is_ignore() {
            continue;
        }
        if (1..n_ds).all(|k| match_u32[k][p1_idx] != u32::MAX) {
            kept_p1_indices.push(p1_idx as u32);
        }
    }

    let n_kept = kept_p1_indices.len();

    // 4. Write .snp & compute output shash, extracting compact kept arrays before freeing P1 arena/meta
    let mut out_shash = 0i32;
    let mut kept_p1_rows: Vec<u32> = Vec::with_capacity(n_kept);
    let mut kept_chroms: Vec<i16> = Vec::with_capacity(n_kept);
    {
        let snp_file = File::create(&cfg.snp_out)
            .map_err(|e| format!("cannot create {}: {e}", cfg.snp_out.display()))?;
        let mut snp_w = BufWriter::with_capacity(IO_BUF_SIZE, snp_file);
        for &p1_u32 in &kept_p1_indices {
            let p1_idx = p1_u32 as usize;
            let m = p1_meta[p1_idx];
            let id_bytes = arena.get(p1_idx);
            write_snp_record(
                &mut snp_w,
                id_bytes,
                m.chrom as i32,
                m.chrmode(),
                m.genpos,
                m.physpos,
                m.alleles,
            )
            .map_err(|e| format!("snp write error: {e}"))?;
            out_shash = hash_step(out_shash, id_bytes);
            kept_p1_rows.push(m.input_row);
            kept_chroms.push(m.chrom);
        }
        snp_w.flush().map_err(|e| format!("snp flush error: {e}"))?;
    }

    drop(arena);
    drop(p1_meta);

    // 5. Open / load each dataset's .geno (stream monotonic datasets, pack non-monotonic ones)
    let mut sources: Vec<Tier2Source> = Vec::with_capacity(n_ds);

    for ds_idx in 0..n_ds {
        let mut is_mono = true;
        let mut prev: i64 = -1;
        if ds_idx == 0 {
            for &r in &kept_p1_rows {
                let ri = r as i64;
                if ri <= prev {
                    is_mono = false;
                    break;
                }
                prev = ri;
            }
        } else {
            let mvec = &match_u32[ds_idx];
            for &p1_u32 in &kept_p1_indices {
                let ri = (mvec[p1_u32 as usize] & ROW_MASK) as i64;
                if ri <= prev {
                    is_mono = false;
                    break;
                }
                prev = ri;
            }
        }

        let mut reader = GenoReader::open(
            &cfg.inputs[ds_idx].geno,
            &inds.raw_per_ds[ds_idx],
            ds_hash_expected[ds_idx],
            cfg.hashcheck,
        )?;

        if reader.is_packed() && !ds_snp_ordered[ds_idx] {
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
            if ds_idx == 0 {
                for (out_rank, &r) in kept_p1_rows.iter().enumerate() {
                    src_to_out[r as usize] = out_rank as u32;
                }
            } else {
                let mvec = &match_u32[ds_idx];
                for (out_rank, &p1_u32) in kept_p1_indices.iter().enumerate() {
                    let r = (mvec[p1_u32 as usize] & ROW_MASK) as usize;
                    src_to_out[r] = out_rank as u32;
                }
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

    for (out_rank, &p1_u32) in kept_p1_indices.iter().enumerate() {
        let p1_idx = p1_u32 as usize;
        let chrom = kept_chroms[out_rank] as i32;
        let need_x = inds.has_males && !cfg.malexhet && chrom == cfg.numchrom + 1;

        match cfg.format {
            OutputFormat::Eigenstrat => {
                scratch_ascii.clear();
                for ds_idx in 0..n_ds {
                    let (target, flip) = if ds_idx == 0 {
                        (kept_p1_rows[out_rank] as usize, false)
                    } else {
                        let packed = match_u32[ds_idx][p1_idx];
                        ((packed & ROW_MASK) as usize, (packed & FLIP_BIT) != 0)
                    };
                    match &mut sources[ds_idx] {
                        Tier2Source::Stream {
                            reader,
                            cur_src_row,
                        } => {
                            let delta = target - *cur_src_row;
                            reader.skip_rows(delta)?;
                            let row = reader
                                .next_row()?
                                .ok_or_else(|| "unexpected EOF in genotype file".to_string())?;
                            *cur_src_row = target + 1;
                            emit_row_to_ascii(
                                &row,
                                inds.ds_no_ignore[ds_idx],
                                &inds.kept_per_ds[ds_idx],
                                &inds.ds_male_positions[ds_idx],
                                chrom,
                                cfg.numchrom,
                                cfg.malexhet,
                                need_x,
                                flip,
                                cfg.phasedmode,
                                &mut scratch_ascii,
                            )?;
                        }
                        Tier2Source::Memory(mem) => {
                            let nind_ds = inds.kept_per_ds[ds_idx].len();
                            let row = GenoRow::Packed {
                                bytes: mem.row_bytes(out_rank),
                                nind: nind_ds,
                            };
                            emit_row_to_ascii(
                                &row,
                                true,
                                &inds.kept_per_ds[ds_idx],
                                &inds.ds_male_positions[ds_idx],
                                chrom,
                                cfg.numchrom,
                                cfg.malexhet,
                                false, // check_x_val already applied in MemPackedGeno::load
                                flip,
                                cfg.phasedmode,
                                &mut scratch_ascii,
                            )?;
                        }
                    }
                }
                geno_writer.write_ascii_line(&scratch_ascii)?;
            }
            OutputFormat::PackedAncestryMap => {
                let row_buf = geno_writer.clear_packed_row();
                let mut out_pos = 0usize;
                for ds_idx in 0..n_ds {
                    let (target, flip) = if ds_idx == 0 {
                        (kept_p1_rows[out_rank] as usize, false)
                    } else {
                        let packed = match_u32[ds_idx][p1_idx];
                        ((packed & ROW_MASK) as usize, (packed & FLIP_BIT) != 0)
                    };
                    match &mut sources[ds_idx] {
                        Tier2Source::Stream {
                            reader,
                            cur_src_row,
                        } => {
                            let delta = target - *cur_src_row;
                            reader.skip_rows(delta)?;
                            let row = reader
                                .next_row()?
                                .ok_or_else(|| "unexpected EOF in genotype file".to_string())?;
                            *cur_src_row = target + 1;
                            emit_row_to_packed(
                                &row,
                                inds.ds_no_ignore[ds_idx],
                                &inds.kept_per_ds[ds_idx],
                                chrom,
                                cfg.numchrom,
                                cfg.malexhet,
                                need_x,
                                flip,
                                cfg.phasedmode,
                                row_buf,
                                &mut out_pos,
                            )?;
                        }
                        Tier2Source::Memory(mem) => {
                            let nind_ds = inds.kept_per_ds[ds_idx].len();
                            let row = GenoRow::Packed {
                                bytes: mem.row_bytes(out_rank),
                                nind: nind_ds,
                            };
                            emit_row_to_packed(
                                &row,
                                true,
                                &inds.kept_per_ds[ds_idx],
                                chrom,
                                cfg.numchrom,
                                cfg.malexhet,
                                false, // check_x_val already applied in MemPackedGeno::load
                                flip,
                                cfg.phasedmode,
                                row_buf,
                                &mut out_pos,
                            )?;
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
