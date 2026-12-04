//! EIGENSTRAT & PACKEDANCESTRYMAP data structures, parsers, and streaming readers/writers
//! strictly compatible with AdmixTools v7.0.2 (`mcio.c`).

use crate::hash::hasharr;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};

pub const MAXCH: i32 = 100;
pub const MTCHROM: i32 = 90;
pub const XYCHROM: i32 = 91;
pub const BADCHROM: i32 = 99;
pub const GDISMUL: f64 = 10_000_000.0;
pub const IO_BUF_SIZE: usize = 1 << 20; // 1 MiB

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OutputFormat {
    PackedAncestryMap,
    Eigenstrat,
}

impl OutputFormat {
    pub fn parse(s: &str) -> Result<Self, String> {
        match s.trim().to_ascii_lowercase().as_str() {
            "packedancestrymap" | "packed" | "pam" => Ok(Self::PackedAncestryMap),
            "eigenstrat" | "eig" | "ascii" | "alkes" => Ok(Self::Eigenstrat),
            other => Err(format!(
                "unsupported output format '{other}' (expected PACKEDANCESTRYMAP or EIGENSTRAT)"
            )),
        }
    }
}

#[derive(Debug, Clone)]
pub struct DatasetSpec {
    pub geno: PathBuf,
    pub snp: PathBuf,
    pub ind: PathBuf,
}

/// Parse either:
/// - `<prefix>` or `<path>.geno`/`.snp`/`.ind` (strips known extension, expands to all 3)
/// - `<geno>,<snp>,<ind>` comma-separated triple (blank slots inferred from first non-empty path)
pub fn parse_dataset_spec(arg: &str) -> Result<DatasetSpec, String> {
    let trimmed = arg.trim();
    if trimmed.is_empty() {
        return Err("empty dataset specification".to_string());
    }
    if trimmed.contains(',') {
        let parts: Vec<&str> = trimmed.split(',').map(|s| s.trim()).collect();
        if parts.len() != 3 {
            return Err(format!(
                "comma dataset spec must have 3 fields <geno>,<snp>,<ind>, got '{}'",
                trimmed
            ));
        }
        let anchor = parts
            .iter()
            .find(|s| !s.is_empty())
            .ok_or_else(|| "all three fields in comma dataset spec are empty".to_string())?;
        let base = strip_eig_ext(anchor);
        let geno = if parts[0].is_empty() {
            PathBuf::from(format!("{base}.geno"))
        } else {
            PathBuf::from(parts[0])
        };
        let snp = if parts[1].is_empty() {
            PathBuf::from(format!("{base}.snp"))
        } else {
            PathBuf::from(parts[1])
        };
        let ind = if parts[2].is_empty() {
            PathBuf::from(format!("{base}.ind"))
        } else {
            PathBuf::from(parts[2])
        };
        Ok(DatasetSpec { geno, snp, ind })
    } else {
        let base = strip_eig_ext(trimmed);
        Ok(DatasetSpec {
            geno: PathBuf::from(format!("{base}.geno")),
            snp: PathBuf::from(format!("{base}.snp")),
            ind: PathBuf::from(format!("{base}.ind")),
        })
    }
}

pub fn strip_eig_ext(s: &str) -> &str {
    for ext in [".geno", ".snp", ".ind"] {
        if let Some(stem) = s.strip_suffix(ext) {
            return stem;
        }
    }
    s
}

#[derive(Debug, Clone)]
pub struct Indiv {
    pub id: String,
    pub gender: u8,
    pub group: String,
    pub ignore: bool,
}

#[derive(Debug, Clone)]
pub struct SnpLine {
    pub id: String,
    pub chrom: i32,
    pub chrmode: bool,
    pub genpos: f64,
    pub physpos: f64,
    pub alleles: [u8; 2],
    pub ignore: bool,
    pub input_row: usize,
}

#[inline]
pub fn nnint(x: f64) -> i64 {
    if x >= 0.0 {
        (x + 0.5).floor() as i64
    } else {
        -(((-x) + 0.5).floor() as i64)
    }
}

#[inline]
pub fn packed_rlen(nind: usize) -> usize {
    let bytes = (nind * 2).div_ceil(8);
    bytes.max(48)
}

#[inline]
pub fn is_skip_token(tok: &str) -> bool {
    tok.starts_with('#') || tok == "SNP_ID" || tok == "Indiv_ID" || tok == "Chr"
}

/// Exact port of `str2chrom` from `mcio.c`. Returns `(chrom, chrmode)`.
pub fn str2chrom(raw: &str, numchrom: i32) -> Result<(i32, bool), String> {
    if raw.len() > 5 {
        return Err(format!("bad chrom: {raw}"));
    }
    let (s, chrmode) = if let Some(pos) = raw.find("chr") {
        (&raw[pos + 3..], true)
    } else {
        (raw, false)
    };
    let upper = s.to_ascii_uppercase();
    let chrom = match upper.as_str() {
        "X" => numchrom + 1,
        "Y" => numchrom + 2,
        "MT" => MTCHROM,
        "XY" => XYCHROM,
        "2A" | "2B" => 2,
        other => {
            if other.is_empty() || !other.bytes().all(|b| b.is_ascii_digit()) {
                -1
            } else {
                other.parse::<i32>().unwrap_or(-1)
            }
        }
    };
    Ok((chrom, chrmode))
}

pub fn load_indivs(path: &Path) -> Result<Vec<Indiv>, String> {
    let file = File::open(path).map_err(|e| format!("cannot open {}: {e}", path.display()))?;
    let mut reader = BufReader::with_capacity(IO_BUF_SIZE, file);
    let mut line = String::new();
    let mut out = Vec::new();

    loop {
        line.clear();
        if reader
            .read_line(&mut line)
            .map_err(|e| format!("read error in {}: {e}", path.display()))?
            == 0
        {
            break;
        }
        let mut cols = line.split_whitespace();
        let Some(id) = cols.next() else {
            continue;
        };
        if is_skip_token(id) {
            continue;
        }
        let gender_tok = cols
            .next()
            .ok_or_else(|| format!("{} bad line: {}", path.display(), line.trim_end()))?;
        let group_tok = cols
            .next()
            .ok_or_else(|| format!("{} bad line: {}", path.display(), line.trim_end()))?;

        if id.len() >= 40 {
            return Err(format!("Indiv ID too long: {id}"));
        }

        out.push(Indiv {
            id: id.to_string(),
            gender: gender_tok.as_bytes()[0],
            group: group_tok.to_string(),
            ignore: group_tok == "Ignore",
        });
    }

    if out.is_empty() {
        return Err(format!("no indivs found: {}", path.display()));
    }
    Ok(out)
}

/// Parse one `.snp` line matching `readsnpdata` from `mcio.c`.
/// Returns `Ok(None)` for blank or comment/header lines.
pub fn parse_snp_line(line: &str, numchrom: i32, input_row: usize) -> Result<Option<SnpLine>, String> {
    let mut cols = line.split_whitespace();
    let Some(id) = cols.next() else {
        return Ok(None);
    };
    if is_skip_token(id) {
        return Ok(None);
    }
    if id.len() >= 40 {
        return Err(format!("snp ID too long: {id}"));
    }
    let c_tok = cols
        .next()
        .ok_or_else(|| format!("bad snp line (6 columns required): {}", line.trim_end()))?;
    let g_tok = cols
        .next()
        .ok_or_else(|| format!("bad snp line (6 columns required): {}", line.trim_end()))?;
    let p_tok = cols
        .next()
        .ok_or_else(|| format!("bad snp line (6 columns required): {}", line.trim_end()))?;
    let a1_tok = cols
        .next()
        .ok_or_else(|| format!("bad snp line (6 columns required): {}", line.trim_end()))?;
    let a2_tok = cols
        .next()
        .ok_or_else(|| format!("bad snp line (6 columns required): {}", line.trim_end()))?;

    let (mut chrom, chrmode) = str2chrom(c_tok, numchrom)?;
    let mut ignore = false;
    if !(1..MAXCH).contains(&chrom) {
        chrom = chrom.clamp(0, BADCHROM);
        ignore = true;
    }

    let gpos: f64 = g_tok.parse().unwrap_or(0.0);
    if gpos > 1.0e6 {
        return Err(format!("absurd genetic distance:\n{}", line.trim_end()));
    }
    let ppos_i: i64 = p_tok.trim().parse().unwrap_or_else(|_| {
        p_tok.parse::<f64>().map(|v| v as i64).unwrap_or(0)
    });
    let physpos = ppos_i as f64;
    let alleles = [
        a1_tok.as_bytes()[0].to_ascii_uppercase(),
        a2_tok.as_bytes()[0].to_ascii_uppercase(),
    ];

    Ok(Some(SnpLine {
        id: id.to_string(),
        chrom,
        chrmode,
        genpos: gpos,
        physpos,
        alleles,
        ignore,
        input_row,
    }))
}

/// `ipsortit` key of `getsnps`: C zeroes the genetic-distance slot (`isgdis == YES`) until some
/// input file has all gpos == 0 (`readsnpdata` then sets `isgdis = NO`, sticky across files).
#[inline]
pub fn snp_sort_key(s: &SnpLine, gdis_in_key: bool) -> (i32, i64, i64) {
    let g = if gdis_in_key { nnint(s.genpos * GDISMUL) } else { 0 };
    (s.chrom, g, nnint(s.physpos))
}

/// Cheap pre-scan of a `.snp` file: `(max gpos, any gpos > 100 (cM), parsed rows)` without allocation.
pub fn scan_gpos(path: &Path) -> Result<(f64, bool, usize), String> {
    let file = File::open(path).map_err(|e| format!("cannot open {}: {e}", path.display()))?;
    let mut reader = BufReader::with_capacity(IO_BUF_SIZE, file);
    let mut line = String::new();
    let (mut maxg, mut over_100, mut rows) = (-9999.0_f64, false, 0usize);
    loop {
        line.clear();
        if reader
            .read_line(&mut line)
            .map_err(|e| format!("read error in {}: {e}", path.display()))?
            == 0
        {
            return Ok((maxg, over_100, rows));
        }
        let mut cols = line.split_whitespace();
        let Some(id) = cols.next() else {
            continue;
        };
        if is_skip_token(id) {
            continue;
        }
        let g: f64 = cols.nth(1).and_then(|t| t.parse().ok()).unwrap_or(0.0);
        over_100 |= g > 100.0;
        maxg = maxg.max(g);
        rows += 1;
    }
}

/// Load full `.snp` applying C `readsnpdata` + `ipsortit` genetic distance normalization and ordering.
/// `gdis_in_key` carries the sticky C `isgdis` state across input files.
/// Returns `(sorted_snps, is_snp_ordered)`.
pub fn load_snps_full(
    path: &Path,
    numchrom: i32,
    gdis_in_key: &mut bool,
) -> Result<(Vec<SnpLine>, bool), String> {
    let file = File::open(path).map_err(|e| format!("cannot open {}: {e}", path.display()))?;
    let mut reader = BufReader::with_capacity(IO_BUF_SIZE, file);
    let mut line = String::new();
    let mut raw = Vec::new();
    let mut maxg = -9999.0_f64;
    let mut usecm = false;

    loop {
        line.clear();
        if reader
            .read_line(&mut line)
            .map_err(|e| format!("read error in {}: {e}", path.display()))?
            == 0
        {
            break;
        }
        if let Some(s) = parse_snp_line(&line, numchrom, raw.len())? {
            if s.genpos > 100.0 {
                usecm = true;
            }
            if s.genpos > maxg {
                maxg = s.genpos;
            }
            raw.push(s);
        }
    }

    if raw.is_empty() {
        return Err(format!("no snps found: {}", path.display()));
    }

    if maxg <= 0.00001 {
        *gdis_in_key = true;
        for s in &mut raw {
            s.genpos = 1.0e-8 * s.physpos;
        }
    } else if usecm {
        for s in &mut raw {
            s.genpos /= 100.0;
        }
    }

    // Check / sort like ipsortit(snppos, ..., 3)
    let use_g = *gdis_in_key;
    let mut order: Vec<usize> = (0..raw.len()).collect();
    order.sort_by_key(|&i| snp_sort_key(&raw[i], use_g));

    let ordered = order.iter().enumerate().all(|(i, &j)| i == j);
    if ordered {
        Ok((raw, true))
    } else {
        let sorted = order.into_iter().map(|i| raw[i].clone()).collect();
        Ok((sorted, false))
    }
}

pub fn is_packed_file(path: &Path) -> Result<bool, String> {
    let mut f = File::open(path).map_err(|e| format!("cannot open {}: {e}", path.display()))?;
    let mut buf = [0u8; 5];
    let n = f
        .read(&mut buf)
        .map_err(|e| format!("read error in {}: {e}", path.display()))?;
    Ok(n == 5 && &buf == b"GENO ")
}

pub enum GenoReader {
    Eigenstrat {
        reader: BufReader<File>,
        nind: usize,
        buf: Vec<u8>,
    },
    Packed {
        reader: BufReader<File>,
        nind: usize,
        rlen: usize,
        buf: Vec<u8>,
    },
}

impl GenoReader {
    pub fn open(
        path: &Path,
        indivs: &[Indiv],
        snp_hash_expected: Option<(usize, i32)>,
        hashcheck: bool,
    ) -> Result<Self, String> {
        let nind = indivs.len();
        if is_packed_file(path)? {
            let file =
                File::open(path).map_err(|e| format!("cannot open {}: {e}", path.display()))?;
            let mut reader = BufReader::with_capacity(IO_BUF_SIZE, file);
            let rlen = packed_rlen(nind);
            let mut hdr = vec![0u8; rlen];
            reader
                .read_exact(&mut hdr)
                .map_err(|e| format!("(inpack) bad read header in {}: {e}", path.display()))?;

            if hashcheck {
                let end = hdr.iter().position(|&b| b == 0).unwrap_or(hdr.len());
                let hdr_str = std::str::from_utf8(&hdr[..end])
                    .map_err(|_| format!("invalid GENO header in {}", path.display()))?;
                let parts: Vec<&str> = hdr_str.split_whitespace().collect();
                if parts.len() < 5 || parts[0] != "GENO" {
                    return Err(format!("malformed GENO header in {}", path.display()));
                }
                let xnind: usize = parts[1].parse().unwrap_or(0);
                let xnsnp: usize = parts[2].parse().unwrap_or(0);
                let xihash = u32::from_str_radix(parts[3], 16).unwrap_or(0) as i32;
                let xshash = u32::from_str_radix(parts[4], 16).unwrap_or(0) as i32;

                if xnind != nind {
                    return Err(format!(
                        "OOPS number of individuals {nind} != {xnind} in {}",
                        path.display()
                    ));
                }
                let ihash = hasharr(indivs.iter().map(|ind| ind.id.as_bytes()));
                if xihash != ihash {
                    return Err(format!(
                        "OOPS indiv file has changed since genotype file was created: {}",
                        path.display()
                    ));
                }
                if let Some((nsnp, shash)) = snp_hash_expected {
                    if xnsnp != nsnp {
                        return Err(format!(
                            "OOPS number of SNPs {nsnp} != {xnsnp} in input file: {}",
                            path.display()
                        ));
                    }
                    if xshash != shash {
                        return Err(format!(
                            "OOPS snp file has changed since genotype file was created: {}",
                            path.display()
                        ));
                    }
                }
            }

            Ok(Self::Packed {
                reader,
                nind,
                rlen,
                buf: vec![0u8; rlen],
            })
        } else {
            let file =
                File::open(path).map_err(|e| format!("cannot open {}: {e}", path.display()))?;
            Ok(Self::Eigenstrat {
                reader: BufReader::with_capacity(IO_BUF_SIZE, file),
                nind,
                buf: Vec::with_capacity(nind + 16),
            })
        }
    }

    pub fn is_packed(&self) -> bool {
        matches!(self, Self::Packed { .. })
    }

    /// Advance one SNP record and return `RowRef`. Returns `Ok(None)` at EOF.
    pub fn next_row(&mut self) -> Result<Option<GenoRow<'_>>, String> {
        match self {
            Self::Eigenstrat { reader, nind, buf } => {
                let (start, end, is_all_missing) = loop {
                    buf.clear();
                    let n = reader
                        .read_until(b'\n', buf)
                        .map_err(|e| format!("geno read error: {e}"))?;
                    if n == 0 {
                        return Ok(None);
                    }
                    let (s, e) = trim_ascii_bounds(buf);
                    if s == e || buf[s] == b'#' {
                        continue;
                    }
                    if &buf[s..e] == b"X" {
                        break (s, e, true);
                    }
                    if e - s < *nind {
                        return Err(format!(
                            "(ineigenstrat) row too short: {} < {}",
                            e - s,
                            *nind
                        ));
                    }
                    break (s, s + *nind, false);
                };
                if is_all_missing {
                    Ok(Some(GenoRow::AllMissing { nind: *nind }))
                } else {
                    Ok(Some(GenoRow::Ascii(&buf[start..end])))
                }
            }
            Self::Packed {
                reader,
                nind,
                rlen,
                buf,
            } => {
                match reader.read_exact(&mut buf[..*rlen]) {
                    Ok(()) => Ok(Some(GenoRow::Packed {
                        bytes: &buf[..*rlen],
                        nind: *nind,
                    })),
                    Err(e) if e.kind() == io::ErrorKind::UnexpectedEof => Ok(None),
                    Err(e) => Err(format!("(inpack) bad data read: {e}")),
                }
            }
        }
    }

    /// Skip `count` SNP rows without decoding genotypes.
    pub fn skip_rows(&mut self, count: usize) -> Result<(), String> {
        if count == 0 {
            return Ok(());
        }
        match self {
            Self::Eigenstrat { reader, buf, .. } => {
                for _ in 0..count {
                    loop {
                        buf.clear();
                        let n = reader
                            .read_until(b'\n', buf)
                            .map_err(|e| format!("geno skip error: {e}"))?;
                        if n == 0 {
                            return Err("(ineigenstrat) unexpected EOF while skipping".to_string());
                        }
                        let slice = trim_ascii_whitespace(buf);
                        if !slice.is_empty() && slice[0] != b'#' {
                            break;
                        }
                    }
                }
                Ok(())
            }
            Self::Packed { reader, rlen, buf, .. } => {
                let bytes = (*rlen as i64) * (count as i64);
                reader
                    .seek_relative(bytes)
                    .or_else(|_| {
                        for _ in 0..count {
                            reader.read_exact(&mut buf[..*rlen])?;
                        }
                        Ok::<(), io::Error>(())
                    })
                    .map_err(|e| format!("(inpack) bad seek/skip: {e}"))
            }
        }
    }
}

pub enum GenoRow<'a> {
    Ascii(&'a [u8]),
    Packed { bytes: &'a [u8], nind: usize },
    AllMissing { nind: usize },
}

impl<'a> GenoRow<'a> {
    #[inline]
    pub fn get(&self, idx: usize) -> u8 {
        match self {
            Self::Ascii(s) => match s[idx] {
                b'0' => 0,
                b'1' => 1,
                b'2' => 2,
                _ => 3,
            },
            Self::Packed { bytes, .. } => {
                let byte = bytes[idx >> 2];
                let shift = (3 - (idx & 3)) << 1;
                (byte >> shift) & 3
            }
            Self::AllMissing { .. } => 3,
        }
    }

    #[inline]
    pub fn raw_ascii(&self) -> Option<&'a [u8]> {
        match self {
            Self::Ascii(s) => Some(s),
            _ => None,
        }
    }
}

#[inline]
fn trim_ascii_bounds(s: &[u8]) -> (usize, usize) {
    let mut start = 0;
    let mut end = s.len();
    while start < end && s[start].is_ascii_whitespace() {
        start += 1;
    }
    while end > start && s[end - 1].is_ascii_whitespace() {
        end -= 1;
    }
    (start, end)
}

#[inline]
fn trim_ascii_whitespace(s: &[u8]) -> &[u8] {
    let (start, end) = trim_ascii_bounds(s);
    &s[start..end]
}

#[inline]
pub fn check_x_val(chrom: i32, numchrom: i32, gender: u8, val: u8, malexhet: bool) -> u8 {
    if chrom == numchrom + 1 && gender == b'M' && val == 1 && !malexhet {
        3
    } else {
        val
    }
}

pub fn write_ind_file(path: &Path, indivs: &[&Indiv]) -> Result<(), String> {
    let file = File::create(path).map_err(|e| format!("cannot create {}: {e}", path.display()))?;
    let mut w = BufWriter::with_capacity(IO_BUF_SIZE, file);
    for ind in indivs {
        writeln!(w, "{:>20} {} {:>10}", ind.id, ind.gender as char, ind.group)
            .map_err(|e| format!("write error in {}: {e}", path.display()))?;
    }
    w.flush()
        .map_err(|e| format!("flush error in {}: {e}", path.display()))
}

#[inline]
pub fn write_snp_line<W: Write>(w: &mut W, snp: &SnpLine) -> io::Result<()> {
    let chrom_str = if snp.chrmode {
        format!("chr{}", snp.chrom)
    } else {
        snp.chrom.to_string()
    };
    write!(w, "{:>20} {:>5} ", snp.id, chrom_str)?;
    if snp.genpos == 0.0 {
        write!(w, "{:15.0} {:15.0}", snp.genpos, snp.physpos)?;
    } else {
        write!(w, "{:15.6} {:15.0}", snp.genpos, snp.physpos)?;
    }
    if snp.alleles[0] != 0 {
        write!(w, " {}", snp.alleles[0] as char)?;
    }
    if snp.alleles[1] != 0 {
        write!(w, " {}", snp.alleles[1] as char)?;
    }
    writeln!(w)
}

pub enum GenoWriter {
    Eigenstrat {
        writer: BufWriter<File>,
    },
    Packed {
        writer: BufWriter<File>,
        nind: usize,
        rlen: usize,
        nsnp_written: usize,
        ihash: i32,
        row_buf: Vec<u8>,
    },
}

impl GenoWriter {
    pub fn create(
        path: &Path,
        format: OutputFormat,
        nind: usize,
        ihash: i32,
        shash_initial: Option<(usize, i32)>,
    ) -> Result<Self, String> {
        let file = File::create(path).map_err(|e| format!("cannot create {}: {e}", path.display()))?;
        let mut writer = BufWriter::with_capacity(IO_BUF_SIZE, file);
        match format {
            OutputFormat::Eigenstrat => Ok(Self::Eigenstrat { writer }),
            OutputFormat::PackedAncestryMap => {
                let rlen = packed_rlen(nind);
                let mut hdr = vec![0u8; rlen];
                if let Some((nsnp, shash)) = shash_initial {
                    let s = format!(
                        "GENO {:7} {:7} {:x} {:x}",
                        nind, nsnp, ihash as u32, shash as u32
                    );
                    let bytes = s.as_bytes();
                    hdr[..bytes.len()].copy_from_slice(bytes);
                }
                writer
                    .write_all(&hdr)
                    .map_err(|e| format!("write error in {}: {e}", path.display()))?;
                Ok(Self::Packed {
                    writer,
                    nind,
                    rlen,
                    nsnp_written: 0,
                    ihash,
                    row_buf: vec![0u8; rlen],
                })
            }
        }
    }

    #[inline]
    pub fn write_ascii_line(&mut self, line: &[u8]) -> Result<(), String> {
        match self {
            Self::Eigenstrat { writer } => {
                writer
                    .write_all(line)
                    .and_then(|()| writer.write_all(b"\n"))
                    .map_err(|e| format!("geno write error: {e}"))
            }
            Self::Packed { .. } => unreachable!("write_ascii_line called on Packed writer"),
        }
    }

    #[inline]
    pub fn clear_packed_row(&mut self) -> &mut [u8] {
        match self {
            Self::Packed { row_buf, .. } => {
                row_buf.fill(0);
                row_buf
            }
            Self::Eigenstrat { .. } => unreachable!("clear_packed_row called on Eigenstrat writer"),
        }
    }

    #[inline]
    pub fn commit_packed_row(&mut self) -> Result<(), String> {
        match self {
            Self::Packed {
                writer,
                rlen,
                nsnp_written,
                row_buf,
                ..
            } => {
                writer
                    .write_all(&row_buf[..*rlen])
                    .map_err(|e| format!("packed geno write error: {e}"))?;
                *nsnp_written += 1;
                Ok(())
            }
            Self::Eigenstrat { .. } => unreachable!(),
        }
    }

    pub fn finish(mut self, final_shash: Option<i32>) -> Result<(), String> {
        match &mut self {
            Self::Eigenstrat { writer } => writer.flush().map_err(|e| format!("flush error: {e}")),
            Self::Packed {
                writer,
                nind,
                rlen,
                nsnp_written,
                ihash,
                ..
            } => {
                writer.flush().map_err(|e| format!("flush error: {e}"))?;
                if let Some(shash) = final_shash {
                    let mut hdr = vec![0u8; *rlen];
                    let s = format!(
                        "GENO {:7} {:7} {:x} {:x}",
                        *nind, *nsnp_written, *ihash as u32, shash as u32
                    );
                    let bytes = s.as_bytes();
                    hdr[..bytes.len()].copy_from_slice(bytes);
                    let inner = writer.get_mut();
                    inner
                        .seek(SeekFrom::Start(0))
                        .map_err(|e| format!("seek error patching GENO header: {e}"))?;
                    inner
                        .write_all(&hdr)
                        .map_err(|e| format!("write error patching GENO header: {e}"))?;
                    inner.flush().map_err(|e| format!("flush error: {e}"))?;
                }
                Ok(())
            }
        }
    }
}
