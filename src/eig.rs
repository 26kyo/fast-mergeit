//! EIGENSTRAT & PACKEDANCESTRYMAP data structures, parsers, and streaming readers/writers
//! strictly compatible with AdmixTools v7.0.2 (`mcio.c`).

use crate::hash::hasharr;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Cursor, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};

pub const MAXCH: i32 = 100;
pub const MTCHROM: i32 = 90;
pub const XYCHROM: i32 = 91;
pub const BADCHROM: i32 = 99;
pub const GDISMUL: f64 = 10_000_000.0;
pub const IO_BUF_SIZE: usize = 8 << 20; // 8 MiB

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
    is_skip_token_bytes(tok.as_bytes())
}

#[inline]
pub fn is_skip_token_bytes(tok: &[u8]) -> bool {
    tok.starts_with(b"#") || tok == b"SNP_ID" || tok == b"Indiv_ID" || tok == b"Chr"
}

/// Zero-allocation byte-level port of `str2chrom` from `mcio.c`. Returns `(chrom, chrmode)`.
pub fn str2chrom_bytes(raw: &[u8], numchrom: i32) -> Result<(i32, bool), String> {
    if raw.len() > 5 {
        return Err(format!("bad chrom: {}", String::from_utf8_lossy(raw)));
    }
    let (s, chrmode) = if let Some(pos) = raw.windows(3).position(|w| w == b"chr") {
        (&raw[pos + 3..], true)
    } else {
        (raw, false)
    };
    let mut up = [0u8; 5];
    let n = s.len();
    for (dst, &src) in up.iter_mut().zip(s.iter()) {
        *dst = src.to_ascii_uppercase();
    }
    let upper = &up[..n];
    let chrom = match upper {
        b"X" => numchrom + 1,
        b"Y" => numchrom + 2,
        b"MT" => MTCHROM,
        b"XY" => XYCHROM,
        b"2A" | b"2B" => 2,
        other => {
            if other.is_empty() || !other.iter().all(|b| b.is_ascii_digit()) {
                -1
            } else {
                let mut val: i32 = 0;
                let mut overflow = false;
                for &d in other {
                    match val.checked_mul(10).and_then(|v| v.checked_add((d - b'0') as i32)) {
                        Some(v) => val = v,
                        None => {
                            overflow = true;
                            break;
                        }
                    }
                }
                if overflow { -1 } else { val }
            }
        }
    };
    Ok((chrom, chrmode))
}

/// Exact port of `str2chrom` from `mcio.c`. Returns `(chrom, chrmode)`.
pub fn str2chrom(raw: &str, numchrom: i32) -> Result<(i32, bool), String> {
    str2chrom_bytes(raw.as_bytes(), numchrom)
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

/// Borrowed parsed `.snp` row, avoiding per-line heap allocation.
#[derive(Debug, Clone, Copy)]
pub struct RawSnp<'a> {
    pub id: &'a [u8],
    pub chrom: i32,
    pub chrmode: bool,
    pub genpos: f64,
    pub physpos: i64,
    pub alleles: [u8; 2],
    pub ignore: bool,
}

struct ByteTokens<'a> {
    bytes: &'a [u8],
    pos: usize,
}

impl<'a> ByteTokens<'a> {
    #[inline]
    fn new(bytes: &'a [u8]) -> Self {
        Self { bytes, pos: 0 }
    }

    #[inline]
    fn next(&mut self) -> Option<&'a [u8]> {
        let len = self.bytes.len();
        while self.pos < len && self.bytes[self.pos].is_ascii_whitespace() {
            self.pos += 1;
        }
        if self.pos >= len {
            return None;
        }
        let start = self.pos;
        while self.pos < len && !self.bytes[self.pos].is_ascii_whitespace() {
            self.pos += 1;
        }
        Some(&self.bytes[start..self.pos])
    }
}

#[inline]
fn parse_f64_fast(tok: &[u8]) -> f64 {
    if tok == b"0" || tok == b"0.0" || tok == b"0.000000" || tok == b"0.00000" {
        return 0.0;
    }
    std::str::from_utf8(tok)
        .ok()
        .and_then(|s| s.parse::<f64>().ok())
        .unwrap_or(0.0)
}

#[inline]
fn parse_i64_fast(tok: &[u8]) -> i64 {
    if !tok.is_empty() {
        let (neg, digits) = if tok[0] == b'-' {
            (true, &tok[1..])
        } else if tok[0] == b'+' {
            (false, &tok[1..])
        } else {
            (false, tok)
        };
        if !digits.is_empty() && digits.iter().all(|b| b.is_ascii_digit()) {
            let mut acc: i64 = 0;
            let mut ok = true;
            for &b in digits {
                let d = (b - b'0') as i64;
                match acc.checked_mul(10).and_then(|v| v.checked_add(if neg { -d } else { d })) {
                    Some(v) => acc = v,
                    None => {
                        ok = false;
                        break;
                    }
                }
            }
            if ok {
                return acc;
            }
        }
    }
    std::str::from_utf8(tok)
        .ok()
        .and_then(|s| s.parse::<f64>().ok())
        .map(|v| v as i64)
        .unwrap_or(0)
}

/// Zero-allocation parser for one `.snp` byte line matching `readsnpdata` from `mcio.c`.
/// Returns `Ok(None)` for blank or comment/header lines.
pub fn parse_snp_bytes<'a>(line: &'a [u8], numchrom: i32) -> Result<Option<RawSnp<'a>>, String> {
    let mut cols = ByteTokens::new(line);
    let Some(id) = cols.next() else {
        return Ok(None);
    };
    if is_skip_token_bytes(id) {
        return Ok(None);
    }
    if id.len() >= 40 {
        return Err(format!("snp ID too long: {}", String::from_utf8_lossy(id)));
    }
    let bad = || {
        let trimmed = trim_ascii_whitespace(line);
        format!(
            "bad snp line (6 columns required): {}",
            String::from_utf8_lossy(trimmed)
        )
    };
    let c_tok = cols.next().ok_or_else(bad)?;
    let g_tok = cols.next().ok_or_else(bad)?;
    let p_tok = cols.next().ok_or_else(bad)?;
    let a1_tok = cols.next().ok_or_else(bad)?;
    let a2_tok = cols.next().ok_or_else(bad)?;

    let (mut chrom, chrmode) = str2chrom_bytes(c_tok, numchrom)?;
    let mut ignore = false;
    if !(1..MAXCH).contains(&chrom) {
        chrom = chrom.clamp(0, BADCHROM);
        ignore = true;
    }

    let gpos = parse_f64_fast(g_tok);
    if gpos > 1.0e6 {
        let trimmed = trim_ascii_whitespace(line);
        return Err(format!(
            "absurd genetic distance:\n{}",
            String::from_utf8_lossy(trimmed)
        ));
    }
    let physpos = parse_i64_fast(p_tok);
    let alleles = [a1_tok[0].to_ascii_uppercase(), a2_tok[0].to_ascii_uppercase()];

    Ok(Some(RawSnp {
        id,
        chrom,
        chrmode,
        genpos: gpos,
        physpos,
        alleles,
        ignore,
    }))
}

/// Parse one `.snp` line matching `readsnpdata` from `mcio.c`.
/// Returns `Ok(None)` for blank or comment/header lines.
pub fn parse_snp_line(line: &str, numchrom: i32, input_row: usize) -> Result<Option<SnpLine>, String> {
    let Some(raw) = parse_snp_bytes(line.as_bytes(), numchrom)? else {
        return Ok(None);
    };
    let id = std::str::from_utf8(raw.id)
        .map_err(|_| "invalid UTF-8 in SNP ID".to_string())?
        .to_string();
    Ok(Some(SnpLine {
        id,
        chrom: raw.chrom,
        chrmode: raw.chrmode,
        genpos: raw.genpos,
        physpos: raw.physpos as f64,
        alleles: raw.alleles,
        ignore: raw.ignore,
        input_row,
    }))
}

/// `ipsortit` key of `getsnps`: C zeroes the genetic-distance slot (`isgdis == YES`) until some
/// input file has all gpos == 0 (`readsnpdata` then sets `isgdis = NO`, sticky across files).
#[inline]
pub fn snp_sort_key_fields(chrom: i32, genpos: f64, physpos: i64, gdis_in_key: bool) -> (i32, i64, i64) {
    let g = if gdis_in_key { nnint(genpos * GDISMUL) } else { 0 };
    (chrom, g, physpos)
}

#[inline]
pub fn snp_sort_key(s: &SnpLine, gdis_in_key: bool) -> (i32, i64, i64) {
    snp_sort_key_fields(s.chrom, s.genpos, nnint(s.physpos), gdis_in_key)
}

/// Fast scan of complete lines already sitting in a `BufReader` buffer.
/// Returns `true` if any complete line has `gpos > 0.00001`, avoiding a second file open.
pub fn buf_has_nonzero_gpos(buf: &[u8]) -> bool {
    let Some(last_nl) = buf.iter().rposition(|&b| b == b'\n') else {
        return false;
    };
    for line in buf[..=last_nl].split(|&b| b == b'\n') {
        let mut cols = ByteTokens::new(line);
        let Some(id) = cols.next() else {
            continue;
        };
        if is_skip_token_bytes(id) {
            continue;
        }
        let _c = cols.next();
        if let Some(g_tok) = cols.next() {
            if parse_f64_fast(g_tok) > 0.00001 {
                return true;
            }
        }
    }
    false
}

/// Byte-level check whether all `.snp` rows have `gpos <= 0.00001`.
/// Immediately returns `Ok(false)` on the first row with `gpos > 0.00001`.
pub fn is_all_zero_gpos(path: &Path) -> Result<bool, String> {
    let file = File::open(path).map_err(|e| format!("cannot open {}: {e}", path.display()))?;
    let mut reader = BufReader::with_capacity(IO_BUF_SIZE, file);
    let mut buf = Vec::with_capacity(256);
    let mut saw_row = false;
    loop {
        buf.clear();
        if reader
            .read_until(b'\n', &mut buf)
            .map_err(|e| format!("read error in {}: {e}", path.display()))?
            == 0
        {
            return Ok(saw_row);
        }
        let mut cols = ByteTokens::new(&buf);
        let Some(id) = cols.next() else {
            continue;
        };
        if is_skip_token_bytes(id) {
            continue;
        }
        saw_row = true;
        let _c = cols.next();
        if let Some(g_tok) = cols.next() {
            if parse_f64_fast(g_tok) > 0.00001 {
                return Ok(false);
            }
        }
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
    let mut line = Vec::with_capacity(256);
    let mut raw = Vec::new();
    let mut maxg = -9999.0_f64;
    let mut usecm = false;

    loop {
        line.clear();
        if reader
            .read_until(b'\n', &mut line)
            .map_err(|e| format!("read error in {}: {e}", path.display()))?
            == 0
        {
            break;
        }
        if let Some(s) = parse_snp_bytes(&line, numchrom)? {
            if s.genpos > 100.0 {
                usecm = true;
            }
            if s.genpos > maxg {
                maxg = s.genpos;
            }
            let id = std::str::from_utf8(s.id)
                .map_err(|_| "invalid UTF-8 in SNP ID".to_string())?
                .to_string();
            raw.push(SnpLine {
                id,
                chrom: s.chrom,
                chrmode: s.chrmode,
                genpos: s.genpos,
                physpos: s.physpos as f64,
                alleles: s.alleles,
                ignore: s.ignore,
                input_row: raw.len(),
            });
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

    #[inline]
    pub fn raw_packed(&self) -> Option<(&'a [u8], usize)> {
        match self {
            Self::Packed { bytes, nind } => Some((bytes, *nind)),
            _ => None,
        }
    }
}

const fn make_packed_to_ascii4(flip: bool) -> [[u8; 4]; 256] {
    let mut tbl = [[b'9'; 4]; 256];
    let mut b = 0usize;
    while b < 256 {
        let mut k = 0usize;
        while k < 4 {
            let mut g = (b >> ((3 - k) << 1)) & 3;
            if flip && g < 3 {
                g = 2 - g;
            }
            tbl[b][k] = match g {
                0 => b'0',
                1 => b'1',
                2 => b'2',
                _ => b'9',
            };
            k += 1;
        }
        b += 1;
    }
    tbl
}

const fn make_flip_ascii_diploid() -> [u8; 256] {
    let mut tbl = [b'9'; 256];
    tbl[b'0' as usize] = b'2';
    tbl[b'1' as usize] = b'1';
    tbl[b'2' as usize] = b'0';
    tbl
}

const fn make_ascii_to_2bit(flip: bool) -> [u8; 256] {
    let mut tbl = [3u8; 256];
    tbl[b'0' as usize] = if flip { 2 } else { 0 };
    tbl[b'1' as usize] = 1;
    tbl[b'2' as usize] = if flip { 0 } else { 2 };
    tbl
}

pub static PACKED_TO_ASCII4: [[u8; 4]; 256] = make_packed_to_ascii4(false);
pub static PACKED_TO_ASCII4_FLIP: [[u8; 4]; 256] = make_packed_to_ascii4(true);
pub static FLIP_ASCII_DIPLOID: [u8; 256] = make_flip_ascii_diploid();
pub static ASCII_TO_2BIT: [u8; 256] = make_ascii_to_2bit(false);
pub static ASCII_TO_2BIT_FLIP: [u8; 256] = make_ascii_to_2bit(true);

/// Bulk-append `nind` genotypes from a 2-bit packed byte slice into ASCII `out` (no-Ignore datasets).
#[inline]
pub fn append_packed_to_ascii(bytes: &[u8], nind: usize, flip: bool, out: &mut Vec<u8>) {
    let lut = if flip {
        &PACKED_TO_ASCII4_FLIP
    } else {
        &PACKED_TO_ASCII4
    };
    let full = nind >> 2;
    for &b in &bytes[..full] {
        out.extend_from_slice(&lut[b as usize]);
    }
    let tail = nind & 3;
    if tail > 0 {
        let last = lut[bytes[full] as usize];
        out.extend_from_slice(&last[..tail]);
    }
}

/// Bulk-append `nind` genotypes from an ASCII row into `out` (no-Ignore datasets).
#[inline]
pub fn append_ascii_to_ascii(
    ascii: &[u8],
    nind: usize,
    flip: bool,
    male_positions: &[usize],
    need_x_mask: bool,
    out: &mut Vec<u8>,
) {
    let start = out.len();
    if !flip {
        out.extend_from_slice(&ascii[..nind]);
    } else {
        out.reserve(nind);
        for &b in &ascii[..nind] {
            out.push(FLIP_ASCII_DIPLOID[b as usize]);
        }
    }
    if need_x_mask {
        let seg = &mut out[start..start + nind];
        for &m in male_positions {
            if seg[m] == b'1' {
                seg[m] = b'9';
            }
        }
    }
}

/// Bulk-pack `nind` genotypes from a 2-bit packed slice into `row_buf` at `*out_pos` (no-Ignore, diploid).
#[inline]
pub fn pack_packed_bytes(
    bytes: &[u8],
    nind: usize,
    flip: bool,
    row_buf: &mut [u8],
    out_pos: &mut usize,
) {
    let full = nind >> 2;
    let rem = *out_pos & 3;
    let mut out_byte = *out_pos >> 2;

    if rem == 0 {
        if !flip {
            row_buf[out_byte..out_byte + full].copy_from_slice(&bytes[..full]);
        } else {
            for (dst, &b) in row_buf[out_byte..out_byte + full].iter_mut().zip(&bytes[..full]) {
                *dst = b ^ ((!b & 0x55) << 1);
            }
        }
        *out_pos += full << 2;
    } else {
        let rshift = rem << 1;
        let lshift = 8 - rshift;
        for &raw in &bytes[..full] {
            let b = if flip { raw ^ ((!raw & 0x55) << 1) } else { raw };
            row_buf[out_byte] |= b >> rshift;
            row_buf[out_byte + 1] = b << lshift;
            out_byte += 1;
        }
        *out_pos += full << 2;
    }

    let tail = nind & 3;
    if tail > 0 {
        let last = bytes[full];
        for k in 0..tail {
            let mut g = (last >> ((3 - k) << 1)) & 3;
            if flip && g < 3 {
                g = 2 - g;
            }
            let p = *out_pos;
            row_buf[p >> 2] |= g << ((3 - (p & 3)) << 1);
            *out_pos = p + 1;
        }
    }
}

/// Bulk-pack `nind` genotypes from an ASCII row into `row_buf` at `*out_pos` (no-Ignore, diploid).
#[inline]
pub fn pack_ascii_bytes(
    ascii: &[u8],
    nind: usize,
    flip: bool,
    row_buf: &mut [u8],
    out_pos: &mut usize,
) {
    let lut = if flip { &ASCII_TO_2BIT_FLIP } else { &ASCII_TO_2BIT };
    if (*out_pos & 3) == 0 {
        let full = nind >> 2;
        let out_byte = *out_pos >> 2;
        for (i, chunk) in ascii[..full << 2].chunks_exact(4).enumerate() {
            row_buf[out_byte + i] = (lut[chunk[0] as usize] << 6)
                | (lut[chunk[1] as usize] << 4)
                | (lut[chunk[2] as usize] << 2)
                | lut[chunk[3] as usize];
        }
        *out_pos += full << 2;
        for &c in &ascii[full << 2..nind] {
            let g = lut[c as usize];
            let p = *out_pos;
            row_buf[p >> 2] |= g << ((3 - (p & 3)) << 1);
            *out_pos = p + 1;
        }
    } else {
        for &c in &ascii[..nind] {
            let g = lut[c as usize];
            let p = *out_pos;
            row_buf[p >> 2] |= g << ((3 - (p & 3)) << 1);
            *out_pos = p + 1;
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
fn fmt_i64_right(val: i64, min_width: usize, buf: &mut [u8]) -> usize {
    let mut tmp = [0u8; 24];
    let mut p = tmp.len();
    let neg = val < 0;
    let mut v = val.unsigned_abs();
    if v == 0 {
        p -= 1;
        tmp[p] = b'0';
    } else {
        while v > 0 {
            p -= 1;
            tmp[p] = b'0' + (v % 10) as u8;
            v /= 10;
        }
    }
    if neg {
        p -= 1;
        tmp[p] = b'-';
    }
    let digits = &tmp[p..];
    let n = digits.len();
    if n < min_width {
        let pad = min_width - n;
        buf[..pad].fill(b' ');
        buf[pad..min_width].copy_from_slice(digits);
        min_width
    } else {
        buf[..n].copy_from_slice(digits);
        n
    }
}

/// Zero-allocation formatter matching AdmixTools `printsnps` byte-for-byte.
#[inline]
pub fn write_snp_record<W: Write>(
    w: &mut W,
    id: &[u8],
    chrom: i32,
    chrmode: bool,
    genpos: f64,
    physpos: i64,
    alleles: [u8; 2],
) -> io::Result<()> {
    let mut buf = [0u8; 160];
    let mut pos = 0usize;

    if id.len() < 20 {
        let pad = 20 - id.len();
        buf[pos..pos + pad].fill(b' ');
        pos += pad;
    }
    buf[pos..pos + id.len()].copy_from_slice(id);
    pos += id.len();
    buf[pos] = b' ';
    pos += 1;

    let mut ctmp = [0u8; 16];
    let mut clen = 0usize;
    if chrmode {
        ctmp[..3].copy_from_slice(b"chr");
        clen = 3;
    }
    let mut dtmp = [0u8; 12];
    let mut dp = dtmp.len();
    let cneg = chrom < 0;
    let mut cv = chrom.unsigned_abs();
    if cv == 0 {
        dp -= 1;
        dtmp[dp] = b'0';
    } else {
        while cv > 0 {
            dp -= 1;
            dtmp[dp] = b'0' + (cv % 10) as u8;
            cv /= 10;
        }
    }
    if cneg {
        dp -= 1;
        dtmp[dp] = b'-';
    }
    let cd = &dtmp[dp..];
    ctmp[clen..clen + cd.len()].copy_from_slice(cd);
    clen += cd.len();

    if clen < 5 {
        let pad = 5 - clen;
        buf[pos..pos + pad].fill(b' ');
        pos += pad;
    }
    buf[pos..pos + clen].copy_from_slice(&ctmp[..clen]);
    pos += clen;
    buf[pos] = b' ';
    pos += 1;

    if genpos == 0.0 && !genpos.is_sign_negative() {
        buf[pos..pos + 15].copy_from_slice(b"              0");
        pos += 15;
    } else {
        let mut cur = Cursor::new(&mut buf[pos..]);
        write!(cur, "{:15.6}", genpos)?;
        pos += cur.position() as usize;
    }
    buf[pos] = b' ';
    pos += 1;

    let pn = fmt_i64_right(physpos, 15, &mut buf[pos..]);
    pos += pn;

    if alleles[0] != 0 {
        buf[pos] = b' ';
        buf[pos + 1] = alleles[0];
        pos += 2;
    }
    if alleles[1] != 0 {
        buf[pos] = b' ';
        buf[pos + 1] = alleles[1];
        pos += 2;
    }
    buf[pos] = b'\n';
    pos += 1;
    w.write_all(&buf[..pos])
}

#[inline]
pub fn write_snp_line<W: Write>(w: &mut W, snp: &SnpLine) -> io::Result<()> {
    write_snp_record(
        w,
        snp.id.as_bytes(),
        snp.chrom,
        snp.chrmode,
        snp.genpos,
        snp.physpos as i64,
        snp.alleles,
    )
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
