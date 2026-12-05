//! `fast-mergeit`: fast, zero-dependency, bit-accurate N-way EIGENSTRAT/PACKEDANCESTRYMAP merger.

use fast_mergeit::eig::{parse_dataset_spec, DatasetSpec, OutputFormat};
use fast_mergeit::merge::{merge_datasets, MergeConfig};
use std::collections::HashMap;
use std::env;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};
use std::process;
use std::time::Instant;

const VERSION: &str = env!("CARGO_PKG_VERSION");

fn print_help() {
    eprintln!(
        "fast-mergeit v{VERSION} - fast, bit-accurate N-way replacement for AdmixTools mergeit

USAGE:
  1) Zero-parfile direct N-way mode:
     fast-mergeit --in <ds1> <ds2> [ds3 ...] --out <out_prefix> [OPTIONS]
     fast-mergeit --in-list <list_file> --out <out_prefix> [OPTIONS]

  2) Drop-in mergeit parfile mode:
     fast-mergeit -p <parfile> [-V] [-f]

DATASET SPEC (<ds>):
  - Prefix path (auto-expands .geno/.snp/.ind):      /path/to/Sample
  - Any single file path (auto-strips extension):    /path/to/Sample.geno
  - Custom filenames comma-triple <geno>,<snp>,<ind>:
      /path/Sample.geno,/path/Sample_mod.snp,/path/Sample_pop.ind
      (blank slots inherit from the non-empty slot, e.g. Sample.geno,,Sample_pop.ind)

OPTIONS:
  --in <ds1> <ds2>...      Two or more input datasets (prefix, file, or geno,snp,ind)
  --in-list <file>         Text file with one dataset spec per line (# comments allowed)
  --ind1 <file>            Override .ind path for first dataset
  --snp1 <file>            Override .snp path for first dataset
  --geno1 <file>           Override .geno path for first dataset
  --out <prefix>           Output prefix (writes <prefix>.geno, .snp, .ind)
  --genoout <file>         Explicit output .geno path (overrides --out)
  --snpout <file>          Explicit output .snp path (overrides --out)
  --indout <file>          Explicit output .ind path (overrides --out)
  --format <fmt>           PACKEDANCESTRYMAP (default) or EIGENSTRAT
  --strandcheck <YES|NO>   Check strand flips / drop A-T & C-G (default: YES)
  --docheck <YES|NO>       Check allele matching & flip 0<->2 (default: YES)
  --polarmode <YES|NO>     Assume polarized alleles (forces strandcheck NO)
  --phasedmode <YES|NO>    Phased genotypes & malexhet YES (also -f)
  --malexhet <YES|NO>      Keep male X hets (default: NO)
  --allowdups <YES|NO>     Allow duplicate sample IDs across inputs (default: NO)
  --hashcheck <YES|NO>     Verify PACKEDANCESTRYMAP header hashes (default: YES)
  --numchrom <N>           Autosome count (default: 22; e.g. 30 for donkey, 29 for cattle)
  --chrom <C>              Restrict output to chromosome C
  -p <parfile>             AdmixTools mergeit parameter file
  -v                       Print version
  -V                       Verbose output
  -f                       Phased mode
  -h, --help               Show this help"
    );
}

fn parse_yes_no(val: &str, key: &str) -> Result<bool, String> {
    match val.trim().to_ascii_uppercase().as_str() {
        "YES" | "TRUE" | "1" | "Y" => Ok(true),
        "NO" | "FALSE" | "0" | "N" => Ok(false),
        other => Err(format!("invalid boolean '{other}' for {key} (expected YES or NO)")),
    }
}

fn parse_parfile(path: &Path) -> Result<MergeConfig, String> {
    let file =
        File::open(path).map_err(|e| format!("cannot open parameter file {}: {e}", path.display()))?;
    let reader = BufReader::new(file);
    let mut kv: HashMap<String, String> = HashMap::new();

    for (lineno, line_res) in reader.lines().enumerate() {
        let line = line_res.map_err(|e| format!("error reading parfile line {}: {e}", lineno + 1))?;
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        // Strip inline '#' comments only if preceded by whitespace (matching getpars.c behavior)
        let before_comment = match trimmed.find(" #") {
            Some(pos) => trimmed[..pos].trim(),
            None => trimmed,
        };
        let Some(colon_pos) = before_comment.find(':') else {
            return Err(format!(
                "malformed parameter line {} in {}: {trimmed}",
                lineno + 1,
                path.display()
            ));
        };
        let key = before_comment[..colon_pos].trim().to_ascii_lowercase();
        let val = before_comment[colon_pos + 1..].trim().to_string();
        kv.insert(key, val);
    }

    // Collect numbered inputs: prefix1..N or geno1/snp1/ind1..N
    let mut inputs = Vec::new();
    let mut idx = 1usize;
    loop {
        let p_key = format!("prefix{idx}");
        let g_key = format!("geno{idx}");
        let s_key = format!("snp{idx}");
        let i_key = format!("ind{idx}");

        if let Some(pval) = kv.get(&p_key) {
            let mut spec = parse_dataset_spec(pval)?;
            if let Some(g) = kv.get(&g_key) {
                spec.geno = PathBuf::from(g);
            }
            if let Some(s) = kv.get(&s_key) {
                spec.snp = PathBuf::from(s);
            }
            if let Some(i) = kv.get(&i_key) {
                spec.ind = PathBuf::from(i);
            }
            inputs.push(spec);
            idx += 1;
        } else if kv.contains_key(&g_key) || kv.contains_key(&s_key) || kv.contains_key(&i_key) {
            let geno = kv
                .get(&g_key)
                .ok_or_else(|| format!("missing {g_key} in parfile"))?;
            let snp = kv
                .get(&s_key)
                .ok_or_else(|| format!("missing {s_key} in parfile"))?;
            let ind = kv
                .get(&i_key)
                .ok_or_else(|| format!("missing {i_key} in parfile"))?;
            inputs.push(DatasetSpec {
                geno: PathBuf::from(geno),
                snp: PathBuf::from(snp),
                ind: PathBuf::from(ind),
            });
            idx += 1;
        } else {
            break;
        }
    }

    if inputs.len() < 2 {
        return Err("parfile must define at least datasets 1 and 2".to_string());
    }

    let out_prefix = kv.get("outprefix").or_else(|| kv.get("outputprefix"));
    let geno_out = kv
        .get("genooutfilename")
        .map(PathBuf::from)
        .or_else(|| out_prefix.map(|p| PathBuf::from(format!("{p}.geno"))))
        .ok_or_else(|| "missing genooutfilename in parfile".to_string())?;
    let snp_out = kv
        .get("snpoutfilename")
        .map(PathBuf::from)
        .or_else(|| out_prefix.map(|p| PathBuf::from(format!("{p}.snp"))))
        .ok_or_else(|| "missing snpoutfilename in parfile".to_string())?;
    let ind_out = kv
        .get("indoutfilename")
        .map(PathBuf::from)
        .or_else(|| out_prefix.map(|p| PathBuf::from(format!("{p}.ind"))))
        .ok_or_else(|| "missing indoutfilename in parfile".to_string())?;

    let format = match kv.get("outputformat") {
        Some(v) => OutputFormat::parse(v)?,
        None => OutputFormat::PackedAncestryMap,
    };

    let mut strandcheck = match kv.get("strandcheck") {
        Some(v) => parse_yes_no(v, "strandcheck")?,
        None => true,
    };
    let docheck = match kv.get("docheck") {
        Some(v) => parse_yes_no(v, "docheck")?,
        None => true,
    };
    let polarmode = match kv.get("polarmode") {
        Some(v) => parse_yes_no(v, "polarmode")?,
        None => false,
    };
    if polarmode {
        strandcheck = false;
    }
    let phasedmode = match kv.get("phasedmode") {
        Some(v) => parse_yes_no(v, "phasedmode")?,
        None => false,
    };
    let mut malexhet = match kv.get("malexhet").or_else(|| kv.get("nomalexhet")) {
        Some(v) => parse_yes_no(v, "malexhet")?,
        None => false,
    };
    if phasedmode {
        malexhet = true;
    }
    let allowdups = match kv.get("allowdups") {
        Some(v) => parse_yes_no(v, "allowdups")?,
        None => false,
    };
    let hashcheck = match kv.get("hashcheck") {
        Some(v) => parse_yes_no(v, "hashcheck")?,
        None => true,
    };
    let numchrom = match kv.get("numchrom") {
        Some(v) => v
            .parse::<i32>()
            .map_err(|_| format!("invalid numchrom '{v}'"))?,
        None => 22,
    };
    let xchrom = match kv.get("chrom") {
        Some(v) => {
            let c: i32 = v.parse().map_err(|_| format!("invalid chrom '{v}'"))?;
            if c > 0 {
                Some(c)
            } else {
                None
            }
        }
        None => None,
    };

    Ok(MergeConfig {
        inputs,
        geno_out,
        snp_out,
        ind_out,
        format,
        docheck,
        strandcheck,
        polarmode,
        phasedmode,
        malexhet,
        allowdups,
        hashcheck,
        numchrom,
        xchrom,
        verbose: false,
    })
}

fn parse_cli() -> Result<Option<MergeConfig>, String> {
    let args: Vec<String> = env::args().skip(1).collect();
    if args.is_empty() {
        print_help();
        return Ok(None);
    }

    let mut parfile: Option<PathBuf> = None;
    let mut raw_specs: Vec<String> = Vec::new();
    let mut in_list: Option<PathBuf> = None;
    let mut ind1_override: Option<PathBuf> = None;
    let mut snp1_override: Option<PathBuf> = None;
    let mut geno1_override: Option<PathBuf> = None;
    let mut out_prefix: Option<String> = None;
    let mut geno_out: Option<PathBuf> = None;
    let mut snp_out: Option<PathBuf> = None;
    let mut ind_out: Option<PathBuf> = None;
    let mut format = OutputFormat::PackedAncestryMap;
    let mut strandcheck = true;
    let mut docheck = true;
    let mut polarmode = false;
    let mut phasedmode = false;
    let mut malexhet_opt: Option<bool> = None;
    let mut allowdups = false;
    let mut hashcheck = true;
    let mut numchrom = 22;
    let mut xchrom: Option<i32> = None;
    let mut verbose = false;
    let mut show_version = false;

    let mut i = 0;
    while i < args.len() {
        let a = &args[i];
        match a.as_str() {
            "-h" | "--help" => {
                print_help();
                return Ok(None);
            }
            "-v" | "--version" => {
                show_version = true;
                println!("fast-mergeit {VERSION} (AdmixTools mergeit 2710 compatible)");
            }
            "-V" | "--verbose" => verbose = true,
            "-f" => phasedmode = true,
            "-p" => {
                i += 1;
                let v = args.get(i).ok_or_else(|| "-p requires a parfile path".to_string())?;
                parfile = Some(PathBuf::from(v));
            }
            "--in" => {
                i += 1;
                let mut count = 0;
                while i < args.len() && !args[i].starts_with('-') {
                    raw_specs.push(args[i].clone());
                    count += 1;
                    i += 1;
                }
                if count == 0 {
                    return Err("--in requires at least one dataset spec".to_string());
                }
                continue;
            }
            "--in-list" => {
                i += 1;
                let v = args
                    .get(i)
                    .ok_or_else(|| "--in-list requires a file path".to_string())?;
                in_list = Some(PathBuf::from(v));
            }
            "--ind1" => {
                i += 1;
                let v = args.get(i).ok_or_else(|| "--ind1 requires a path".to_string())?;
                ind1_override = Some(PathBuf::from(v));
            }
            "--snp1" => {
                i += 1;
                let v = args.get(i).ok_or_else(|| "--snp1 requires a path".to_string())?;
                snp1_override = Some(PathBuf::from(v));
            }
            "--geno1" => {
                i += 1;
                let v = args.get(i).ok_or_else(|| "--geno1 requires a path".to_string())?;
                geno1_override = Some(PathBuf::from(v));
            }
            "--out" | "-o" => {
                i += 1;
                let v = args.get(i).ok_or_else(|| "--out requires a prefix".to_string())?;
                out_prefix = Some(v.clone());
            }
            "--genoout" => {
                i += 1;
                let v = args.get(i).ok_or_else(|| "--genoout requires a path".to_string())?;
                geno_out = Some(PathBuf::from(v));
            }
            "--snpout" => {
                i += 1;
                let v = args.get(i).ok_or_else(|| "--snpout requires a path".to_string())?;
                snp_out = Some(PathBuf::from(v));
            }
            "--indout" => {
                i += 1;
                let v = args.get(i).ok_or_else(|| "--indout requires a path".to_string())?;
                ind_out = Some(PathBuf::from(v));
            }
            "--format" => {
                i += 1;
                let v = args.get(i).ok_or_else(|| "--format requires a value".to_string())?;
                format = OutputFormat::parse(v)?;
            }
            "--strandcheck" => {
                i += 1;
                let v = args
                    .get(i)
                    .ok_or_else(|| "--strandcheck requires YES/NO".to_string())?;
                strandcheck = parse_yes_no(v, "--strandcheck")?;
            }
            "--docheck" => {
                i += 1;
                let v = args
                    .get(i)
                    .ok_or_else(|| "--docheck requires YES/NO".to_string())?;
                docheck = parse_yes_no(v, "--docheck")?;
            }
            "--polarmode" => {
                i += 1;
                let v = args
                    .get(i)
                    .ok_or_else(|| "--polarmode requires YES/NO".to_string())?;
                polarmode = parse_yes_no(v, "--polarmode")?;
            }
            "--phasedmode" => {
                i += 1;
                let v = args
                    .get(i)
                    .ok_or_else(|| "--phasedmode requires YES/NO".to_string())?;
                phasedmode = parse_yes_no(v, "--phasedmode")?;
            }
            "--malexhet" => {
                i += 1;
                let v = args
                    .get(i)
                    .ok_or_else(|| "--malexhet requires YES/NO".to_string())?;
                malexhet_opt = Some(parse_yes_no(v, "--malexhet")?);
            }
            "--allowdups" => {
                i += 1;
                let v = args
                    .get(i)
                    .ok_or_else(|| "--allowdups requires YES/NO".to_string())?;
                allowdups = parse_yes_no(v, "--allowdups")?;
            }
            "--hashcheck" => {
                i += 1;
                let v = args
                    .get(i)
                    .ok_or_else(|| "--hashcheck requires YES/NO".to_string())?;
                hashcheck = parse_yes_no(v, "--hashcheck")?;
            }
            "--numchrom" => {
                i += 1;
                let v = args
                    .get(i)
                    .ok_or_else(|| "--numchrom requires an integer".to_string())?;
                numchrom = v
                    .parse::<i32>()
                    .map_err(|_| format!("invalid --numchrom '{v}'"))?;
            }
            "--chrom" => {
                i += 1;
                let v = args
                    .get(i)
                    .ok_or_else(|| "--chrom requires an integer".to_string())?;
                let c: i32 = v
                    .parse()
                    .map_err(|_| format!("invalid --chrom '{v}'"))?;
                xchrom = if c > 0 { Some(c) } else { None };
            }
            other => {
                if other.starts_with('-') {
                    return Err(format!("unknown flag '{other}' (use --help for usage)"));
                }
                raw_specs.push(other.to_string());
            }
        }
        i += 1;
    }

    if let Some(p) = parfile {
        let mut cfg = parse_parfile(&p)?;
        if phasedmode {
            cfg.phasedmode = true;
            cfg.malexhet = true;
        }
        if verbose {
            cfg.verbose = true;
        }
        return Ok(Some(cfg));
    }

    if show_version && raw_specs.is_empty() && in_list.is_none() {
        return Ok(None);
    }

    if let Some(list_path) = in_list {
        let f = File::open(&list_path)
            .map_err(|e| format!("cannot open --in-list {}: {e}", list_path.display()))?;
        for line in BufReader::new(f).lines() {
            let l = line.map_err(|e| format!("read error in --in-list: {e}"))?;
            let t = l.trim();
            if t.is_empty() || t.starts_with('#') {
                continue;
            }
            raw_specs.push(t.to_string());
        }
    }

    if raw_specs.len() < 2 {
        return Err("provide at least 2 datasets via --in / --in-list, or pass -p <parfile>".to_string());
    }

    let mut inputs: Vec<DatasetSpec> = raw_specs
        .iter()
        .map(|s| parse_dataset_spec(s))
        .collect::<Result<Vec<_>, _>>()?;

    if let Some(g1) = geno1_override {
        inputs[0].geno = g1;
    }
    if let Some(s1) = snp1_override {
        inputs[0].snp = s1;
    }
    if let Some(i1) = ind1_override {
        inputs[0].ind = i1;
    }

    let prefix_str = out_prefix.as_deref();
    let geno_out = geno_out
        .or_else(|| prefix_str.map(|p| PathBuf::from(format!("{p}.geno"))))
        .ok_or_else(|| "missing --out <prefix> or --genoout <file>".to_string())?;
    let snp_out = snp_out
        .or_else(|| prefix_str.map(|p| PathBuf::from(format!("{p}.snp"))))
        .ok_or_else(|| "missing --out <prefix> or --snpout <file>".to_string())?;
    let ind_out = ind_out
        .or_else(|| prefix_str.map(|p| PathBuf::from(format!("{p}.ind"))))
        .ok_or_else(|| "missing --out <prefix> or --indout <file>".to_string())?;

    if polarmode {
        strandcheck = false;
    }
    let malexhet = if phasedmode {
        true
    } else {
        malexhet_opt.unwrap_or(false)
    };

    Ok(Some(MergeConfig {
        inputs,
        geno_out,
        snp_out,
        ind_out,
        format,
        docheck,
        strandcheck,
        polarmode,
        phasedmode,
        malexhet,
        allowdups,
        hashcheck,
        numchrom,
        xchrom,
        verbose,
    }))
}

fn main() {
    let t0 = Instant::now();
    let cfg = match parse_cli() {
        Ok(Some(c)) => c,
        Ok(None) => return,
        Err(e) => {
            eprintln!("ERROR: {e}");
            process::exit(1);
        }
    };

    match merge_datasets(&cfg) {
        Ok(stats) => {
            let in_counts: Vec<String> = stats
                .num_snps_input
                .iter()
                .map(|n| n.to_string())
                .collect();
            println!("numsnps input: {}", in_counts.join(" "));
            match cfg.format {
                OutputFormat::Eigenstrat => println!("eigenstrat output"),
                OutputFormat::PackedAncestryMap => println!("packedancestrymap output"),
            }
            println!(
                "numsnps output: {}  numindivs: {}",
                stats.num_snps_output, stats.num_indivs_output
            );
            stats.histogram.print_report();
            let tier = if stats.used_fast_tier1 {
                "tier1-lockstep"
            } else {
                "tier2-indexed"
            };
            println!(
                "##end of fast-mergeit ({tier}): {:.3} seconds elapsed",
                t0.elapsed().as_secs_f64()
            );
        }
        Err(e) => {
            eprintln!("ERROR: {e}");
            process::exit(1);
        }
    }
}
