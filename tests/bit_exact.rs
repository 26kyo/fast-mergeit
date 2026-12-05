use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicU64, Ordering};

static TEST_SEQ: AtomicU64 = AtomicU64::new(0);

fn oracle_bin() -> PathBuf {
    if let Ok(p) = std::env::var("MERGEIT_ORACLE") {
        let pb = PathBuf::from(p);
        assert!(pb.exists(), "MERGEIT_ORACLE does not exist: {}", pb.display());
        return pb;
    }
    panic!("Set MERGEIT_ORACLE to compiled AdmixTools mergeit binary");
}

fn fast_bin() -> PathBuf {
    if let Ok(p) = std::env::var("FAST_MERGEIT_BIN") {
        return PathBuf::from(p);
    }
    PathBuf::from(env!("CARGO_BIN_EXE_fast-mergeit"))
}

struct TempDir(PathBuf);

impl TempDir {
    fn new(tag: &str) -> Self {
        let seq = TEST_SEQ.fetch_add(1, Ordering::Relaxed);
        let dir = std::env::temp_dir().join(format!(
            "fast_mergeit_test_{}_{}_{}",
            std::process::id(),
            seq,
            tag
        ));
        fs::create_dir_all(&dir).unwrap();
        Self(dir)
    }

    fn path(&self) -> &Path {
        &self.0
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn write_ds(dir: &Path, name: &str, snps: &[&str], inds: &[&str], genos: &[&str]) -> PathBuf {
    let prefix = dir.join(name);
    fs::write(format!("{}.snp", prefix.display()), snps.join("\n") + "\n").unwrap();
    fs::write(format!("{}.ind", prefix.display()), inds.join("\n") + "\n").unwrap();
    fs::write(format!("{}.geno", prefix.display()), genos.join("\n") + "\n").unwrap();
    prefix
}

fn run_mergeit_par(bin: &Path, par_path: &Path, workdir: &Path) {
    let out = Command::new(bin)
        .arg("-p")
        .arg(par_path)
        .current_dir(workdir)
        .output()
        .expect("failed to launch mergeit");
    assert!(
        out.status.success(),
        "{} failed:\nstdout:\n{}\nstderr:\n{}",
        bin.display(),
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
}

fn assert_triplets_byte_equal(a: &Path, b: &Path, label: &str) {
    for ext in ["ind", "snp", "geno"] {
        let pa = PathBuf::from(format!("{}.{ext}", a.display()));
        let pb = PathBuf::from(format!("{}.{ext}", b.display()));
        let ba = fs::read(&pa).unwrap_or_else(|e| panic!("read {}: {e}", pa.display()));
        let bb = fs::read(&pb).unwrap_or_else(|e| panic!("read {}: {e}", pb.display()));
        if ba != bb {
            let pos = ba.iter().zip(bb.iter()).position(|(x, y)| x != y).unwrap_or(ba.len().min(bb.len()));
            panic!(
                "byte mismatch on .{ext} for {label}: len {} vs {}, first diff at byte {pos} ({:?} vs {:?})",
                ba.len(),
                bb.len(),
                ba.get(pos),
                bb.get(pos),
            );
        }
    }
}

fn make_par(
    dir: &Path,
    name: &str,
    p1: &Path,
    p2: &Path,
    out: &Path,
    fmt: &str,
    extra: &[&str],
) -> PathBuf {
    let mut lines = vec![
        format!("geno1: {}.geno  ", p1.display()), // trailing spaces like real user parfiles
        format!("snp1: {}.snp", p1.display()),
        format!("ind1: {}.ind", p1.display()),
        format!("geno2: {}.geno", p2.display()),
        format!("snp2: {}.snp", p2.display()),
        format!("ind2: {}.ind", p2.display()),
        format!("genooutfilename: {}.geno", out.display()),
        format!("snpoutfilename: {}.snp", out.display()),
        format!("indoutfilename: {}.ind", out.display()),
        format!("outputformat: {fmt}"),
    ];
    for e in extra {
        lines.push((*e).to_string());
    }
    let p = dir.join(name);
    fs::write(&p, lines.join("\n") + "\n").unwrap();
    p
}

#[test]
fn two_way_aligned_tier1_both_formats() {
    let tmp = TempDir::new("aligned");
    let d = tmp.path();
    let snps = [
        "rs1 1 0.001000 1000 A G",
        "rs2 1 0.002000 2000 C T",
        "rs3 30 0.003000 3000 G A",
        "rsX 31 0.004000 4000 A C",
    ];
    let p1 = write_ds(
        d,
        "p1",
        &snps,
        &["M1 M POP1", "F1 F POP1"],
        &["01", "29", "10", "12"],
    );
    let p2 = write_ds(
        d,
        "p2",
        &snps,
        &["M2 M POP2", "F2 F POP2"],
        &["20", "01", "92", "10"],
    );

    for fmt in ["EIGENSTRAT", "PACKEDANCESTRYMAP"] {
        let out_c = d.join(format!("c_{fmt}"));
        let out_r_par = d.join(format!("rpar_{fmt}"));
        let out_r_cli = d.join(format!("rcli_{fmt}"));

        let par_c = make_par(
            d,
            &format!("par_c_{fmt}"),
            &p1,
            &p2,
            &out_c,
            fmt,
            &["numchrom: 30", "strandcheck: NO"],
        );
        run_mergeit_par(&oracle_bin(), &par_c, d);

        let par_r = make_par(
            d,
            &format!("par_r_{fmt}"),
            &p1,
            &p2,
            &out_r_par,
            fmt,
            &["numchrom: 30", "strandcheck: NO"],
        );
        run_mergeit_par(&fast_bin(), &par_r, d);
        assert_triplets_byte_equal(&out_c, &out_r_par, &format!("tier1 par {fmt}"));

        let st = Command::new(fast_bin())
            .args([
                "--in",
                &p1.to_string_lossy(),
                &format!("{}.geno", p2.display()), // test stripping .geno suffix
                "--out",
                &out_r_cli.to_string_lossy(),
                "--format",
                fmt,
                "--numchrom",
                "30",
                "--strandcheck",
                "NO",
            ])
            .output()
            .unwrap();
        assert!(st.status.success(), "{}", String::from_utf8_lossy(&st.stderr));
        assert_triplets_byte_equal(&out_c, &out_r_cli, &format!("tier1 cli {fmt}"));
    }

    // Now test PACKED + EIGENSTRAT mixed input (Tier 1)
    let out_mix_c = d.join("mix_c");
    let out_mix_r = d.join("mix_r");
    let p1_packed = d.join("c_PACKEDANCESTRYMAP");
    let par_mc = make_par(
        d,
        "par_mix_c",
        &p1_packed,
        &p2,
        &out_mix_c,
        "PACKEDANCESTRYMAP",
        &["numchrom: 30", "strandcheck: NO", "allowdups: YES"],
    );
    let par_mr = make_par(
        d,
        "par_mix_r",
        &p1_packed,
        &p2,
        &out_mix_r,
        "PACKEDANCESTRYMAP",
        &["numchrom: 30", "strandcheck: NO", "allowdups: YES"],
    );
    run_mergeit_par(&oracle_bin(), &par_mc, d);
    run_mergeit_par(&fast_bin(), &par_mr, d);
    assert_triplets_byte_equal(&out_mix_c, &out_mix_r, "packed+eigenstrat allowdups");
}

#[test]
fn scrambled_flips_strandcheck_x_ignore_and_gpos0() {
    let tmp = TempDir::new("complex");
    let d = tmp.path();

    // Unsorted + gpos=0 + X backfill + A/T drop + flip + complement + Ignore indiv
    let p1 = write_ds(
        d,
        "p1",
        &[
            "s_at 1 0.0 100 A T",
            "s_flip 1 0.0 200 C A",
            "s_comp 2 0.0 300 A G",
            "s_x 2 0.0 400 C X",
            "s_only1 3 0.0 500 G T",
            "s_mis 3 0.0 600 A C",
        ],
        &["I1 M POP1", "IGN1 F Ignore", "I2 F POP1"],
        &["012", "210", "029", "012", "111", "000"],
    );
    // Scrambled order in p2!
    let p2 = write_ds(
        d,
        "p2",
        &[
            "s_mis 3 0.0 600 A G",   // mismatch -> drop
            "s_x 2 0.0 400 T C",     // flips & backfills p1 X -> T (with strandcheck YES: comp? wait A/C vs T/C)
            "s_comp 2 0.0 300 T C",  // complement of A/G when strandcheck YES
            "s_flip 1 0.0 200 A C",  // flipped
            "s_at 1 0.0 100 A T",    // A/T dropped when strandcheck YES, kept when NO
        ],
        &["I3 M POP2", "I4 F POP2"],
        &["12", "02", "20", "01", "21"],
    );

    for (strand, fmt) in [
        ("YES", "EIGENSTRAT"),
        ("YES", "PACKEDANCESTRYMAP"),
        ("NO", "EIGENSTRAT"),
        ("NO", "PACKEDANCESTRYMAP"),
    ] {
        let oc = d.join(format!("c_{strand}_{fmt}"));
        let or_ = d.join(format!("r_{strand}_{fmt}"));
        let pc = make_par(
            d,
            &format!("pc_{strand}_{fmt}"),
            &p1,
            &p2,
            &oc,
            fmt,
            &[&format!("strandcheck: {strand}"), "numchrom: 29"],
        );
        let pr = make_par(
            d,
            &format!("pr_{strand}_{fmt}"),
            &p1,
            &p2,
            &or_,
            fmt,
            &[&format!("strandcheck: {strand}"), "numchrom: 29"],
        );
        run_mergeit_par(&oracle_bin(), &pc, d);
        run_mergeit_par(&fast_bin(), &pr, d);
        assert_triplets_byte_equal(&oc, &or_, &format!("complex {strand} {fmt}"));
    }
}

#[test]
fn four_way_single_pass_matches_chained_mergeit() {
    let tmp = TempDir::new("nway");
    let d = tmp.path();

    let p1 = write_ds(
        d,
        "ds1",
        &[
            "snp1 1 0.001 100 A G",
            "snp2 1 0.002 200 C T",
            "snp3 2 0.003 300 G A",
            "snp4 2 0.004 400 T C",
            "snp5 3 0.005 500 A C",
        ],
        &["S1 M P1", "S2 F P1"],
        &["01", "29", "10", "22", "02"],
    );
    // Custom _mod.snp and _pop.ind names for ds2
    fs::write(
        d.join("ds2_mod.snp"),
        "snp5 3 0.005 500 C A\nsnp3 2 0.003 300 G A\nsnp2 1 0.002 200 T C\nsnp1 1 0.001 100 A G\n",
    )
    .unwrap();
    fs::write(d.join("ds2_pop.ind"), "S3 M P2\nS4 F P2\n").unwrap();
    fs::write(d.join("ds2.geno"), "02\n91\n12\n20\n").unwrap();

    let p3 = write_ds(
        d,
        "ds3",
        &[
            "snp1 1 0.001 100 G A",
            "snp2 1 0.002 200 C T",
            "snp3 2 0.003 300 A G",
            "snp5 3 0.005 500 A C",
        ],
        &["S5 M P3", "S6 F Ignore", "S7 F P3"],
        &["201", "190", "012", "221"],
    );
    let p4 = write_ds(
        d,
        "ds4",
        &[
            "snp1 1 0.001 100 A G",
            "snp2 1 0.002 200 C T",
            "snp5 3 0.005 500 A C",
        ],
        &["S8 M P4"],
        &["1", "0", "2"],
    );

    // Chained C oracle: (((ds1 + ds2) + ds3) + ds4)
    let c12 = d.join("c12");
    let c123 = d.join("c123");
    let c1234_eig = d.join("c1234_eig");
    let c1234_pam = d.join("c1234_pam");

    let par1 = d.join("c_p1");
    fs::write(
        &par1,
        format!(
            "geno1: {}.geno\nsnp1: {}.snp\nind1: {}.ind\n\
             geno2: {}/ds2.geno\nsnp2: {}/ds2_mod.snp\nind2: {}/ds2_pop.ind\n\
             genooutfilename: {}.geno\nsnpoutfilename: {}.snp\nindoutfilename: {}.ind\n\
             outputformat: EIGENSTRAT\nstrandcheck: NO\nnumchrom: 30\n",
            p1.display(),
            p1.display(),
            p1.display(),
            d.display(),
            d.display(),
            d.display(),
            c12.display(),
            c12.display(),
            c12.display()
        ),
    )
    .unwrap();
    run_mergeit_par(&oracle_bin(), &par1, d);

    let par2 = make_par(
        d,
        "c_p2",
        &c12,
        &p3,
        &c123,
        "PACKEDANCESTRYMAP",
        &["strandcheck: NO", "numchrom: 30"],
    );
    run_mergeit_par(&oracle_bin(), &par2, d);

    let par3e = make_par(
        d,
        "c_p3e",
        &c123,
        &p4,
        &c1234_eig,
        "EIGENSTRAT",
        &["strandcheck: NO", "numchrom: 30"],
    );
    run_mergeit_par(&oracle_bin(), &par3e, d);

    let par3p = make_par(
        d,
        "c_p3p",
        &c123,
        &p4,
        &c1234_pam,
        "PACKEDANCESTRYMAP",
        &["strandcheck: NO", "numchrom: 30"],
    );
    run_mergeit_par(&oracle_bin(), &par3p, d);

    // Single-pass 4-way fast-mergeit with comma-triple spec for ds2!
    for (fmt, expected) in [
        ("EIGENSTRAT", &c1234_eig),
        ("PACKEDANCESTRYMAP", &c1234_pam),
    ] {
        let out_r = d.join(format!("r_4way_{fmt}"));
        let ds2_triple = format!(
            "{}/ds2.geno,{}/ds2_mod.snp,{}/ds2_pop.ind",
            d.display(),
            d.display(),
            d.display()
        );
        let st = Command::new(fast_bin())
            .args([
                "--in",
                &p1.to_string_lossy(),
                &ds2_triple,
                &p3.to_string_lossy(),
                &p4.to_string_lossy(),
                "--out",
                &out_r.to_string_lossy(),
                "--format",
                fmt,
                "--strandcheck",
                "NO",
                "--numchrom",
                "30",
            ])
            .output()
            .unwrap();
        assert!(st.status.success(), "{}", String::from_utf8_lossy(&st.stderr));
        assert_triplets_byte_equal(expected, &out_r, &format!("4-way {fmt}"));
    }
}

#[test]
fn duplicate_individual_error_without_allowdups() {
    let tmp = TempDir::new("dup_err");
    let d = tmp.path();
    let p1 = write_ds(d, "p1", &["s1 1 0.001 10 A G"], &["DUP1 M POP"], &["0"]);
    let p2 = write_ds(d, "p2", &["s1 1 0.001 10 A G"], &["DUP1 M POP"], &["2"]);
    let out = d.join("out");

    let st = Command::new(fast_bin())
        .args([
            "--in",
            &p1.to_string_lossy(),
            &p2.to_string_lossy(),
            "--out",
            &out.to_string_lossy(),
        ])
        .output()
        .unwrap();
    assert!(!st.status.success());
    let err = String::from_utf8_lossy(&st.stderr);
    assert!(err.contains("dup ind"), "unexpected stderr: {err}");
}

#[test]
fn partial_tier1_fallback_polarmode_phased_ind1_and_inlist() {
    let tmp = TempDir::new("edge_cases");
    let d = tmp.path();

    // First 3 SNPs aligned (Tier 1 writes them!), 4th SNP missing in p2 -> falls back to Tier 2 & truncates cleanly!
    let p1 = write_ds(
        d,
        "p1",
        &[
            "s1 1 0.001 100 A G",
            "s2 1 0.002 200 C T",
            "s3 1 0.003 300 G A",
            "s4 1 0.004 400 A C",
            "s5 2 0.005 500 T G",
        ],
        &["A1 M POP1", "A2 F POP1"],
        &["01", "10", "00", "11", "01"],
    );
    let p2 = write_ds(
        d,
        "p2",
        &[
            "s1 1 0.001 100 A G",
            "s2 1 0.002 200 C T",
            "s3 1 0.003 300 G A",
            "s5 2 0.005 500 T G",
        ],
        &["B1 M POP2", "A1 M POP2"],
        &["10", "01", "11", "10"],
    );

    // Override ind1
    let ind1_ov = d.join("override.ind");
    fs::write(&ind1_ov, "A1 M NEWPOP1\nA2 F NEWPOP1\n").unwrap();

    for (extra, mode_tag) in [
        (&["polarmode: YES", "phasedmode: YES", "allowdups: YES"][..], "polar_phased"),
        (&["strandcheck: YES", "allowdups: YES"][..], "strand_yes"),
    ] {
        for fmt in ["EIGENSTRAT", "PACKEDANCESTRYMAP"] {
            let oc = d.join(format!("oc_{mode_tag}_{fmt}"));
            let or_ = d.join(format!("or_{mode_tag}_{fmt}"));
            let mut par_lines = vec![
                format!("geno1: {}.geno", p1.display()),
                format!("snp1: {}.snp", p1.display()),
                format!("ind1: {}", ind1_ov.display()),
                format!("geno2: {}.geno", p2.display()),
                format!("snp2: {}.snp", p2.display()),
                format!("ind2: {}.ind", p2.display()),
                format!("genooutfilename: {}.geno", oc.display()),
                format!("snpoutfilename: {}.snp", oc.display()),
                format!("indoutfilename: {}.ind", oc.display()),
                format!("outputformat: {fmt}"),
                "numchrom: 30".to_string(),
            ];
            for x in extra {
                par_lines.push((*x).to_string());
            }
            let par_c = d.join(format!("pc_{mode_tag}_{fmt}"));
            fs::write(&par_c, par_lines.join("\n") + "\n").unwrap();
            run_mergeit_par(&oracle_bin(), &par_c, d);

            let list_file = d.join("in.list");
            fs::write(&list_file, format!("# comment\n{}\n{}\n", p1.display(), p2.display())).unwrap();

            let mut cmd = Command::new(fast_bin());
            cmd.args([
                "--in-list",
                &list_file.to_string_lossy(),
                "--ind1",
                &ind1_ov.to_string_lossy(),
                "--out",
                &or_.to_string_lossy(),
                "--format",
                fmt,
                "--numchrom",
                "30",
                "--allowdups",
                "YES",
            ]);
            if mode_tag == "polar_phased" {
                cmd.args(["--polarmode", "YES", "--phasedmode", "YES"]);
            } else {
                cmd.args(["--strandcheck", "YES"]);
            }
            let st = cmd.output().unwrap();
            assert!(st.status.success(), "{}", String::from_utf8_lossy(&st.stderr));
            assert_triplets_byte_equal(&oc, &or_, &format!("{mode_tag} {fmt}"));
        }
    }
}


#[test]
fn gpos_not_monotonic_with_physpos_and_gpos_zero_tier1() {
    let tmp = TempDir::new("gdis");
    let d = tmp.path();
    // (name, snps, expect tier1 in fast-mergeit)
    let cases: [(&str, [&str; 3], bool); 2] = [
        // gpos decreases while physpos increases: C sorts by (chrom, physpos) only => already ordered, Tier 1
        ("gnm", ["a 1 0.003 100 A G", "b 1 0.001 200 C T", "c 2 0.002 300 G A"], true),
        // all gpos == 0: C derives gpos = 1e-8*physpos; aligned inputs stay in Tier 1
        ("g0", ["a 1 0 100 A G", "b 1 0 200 C T", "c 2 0 300 G A"], true),
    ];
    for (tag, snps, tier1) in cases {
        let p1 = write_ds(d, &format!("{tag}_1"), &snps, &["M1 M P1"], &["0", "1", "2"]);
        let p2 = write_ds(d, &format!("{tag}_2"), &snps, &["M2 M P2"], &["2", "1", "0"]);
        for fmt in ["EIGENSTRAT", "PACKEDANCESTRYMAP"] {
            let oc = d.join(format!("c_{tag}_{fmt}"));
            let or_ = d.join(format!("r_{tag}_{fmt}"));
            let extra = ["strandcheck: NO", "numchrom: 30"];
            run_mergeit_par(&oracle_bin(), &make_par(d, &format!("pc_{tag}_{fmt}"), &p1, &p2, &oc, fmt, &extra), d);
            let out = Command::new(fast_bin())
                .arg("-p")
                .arg(make_par(d, &format!("pr_{tag}_{fmt}"), &p1, &p2, &or_, fmt, &extra))
                .current_dir(d)
                .output()
                .unwrap();
            assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
            let so = String::from_utf8_lossy(&out.stdout);
            assert_eq!(so.contains("tier1-lockstep"), tier1, "tier choice for {tag}: {so}");
            assert_triplets_byte_equal(&oc, &or_, &format!("{tag} {fmt}"));
        }
    }
}

struct XorShift64(u64);

impl XorShift64 {
    fn next(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }

    fn shuffle<T>(&mut self, slice: &mut [T]) {
        for i in (1..slice.len()).rev() {
            let j = (self.next() as usize) % (i + 1);
            slice.swap(i, j);
        }
    }
}

fn c_hashit(bytes: &[u8]) -> i32 {
    let mut h: i32 = 0;
    for &b in bytes {
        h = h.wrapping_mul(23).wrapping_add((b as i8) as i32);
    }
    h
}

fn c_hasharr<'a>(items: impl IntoIterator<Item = &'a [u8]>) -> i32 {
    let mut h: i32 = 0;
    for it in items {
        h = h.wrapping_mul(17) ^ c_hashit(it);
    }
    h
}

fn write_packed_ds(
    dir: &Path,
    name: &str,
    snps: &[String],
    inds: &[String],
    geno_rows: &[String],
) -> PathBuf {
    let prefix = dir.join(name);
    fs::write(format!("{}.snp", prefix.display()), snps.join("\n") + "\n").unwrap();
    fs::write(format!("{}.ind", prefix.display()), inds.join("\n") + "\n").unwrap();

    let ind_ids: Vec<&[u8]> = inds
        .iter()
        .map(|l| l.split_whitespace().next().unwrap().as_bytes())
        .collect();
    let snp_ids: Vec<&[u8]> = snps
        .iter()
        .map(|l| l.split_whitespace().next().unwrap().as_bytes())
        .collect();
    let ihash = c_hasharr(ind_ids);
    let shash = c_hasharr(snp_ids);

    let nind = inds.len();
    let nsnp = snps.len();
    let rlen = ((nind * 2).div_ceil(8)).max(48);
    let mut bytes = vec![0u8; rlen * (nsnp + 1)];
    let hdr = format!("GENO {:7} {:7} {:x} {:x}", nind, nsnp, ihash as u32, shash as u32);
    bytes[..hdr.len()].copy_from_slice(hdr.as_bytes());

    for (r, row_str) in geno_rows.iter().enumerate() {
        let base = (r + 1) * rlen;
        for (k, ch) in row_str.bytes().enumerate() {
            let g = match ch {
                b'0' => 0u8,
                b'1' => 1u8,
                b'2' => 2u8,
                _ => 3u8,
            };
            bytes[base + (k >> 2)] |= g << ((3 - (k & 3)) << 1);
        }
    }
    fs::write(format!("{}.geno", prefix.display()), bytes).unwrap();
    prefix
}

fn comp_allele(a: u8) -> u8 {
    match a {
        b'A' => b'T',
        b'T' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        _ => a,
    }
}

#[test]
fn stress_unsorted_p1_and_pn_with_flips_and_dups() {
    let tmp = TempDir::new("stress_unsorted");
    let d = tmp.path();
    let mut rng = XorShift64(0xDEAD_BEEF_CAFE_1234);

    let n_snps = 300usize;
    let pairs: [(u8, u8); 6] = [
        (b'A', b'G'),
        (b'C', b'T'),
        (b'G', b'A'),
        (b'T', b'C'),
        (b'A', b'T'), // A/T ambiguous
        (b'C', b'G'), // C/G ambiguous
    ];

    let mut p1_items: Vec<(String, String)> = Vec::new();
    let mut p2_items: Vec<(String, String)> = Vec::new();
    let mut p3_items: Vec<(String, String)> = Vec::new();

    let n1 = 17usize;
    let n2 = 19usize;
    let n3 = 15usize;
    let gchars = [b'0', b'1', b'2', b'9'];

    let rand_geno = |n: usize, r: &mut XorShift64| -> String {
        (0..n).map(|_| gchars[(r.next() as usize) % 4] as char).collect()
    };

    for i in 0..n_snps {
        let id = format!("rs_{i:04}");
        let mut chrom = 1 + (i / 30);
        let ppos = ((i % 30) + 1) * 1000;
        let gpos_cm = (ppos as f64) * 1e-6 * 100.0 + if i == 0 { 150.0 } else { 0.0 }; // >100 triggers cM conversion
        let (a1, a2) = pairs[i % pairs.len()];

        // Include some invalid chrom=0 SNPs to verify ignore handling
        if i % 47 == 5 {
            chrom = 0;
        }

        // P1: occasionally put 'X' in allele 2 for non-ambiguous SNPs
        let p1_a2 = if i % 13 == 1 && (a1, a2) != (b'A', b'T') && (a1, a2) != (b'C', b'G') {
            b'X'
        } else {
            a2
        };
        p1_items.push((
            format!("{id} {chrom} {gpos_cm:.6} {ppos} {} {}", a1 as char, p1_a2 as char),
            rand_geno(n1, &mut rng),
        ));

        // P2: drop ~10%, otherwise vary allele orientation/strand/X/mismatch
        if i % 10 != 3 {
            let mode = i % 7;
            let (b1, b2) = match mode {
                0 => (a1, a2),                                     // exact
                1 => (a2, a1),                                     // direct flip
                2 => (comp_allele(a1), comp_allele(a2)),           // complement
                3 => (comp_allele(a2), comp_allele(a1)),           // complement + flip
                4 if p1_a2 != b'X' => (a1, b'X'),                  // X in P2
                5 if p1_a2 != b'X' => (a2, b'X'),                  // X in P2 + flip
                6 => (b'A', b'C'),                                 // deliberate mismatch on some
                _ => (a1, a2),
            };
            let gpos_m = (ppos as f64) * 1e-8;
            p2_items.push((
                format!("{id} {chrom} {gpos_m:.6} {ppos} {} {}", b1 as char, b2 as char),
                rand_geno(n2, &mut rng),
            ));
        }

        // P3: drop ~12%, test flips & complements
        if i % 8 != 2 {
            let (c1, c2) = match i % 4 {
                0 => (a1, a2),
                1 => (a2, a1),
                2 => (comp_allele(a1), comp_allele(a2)),
                _ => (comp_allele(a2), comp_allele(a1)),
            };
            let gpos_m = (ppos as f64) * 1e-8;
            p3_items.push((
                format!("{id} {chrom} {gpos_m:.6} {ppos} {} {}", c1 as char, c2 as char),
                rand_geno(n3, &mut rng),
            ));
        }
    }

    // Shuffle P1, P2, P3 independently!
    rng.shuffle(&mut p1_items);
    rng.shuffle(&mut p2_items);
    rng.shuffle(&mut p3_items);

    let write_vec = |name: &str, items: &[(String, String)], inds: &[String]| -> PathBuf {
        let snps: Vec<String> = items.iter().map(|x| x.0.clone()).collect();
        let genos: Vec<String> = items.iter().map(|x| x.1.clone()).collect();
        let snp_refs: Vec<&str> = snps.iter().map(|s| s.as_str()).collect();
        let ind_refs: Vec<&str> = inds.iter().map(|s| s.as_str()).collect();
        let geno_refs: Vec<&str> = genos.iter().map(|s| s.as_str()).collect();
        write_ds(d, name, &snp_refs, &ind_refs, &geno_refs)
    };

    let inds1: Vec<String> = (0..n1)
        .map(|k| {
            let grp = if k % 5 == 0 { "Ignore" } else { "POP1" };
            format!("S1_{k} {} {grp}", if k % 2 == 0 { "M" } else { "F" })
        })
        .collect();
    let inds2: Vec<String> = (0..n2)
        .map(|k| {
            if k == 2 {
                "S1_1 M POP2".to_string() // duplicate with active S1_1 -> killed by allowdups
            } else if k == 4 {
                "S1_0 M POP2".to_string() // duplicate with Ignore S1_0 -> kept!
            } else {
                format!("S2_{k} {} POP2", if k % 2 == 0 { "M" } else { "F" })
            }
        })
        .collect();
    let inds3: Vec<String> = (0..n3)
        .map(|k| {
            let grp = if k == 7 { "Ignore" } else { "POP3" };
            format!("S3_{k} {} {grp}", if k % 2 == 0 { "M" } else { "F" })
        })
        .collect();

    let p1 = write_vec("u1", &p1_items, &inds1);
    let p2 = write_vec("u2", &p2_items, &inds2);
    let p3 = write_vec("u3", &p3_items, &inds3);

    for strand in ["YES", "NO"] {
        for fmt in ["EIGENSTRAT", "PACKEDANCESTRYMAP"] {
            let c12 = d.join(format!("c12_{strand}_{fmt}"));
            let c123 = d.join(format!("c123_{strand}_{fmt}"));
            let r123 = d.join(format!("r123_{strand}_{fmt}"));

            let par1 = make_par(
                d,
                &format!("p12_{strand}_{fmt}"),
                &p1,
                &p2,
                &c12,
                fmt,
                &[
                    &format!("strandcheck: {strand}"),
                    "allowdups: YES",
                    "numchrom: 30",
                ],
            );
            run_mergeit_par(&oracle_bin(), &par1, d);
            let par2 = make_par(
                d,
                &format!("p123_{strand}_{fmt}"),
                &c12,
                &p3,
                &c123,
                fmt,
                &[
                    &format!("strandcheck: {strand}"),
                    "allowdups: YES",
                    "numchrom: 30",
                ],
            );
            run_mergeit_par(&oracle_bin(), &par2, d);

            let st = Command::new(fast_bin())
                .args([
                    "--in",
                    &p1.to_string_lossy(),
                    &p2.to_string_lossy(),
                    &p3.to_string_lossy(),
                    "--out",
                    &r123.to_string_lossy(),
                    "--format",
                    fmt,
                    "--strandcheck",
                    strand,
                    "--allowdups",
                    "YES",
                    "--numchrom",
                    "30",
                ])
                .output()
                .unwrap();
            assert!(st.status.success(), "{}", String::from_utf8_lossy(&st.stderr));
            assert_triplets_byte_equal(&c123, &r123, &format!("stress_unsorted {strand} {fmt}"));
        }
    }
}

#[test]
fn stress_large_packed_alignments_sex_chroms_and_polar_phased() {
    let tmp = TempDir::new("stress_packed");
    let d = tmp.path();
    let mut rng = XorShift64(0x1234_5678_9ABC_DEF0);

    // 73 + 62 + 59 + 67 = 261 samples (>192 so rlen > 48, hitting mod-4 offsets 1, 2, 3, 1)
    let sizes = [73usize, 62, 59, 67];
    let n_snps = 500usize;
    let chroms = ["1", "2", "30", "X", "Y", "MT", "XY"];

    let mut inds_all: Vec<Vec<String>> = Vec::new();
    for (ds, &sz) in sizes.iter().enumerate() {
        let v = (0..sz)
            .map(|k| format!("D{ds}_{k} {} POP{ds}", if k % 2 == 0 { "M" } else { "F" }))
            .collect();
        inds_all.push(v);
    }

    let mut snps_base: Vec<String> = Vec::new();
    let mut snps_flip: Vec<String> = Vec::new();
    for i in 0..n_snps {
        let ch = chroms[(i * chroms.len()) / n_snps];
        let ppos = (i + 1) * 1000;
        let gpos = (ppos as f64) * 1e-8;
        let (a1, a2) = match i % 4 {
            0 => ('A', 'G'),
            1 => ('C', 'T'),
            2 => ('G', 'A'),
            _ => ('T', 'C'),
        };
        snps_base.push(format!("snp_{i:04} {ch} {gpos:.6} {ppos} {a1} {a2}"));
        let (b1, b2) = if i % 3 == 0 { (a2, a1) } else { (a1, a2) };
        snps_flip.push(format!("snp_{i:04} {ch} {gpos:.6} {ppos} {b1} {b2}"));
    }

    let gchars = [b'0', b'1', b'2', b'9'];
    let mut genos_diploid: Vec<Vec<String>> = vec![Vec::new(); 4];
    for ds in 0..4 {
        for i in 0..n_snps {
            if ds == 2 && i % 29 == 7 {
                // Enhanced 'X' all-missing EIGENSTRAT row
                genos_diploid[ds].push("X".to_string());
            } else {
                let row: String = (0..sizes[ds])
                    .map(|_| gchars[(rng.next() as usize) % 4] as char)
                    .collect();
                genos_diploid[ds].push(row);
            }
        }
    }

    // DS0: PACKED, DS1: PACKED (flipped), DS2: EIGENSTRAT (with 'X' rows), DS3: PACKED (flipped)
    let p0 = write_packed_ds(d, "pk0", &snps_base, &inds_all[0], &genos_diploid[0]);
    let p1 = write_packed_ds(d, "pk1", &snps_flip, &inds_all[1], &genos_diploid[1]);
    let p2 = write_ds(
        d,
        "eg2",
        &snps_base.iter().map(|s| s.as_str()).collect::<Vec<_>>(),
        &inds_all[2].iter().map(|s| s.as_str()).collect::<Vec<_>>(),
        &genos_diploid[2].iter().map(|s| s.as_str()).collect::<Vec<_>>(),
    );
    let p3 = write_packed_ds(d, "pk3", &snps_flip, &inds_all[3], &genos_diploid[3]);

    for malexhet in ["NO", "YES"] {
        for fmt in ["PACKEDANCESTRYMAP", "EIGENSTRAT"] {
            let c01 = d.join(format!("c01_{malexhet}_{fmt}"));
            let c012 = d.join(format!("c012_{malexhet}_{fmt}"));
            let c0123 = d.join(format!("c0123_{malexhet}_{fmt}"));
            let r0123 = d.join(format!("r0123_{malexhet}_{fmt}"));

            let extra = [
                "numchrom: 30",
                "strandcheck: YES",
                &format!("malexhet: {malexhet}"),
            ];
            run_mergeit_par(&oracle_bin(), &make_par(d, &format!("p01_{malexhet}_{fmt}"), &p0, &p1, &c01, "PACKEDANCESTRYMAP", &extra), d);
            run_mergeit_par(&oracle_bin(), &make_par(d, &format!("p012_{malexhet}_{fmt}"), &c01, &p2, &c012, "PACKEDANCESTRYMAP", &extra), d);
            run_mergeit_par(&oracle_bin(), &make_par(d, &format!("p0123_{malexhet}_{fmt}"), &c012, &p3, &c0123, fmt, &extra), d);

            let st = Command::new(fast_bin())
                .args([
                    "--in",
                    &p0.to_string_lossy(),
                    &p1.to_string_lossy(),
                    &p2.to_string_lossy(),
                    &p3.to_string_lossy(),
                    "--out",
                    &r0123.to_string_lossy(),
                    "--format",
                    fmt,
                    "--numchrom",
                    "30",
                    "--strandcheck",
                    "YES",
                    "--malexhet",
                    malexhet,
                ])
                .output()
                .unwrap();
            assert!(st.status.success(), "{}", String::from_utf8_lossy(&st.stderr));
            assert_triplets_byte_equal(&c0123, &r0123, &format!("stress_packed {malexhet} {fmt}"));
        }
    }

    // Direct 2-way mixed PACKED (p0) + EIGENSTRAT (p2) check with malexhet: NO
    for fmt in ["PACKEDANCESTRYMAP", "EIGENSTRAT"] {
        let c02 = d.join(format!("c02_{fmt}"));
        let r02 = d.join(format!("r02_{fmt}"));
        let extra = ["numchrom: 30", "strandcheck: YES", "malexhet: NO"];
        run_mergeit_par(&oracle_bin(), &make_par(d, &format!("p02_{fmt}"), &p0, &p2, &c02, fmt, &extra), d);
        let st = Command::new(fast_bin())
            .args([
                "--in",
                &p0.to_string_lossy(),
                &p2.to_string_lossy(),
                "--out",
                &r02.to_string_lossy(),
                "--format",
                fmt,
                "--numchrom",
                "30",
                "--strandcheck",
                "YES",
                "--malexhet",
                "NO",
            ])
            .output()
            .unwrap();
        assert!(st.status.success(), "{}", String::from_utf8_lossy(&st.stderr));
        assert_triplets_byte_equal(&c02, &r02, &format!("stress_packed_2way_mix {fmt}"));
    }

    // Separate polarmode + phasedmode stress check (0/1/9 genotypes only)
    let pchars = [b'0', b'1', b'9'];
    let mut genos_phased: Vec<Vec<String>> = vec![Vec::new(); 2];
    for ds in 0..2 {
        for _ in 0..n_snps {
            let row: String = (0..sizes[ds])
                .map(|_| pchars[(rng.next() as usize) % 3] as char)
                .collect();
            genos_phased[ds].push(row);
        }
    }
    let pp0 = write_packed_ds(d, "pp0", &snps_base, &inds_all[0], &genos_phased[0]);
    let pp1 = write_packed_ds(d, "pp1", &snps_base, &inds_all[1], &genos_phased[1]);
    for fmt in ["PACKEDANCESTRYMAP", "EIGENSTRAT"] {
        let oc = d.join(format!("oc_pp_{fmt}"));
        let or_ = d.join(format!("or_pp_{fmt}"));
        let extra = ["numchrom: 30", "polarmode: YES", "phasedmode: YES"];
        run_mergeit_par(&oracle_bin(), &make_par(d, &format!("par_pp_{fmt}"), &pp0, &pp1, &oc, fmt, &extra), d);
        let st = Command::new(fast_bin())
            .args([
                "--in",
                &pp0.to_string_lossy(),
                &pp1.to_string_lossy(),
                "--out",
                &or_.to_string_lossy(),
                "--format",
                fmt,
                "--numchrom",
                "30",
                "--polarmode",
                "YES",
                "--phasedmode",
                "YES",
            ])
            .output()
            .unwrap();
        assert!(st.status.success(), "{}", String::from_utf8_lossy(&st.stderr));
        assert_triplets_byte_equal(&oc, &or_, &format!("stress_polar_phased {fmt}"));
    }
}

#[test]
fn real_species_patterns_chicken_donkey_horse() {
    let tmp = TempDir::new("species_patterns");
    let d = tmp.path();

    // (a) Chicken: telomeric row 0 has gpos=6.0e-6 (<=1e-5), later rows >1e-5, numchrom=32, >20-char IDs
    let c1 = write_ds(
        d,
        "chk1",
        &[
            "CM027690.1:123456789:T:A 1 0.000006 563 A C",
            "1:569:G:A 1 0.000020 2000 A G",
            "32:100:C:T 32 0.000030 3000 C T",
        ],
        &["100S U Modern"],
        &["0", "1", "2"],
    );
    let c2 = write_ds(
        d,
        "chk2",
        &[
            "CM027690.1:123456789:T:A 1 6.0e-6 563 A C",
            "1:569:G:A 1 2.0e-5 2000 A G",
            "32:100:C:T 32 3.0e-5 3000 C T",
        ],
        &["SDAV001 U Unknown"],
        &["9", "0", "1"],
    );
    let oc_chk = d.join("oc_chk");
    let or_chk = d.join("or_chk");
    run_mergeit_par(
        &oracle_bin(),
        &make_par(d, "p_chk", &c1, &c2, &oc_chk, "EIGENSTRAT", &["numchrom: 32", "strandcheck: NO"]),
        d,
    );
    let st_chk = Command::new(fast_bin())
        .args([
            "--in",
            &c1.to_string_lossy(),
            &c2.to_string_lossy(),
            "--out",
            &or_chk.to_string_lossy(),
            "--format",
            "EIGENSTRAT",
            "--numchrom",
            "32",
            "--strandcheck",
            "NO",
        ])
        .output()
        .unwrap();
    assert!(st_chk.status.success(), "{}", String::from_utf8_lossy(&st_chk.stderr));
    assert!(String::from_utf8_lossy(&st_chk.stdout).contains("tier1-lockstep"));
    assert_triplets_byte_equal(&oc_chk, &or_chk, "chicken_telomere_longid");

    // (b) Horse: ds1 non-zero gpos + ds2 all-zero 0.0 gpos + default numchrom=22
    let h1 = write_ds(
        d,
        "hrs1",
        &[
            "chr1_1308 1 0.000013 1308 G C",
            "chr1_1366 1 0.000014 1366 G T",
            "chr23_500 23 0.000005 500 A G",
        ],
        &["ADNUB33 U Control"],
        &["2", "0", "1"],
    );
    let h2 = write_ds(
        d,
        "hrs2",
        &[
            "chr1_1308 1 0.0 1308 G C",
            "chr1_1366 1 0.0 1366 G T",
            "chr23_500 23 0.0 500 A G",
        ],
        &["XJEQ016 U Unknown"],
        &["9", "1", "0"],
    );
    let oc_hrs = d.join("oc_hrs");
    let or_hrs = d.join("or_hrs");
    run_mergeit_par(
        &oracle_bin(),
        &make_par(d, "p_hrs", &h1, &h2, &oc_hrs, "EIGENSTRAT", &["strandcheck: NO"]),
        d,
    );
    let st_hrs = Command::new(fast_bin())
        .args([
            "--in",
            &h1.to_string_lossy(),
            &h2.to_string_lossy(),
            "--out",
            &or_hrs.to_string_lossy(),
            "--format",
            "EIGENSTRAT",
            "--strandcheck",
            "NO",
        ])
        .output()
        .unwrap();
    assert!(st_hrs.status.success(), "{}", String::from_utf8_lossy(&st_hrs.stderr));
    assert!(String::from_utf8_lossy(&st_hrs.stdout).contains("tier1-lockstep"));
    assert_triplets_byte_equal(&oc_hrs, &or_hrs, "horse_mixed_gpos0_default_numchrom");
}

#[test]
fn phasedmode_forces_malexhet_yes_on_x_chrom() {
    let tmp = TempDir::new("phased_x_malexhet");
    let d = tmp.path();

    let snps = [
        "rs_auto 1 0.001000 1000 A G",
        "rs_x 23 0.002000 2000 C T",
    ];
    let p1 = write_ds(
        d,
        "p1",
        &snps,
        &["M1 M POP1", "F1 F POP1"],
        &["01", "11"],
    );
    let p2 = write_ds(
        d,
        "p2",
        &snps,
        &["M2 M POP2", "F2 F POP2"],
        &["10", "11"],
    );

    // 1) Parfile with phasedmode: YES and malexhet: NO keeps male X=1 (matches upstream mergeit.c)
    let out_par = d.join("out_par");
    let par_fast = make_par(
        d,
        "par_phased_no_malexhet",
        &p1,
        &p2,
        &out_par,
        "EIGENSTRAT",
        &["phasedmode: YES", "malexhet: NO", "strandcheck: NO"],
    );
    run_mergeit_par(&fast_bin(), &par_fast, d);
    let geno_par = fs::read_to_string(format!("{}.geno", out_par.display())).unwrap();
    assert_eq!(geno_par, "0110\n1111\n");

    if std::env::var_os("MERGEIT_ORACLE").is_some() {
        let out_c = d.join("out_c");
        let par_c = make_par(
            d,
            "par_oracle",
            &p1,
            &p2,
            &out_c,
            "EIGENSTRAT",
            &["phasedmode: YES", "malexhet: NO", "strandcheck: NO"],
        );
        run_mergeit_par(&oracle_bin(), &par_c, d);
        assert_triplets_byte_equal(&out_c, &out_par, "phasedmode YES + malexhet NO on X");
    }

    // 2) CLI with --phasedmode YES --malexhet NO also keeps male X=1
    let out_cli = d.join("out_cli");
    let st_cli = Command::new(fast_bin())
        .args([
            "--in",
            &p1.to_string_lossy(),
            &p2.to_string_lossy(),
            "--out",
            &out_cli.to_string_lossy(),
            "--format",
            "EIGENSTRAT",
            "--phasedmode",
            "YES",
            "--malexhet",
            "NO",
            "--strandcheck",
            "NO",
        ])
        .output()
        .unwrap();
    assert!(st_cli.status.success(), "{}", String::from_utf8_lossy(&st_cli.stderr));
    let geno_cli = fs::read_to_string(format!("{}.geno", out_cli.display())).unwrap();
    assert_eq!(geno_cli, "0110\n1111\n");

    // 3) Control: phasedmode: NO + malexhet: NO masks male X=1 to 9
    let out_ctrl = d.join("out_ctrl");
    let par_ctrl = make_par(
        d,
        "par_ctrl",
        &p1,
        &p2,
        &out_ctrl,
        "EIGENSTRAT",
        &["phasedmode: NO", "malexhet: NO", "strandcheck: NO"],
    );
    run_mergeit_par(&fast_bin(), &par_ctrl, d);
    let geno_ctrl = fs::read_to_string(format!("{}.geno", out_ctrl.display())).unwrap();
    assert_eq!(geno_ctrl, "0110\n9191\n");
}
