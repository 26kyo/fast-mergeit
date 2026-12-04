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
        assert_eq!(
            ba, bb,
            "byte mismatch on .{ext} for {label} ({} vs {})",
            pa.display(),
            pb.display()
        );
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
    // Custom _mod.snp and _pop.ind names for ds2 (like liuxm's parfiles!)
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
