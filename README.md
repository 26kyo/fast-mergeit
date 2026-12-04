# fast-mergeit

**English** | [简体中文](README.zh-CN.md)

> [!WARNING]
> **Not yet stable (实验阶段，尚未稳定).** Byte-exact parity with AdmixTools `mergeit` is only verified by the oracle tests in `tests/bit_exact.rs` (set `MERGEIT_ORACLE` to a compiled `mergeit`). Known gap: the `chr` prefix is tracked per SNP line, whereas C applies it globally. Cross-check important results against upstream `mergeit` before relying on them.

A fast, zero-dependency, pure-Rust, **byte-for-byte compatible** replacement for AdmixTools `mergeit` (v7.0.2 / `2710`) with single-pass N-way (`N >= 2`) merging and zero-parfile CLI support.

## Highlights

- **100% Bit-Accurate**: Produces byte-for-byte identical `.geno`, `.snp`, and `.ind` outputs to AdmixTools v7.0.2 `mergeit` across both `EIGENSTRAT` and `PACKEDANCESTRYMAP`, including `checkmatch` allele flipping (`0 <-> 2`), `'X'` backfill, `strandcheck` (A/T & C/G drop + complement flips), `polarmode`, `phasedmode`, `malexhet`, `allowdups`, `Ignore` individuals, `numchrom` sex chromosomes, genetic distance derivation, and `GENO` header `hashit`/`hasharr` checksums.
- **No More Repeated `parfile`s**: Pass any number of datasets directly on the command line via `--in` (prefixes, `.geno`/`.snp`/`.ind` paths with auto-stripped extensions, or comma-separated `<geno>,<snp>,<ind>` triples for custom filenames) or `--in-list`, while keeping full `-p <parfile>` drop-in compatibility.
- **Single-Pass N-Way Merge**: Merges 2, 3, 4, or N datasets in one pass anchored on dataset 1 (strict intersection), eliminating intermediate multi-GB files on disk.
- **Two-Tier Streaming Engine**:
  - **Tier 1 (O(1) RAM, < 10 MB)**: Lockstep streaming when all N datasets are sorted and SNP-aligned.
  - **Tier 2 (Compact Flat-Arena Index + Monotonic `.geno` Streaming)**: Handles arbitrary missing-SNP subsets and scrambled orders without loading full `.geno` matrices into RAM.
- **Zero Runtime Dependencies**: Compiles as a single static `x86_64-unknown-linux-musl` binary runnable on older HPC clusters (e.g., CentOS 7 / glibc 2.17).

## Latest evidence: real 21.66 M-SNP datasets (YuHe HPC)

Measured on the YuHe HPC (Slurm `cn-long`, 2 CPUs, `EIGENSTRAT` output, `--strandcheck NO`, static `x86_64-unknown-linux-musl` binary) against the original 5-step chained AdmixTools `mergeit` logs (`merge.logfile1..5`, 5 parfiles, 11.7 GB pure intermediate files / 17.9 GB total intermediate outputs). Both `fast-mergeit` runs produced `cmp`-verified byte-identical (`EXACT`, 0 bytes difference across 14.68 GB of `.geno`/`.snp`/`.ind` outputs) results:

| Workload | `AdmixTools mergeit` (5 steps) | `fast-mergeit` (Job 765352, latest `v0.1.0` + sort-key/gpos fix) | `fast-mergeit` (Job 765349, `v0.1.0`) | Speedup (latest / `v0.1.0`) | Peak RAM reduction | `cmp` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Test 1**: 4-way aligned (replaces `parfile1..3`)<br>21,656,053 SNPs × 223 samples (4.85 GB `.geno`) | 2,607.3 s CPU (43.5 min)<br>23.4 GB RAM | **65.8 s** wall (59.1 s CPU)<br>**10.4 MiB** (10,628 KB) | **57.0 s** wall (50.7 s CPU)<br>**10.4 MiB** (10,636 KB) | **39.6×** / **45.8×** | **~2,250×** | `EXACT` |
| **Test 2**: 3-way subset, custom `_mod.snp` / `_pop.ind` (replaces `parfile4..5`)<br>21,655,918 SNPs × 327 samples (7.10 GB `.geno`) | 4,274.7 s CPU (71.2 min)<br>23.6 GB RAM | **100.3 s** wall (89.8 s CPU)<br>**3.12 GiB** (3,267,016 KB) | **85.1 s** wall (75.5 s CPU)<br>**3.12 GiB** (3,267,008 KB) | **42.6×** / **50.3×** | **~7.4×** | `EXACT` |
| **Total (5 merges combined)** | **6,882.0 s** CPU (1 h 55 m)<br>5 parfiles + 11.7–17.9 GB intermediates | **166.1 s** wall (2 m 46 s)<br>0 parfiles + 0 intermediates | **142.0 s** wall (2 m 22 s)<br>0 parfiles + 0 intermediates | **41.4×** / **48.5×** | — | 14.68 GB `EXACT` |

Notes:

- Original `mergeit` timings are CPU seconds reported by `mergeit` (`365.81 + 565.74 + 1675.75` s and `1963.87 + 2310.78` s; peak memory from `calcmem`). `fast-mergeit` timings are `/usr/bin/time -v` wall clock (with user+sys CPU and max RSS in parentheses); speedup is `mergeit CPU / fast-mergeit wall`.
- Job 765352 (latest build with the `isgdis` sort-key fix and Tier 1 `gpos` prescan) vs Job 765349 reflects shared-filesystem I/O variance plus the extra Tier 1 `.snp` prescan.
- Tier 1 memory stays ~10.4 MiB regardless of SNP count; Tier 2 memory scales with SNP count (3.12 GiB at 21.66 M SNPs for index + per-SNP metadata), which remains the main optimisation target.

## Benchmark (1,227,869 SNPs × 252 Samples, earlier v0.1.0 measurement)

Measured locally comparing compiled upstream `AdmixTools v7.0.2 mergeit` vs static `fast-mergeit` (`x86_64-unknown-linux-musl`). All pairs verified with `cmp` (0 bytes difference):

| Workload | `AdmixTools mergeit` | `fast-mergeit` | Speedup | Peak RAM Reduction |
| :--- | :---: | :---: | :---: | :---: |
| 2-way `EIGENSTRAT` (Tier 1 aligned) | 26.99 s / 1.33 GB | **1.29 s / 6.6 MB** | **20.9×** | **206×** |
| 2-way `PACKEDANCESTRYMAP` (Tier 1 aligned) | 16.44 s / 1.33 GB | **1.46 s / 6.4 MB** | **11.3×** | **214×** |
| 3-way `EIGENSTRAT` (207+31+14, Tier 1) | 49.58 s (2 steps) / 1.33 GB | **1.80 s / 8.5 MB** | **27.5×** | **160×** |
| 2-way subset (122 missing SNPs, Tier 2) | 20.96 s / 1.38 GB | **4.02 s / 266 MB** | **5.2×** | **5.3×** |
| 3-way unsorted `.snp` (2 steps vs 1 pass, Tier 2) | 45.51 s / 1.33 GB | **8.90 s / 272 MB** | **5.1×** | **5.0×** |

## Usage

### 1. Zero-parfile N-way merge (prefix or any `.geno`/`.snp`/`.ind` path)
```bash
fast-mergeit \
  --in ds1 ds2 ds3 ds4 \
  --out merged_panel \
  --format PACKEDANCESTRYMAP \
  --numchrom 30 \
  --strandcheck NO
```

### 2. Custom `.snp` / `.ind` filenames via comma-triple `<geno>,<snp>,<ind>`
```bash
fast-mergeit \
  --in \
    GP95.geno,GP95_mod.snp,GP95.ind \
    GP99.geno,GP99_mod.snp,GP99.ind \
    Panel.geno,Panel_mod.snp,Panel_pop.ind \
  --out merged_all \
  --format EIGENSTRAT \
  --strandcheck NO
```
Blank slots in a comma-triple automatically inherit from the first non-empty path (e.g., `Sample.geno,,Sample_pop.ind` expands `.snp` to `Sample.snp`).

### 3. Dataset list file (`--in-list`) & `.ind` override (`--ind1`)
```bash
fast-mergeit --in-list datasets.txt --ind1 custom_panel.ind --out merged --numchrom 30
```

### 4. Drop-in AdmixTools `parfile` mode
```bash
fast-mergeit -p mergeit.par
```

## Build (Static Linux Binary)

```bash
cargo build --release --target x86_64-unknown-linux-musl
```

Binary output: `target/x86_64-unknown-linux-musl/release/fast-mergeit`.
