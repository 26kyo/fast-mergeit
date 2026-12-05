# fast-mergeit

**English** | [简体中文](README.zh-CN.md)

> [!WARNING]
> **Beta (`v0.1.1-beta`)**: Byte-exact parity with AdmixTools v7.0.2 `mergeit` is verified across 4 real empirical datasets (20.9 GB of `.geno`/`.snp`/`.ind` outputs) and 9 C-oracle stress suites (`tests/bit_exact.rs`, via `MERGEIT_ORACLE`). **Known boundaries**: (1) the `chr` prefix is tracked per SNP line in `fast-mergeit`, whereas C applies `chrmode` globally once seen in any input line; (2) parfile `DIR:` macro substitutions (as well as `instem1:`/`instem2:`/`outstem:`) are not expanded—use explicit paths (or `prefix1:`/`prefix2:`/`outprefix:`). Please cross-check critical production runs against upstream `mergeit`.

A fast, zero-dependency, pure-Rust, **byte-for-byte compatible** replacement for AdmixTools `mergeit` (v7.0.2 / `2710`) with single-pass N-way (`N >= 2`) merging and zero-parfile CLI support.

## Highlights

- **100% Bit-Accurate**: Produces byte-for-byte identical `.geno`, `.snp`, and `.ind` outputs to AdmixTools v7.0.2 `mergeit` across both `EIGENSTRAT` and `PACKEDANCESTRYMAP`, including `checkmatch` allele flipping (`0 <-> 2`), `'X'` backfill, `strandcheck` (A/T & C/G drop + complement flips), `polarmode`, `phasedmode`, `malexhet`, `allowdups`, `Ignore` individuals, `numchrom` sex chromosomes, genetic distance derivation, and `GENO` header `hashit`/`hasharr` checksums.
- **No More Repeated `parfile`s**: Pass any number of datasets directly on the command line via `--in` (prefixes, `.geno`/`.snp`/`.ind` paths with auto-stripped extensions, or comma-separated `<geno>,<snp>,<ind>` triples for custom filenames) or `--in-list`, while keeping full `-p <parfile>` drop-in compatibility.
- **Single-Pass N-Way Merge**: Merges 2, 3, 4, or N datasets in one pass anchored on dataset 1 (strict intersection), eliminating intermediate multi-GB files on disk.
- **Two-Tier Streaming Engine**:
  - **Tier 1 (O(1) RAM, ~50–80 MiB with 8 MiB I/O buffers)**: Lockstep streaming when all N datasets are sorted and SNP-aligned (zero-overhead row-0 alignment gate + buffer-peek `gpos` check).
  - **Tier 2 (Compact `u32` Arena + Tag-Filtered Index + Sequential Cursor)**: Handles arbitrary missing-SNP subsets and scrambled orders without loading full `.geno` matrices into RAM (peaks under ~1.7 GiB even at 21.66M SNPs).
- **Zero Runtime Dependencies**: Compiles as a single `static-pie` `x86_64-unknown-linux-musl` ELF binary (no glibc or shared library dependencies; runs on CentOS 6 / 7 / 8+, Rocky/AlmaLinux, RHEL, Ubuntu, Debian, Alpine on `x86_64`, verified on CentOS 7 / glibc 2.17 HPC nodes).

## Latest evidence: 4 real species (20.9 GB verified, Linux HPC)

Measured on a Linux HPC cluster (Slurm, 2 CPUs, `EIGENSTRAT` output, `--strandcheck NO`, static `x86_64-unknown-linux-musl` binary) against upstream AdmixTools v7.0.2 `mergeit` across 4 empirical datasets (donkey, horse, chicken, cattle). All 5 `.geno` (~18 GB) and `.snp` (~3.3 GB) outputs passed `cmp` with **0 bytes difference (`EXACT`)**:

| Workload (SNPs × samples / output size) | `AdmixTools mergeit` | `fast-mergeit` (latest) | Wall speedup | CPU speedup | Peak RAM reduction | `cmp` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Donkey** `1,227,869 × 252` (`392 MB`) | 87.8 s wall (87.3 s CPU) / 1.40 GB | **2.25 s** (1.52 s CPU) / **48.2 MiB** | **39.1×** | **57.4×** | **28×** | `EXACT` |
| **Horse** `3,021,627 × 459` (`1.58 GB`) | 387.2 s wall (386.1 s CPU) / 3.73 GB | **7.66 s** (5.32 s CPU) / **48.4 MiB** | **50.5×** | **72.6×** | **75×** | `.geno`/`.snp` `EXACT`* |
| **Chicken** `4,539,099 × 868` (`4.23 GB`) | 1,073.0 s wall (1,072.2 s CPU) / 6.79 GB | **14.57 s** (9.09 s CPU) / **48.5 MiB** | **73.6×** | **118.0×** | **137×** | `EXACT` |
| **Cattle 4-way aligned** `21,656,053 × 223` (`6.22 GB`) | 2,607.3 s CPU (3 steps) / 23.39 GB | **54.11 s** (47.66 s CPU) / **80.4 MiB** | — | **54.7×** | **291×** | `EXACT` |
| **Cattle 3-way subset** `21,655,918 × 327` (`8.47 GB`) | 4,274.7 s CPU (2 steps) / 23.58 GB | **49.01 s** (38.64 s CPU) / **1.61 GiB** | — | **110.6×** | **14×** | `EXACT` |
| **Total** | **1,548.0 s wall (3 runs) / 8,427.6 s CPU (5 runs)** + 17.9 GB intermediates | **24.48 s wall (3 runs) / 127.6 s wall & 102.23 s CPU (5 runs)** + 0 intermediates | **63.2×** | **82.4×** | — | 20.9 GB verified |

\*On the Horse dataset, `.geno` and `.snp` are byte-identical (`EXACT`); the reference `.ind` had 5 population labels manually edited 4 minutes after the original `mergeit` run completed. The two 21.66 M-SNP cattle baselines are CPU seconds from `mergeit` logs (donkey/horse/chicken baselines are `/usr/bin/time -v` wall and CPU seconds); therefore, `Total` Wall speedup (**63.2×**, `1,548.0 s / 24.48 s`) compares only the 3 workloads with wall timings on both sides, while `Total` CPU speedup (**82.4×**, `8,427.6 s / 102.23 s`) covers all 5 workloads. On the chicken workload, `fast-mergeit` is I/O-bound (62% CPU, ~290 MB/s write throughput).

## Benchmark (1,227,869 SNPs × 252 Samples, earlier v0.1.0 measurement)

Measured locally comparing compiled upstream `AdmixTools v7.0.2 mergeit` vs static `fast-mergeit` (`x86_64-unknown-linux-musl`). All pairs verified with `cmp` (0 bytes difference):

| Workload | `AdmixTools mergeit` | `fast-mergeit` | Speedup | Peak RAM Reduction |
| :--- | :---: | :---: | :---: | :---: |
| 2-way `EIGENSTRAT` (Tier 1 aligned) | 26.99 s / 1.33 GB | **1.29 s / 6.6 MB** | **20.9×** | **206×** |
| 2-way `PACKEDANCESTRYMAP` (Tier 1 aligned) | 16.44 s / 1.33 GB | **1.46 s / 6.4 MB** | **11.3×** | **214×** |
| 3-way `EIGENSTRAT` (252 samples, Tier 1) | 49.58 s (2 steps) / 1.33 GB | **1.80 s / 8.5 MB** | **27.5×** | **160×** |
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

## Install / Download Pre-built Binary

Download the standalone static `x86_64` Linux binary (~613 KB, `static-pie` with zero glibc/shared-library dependencies; compatible with **CentOS 6 / 7 / 8+**, Rocky/AlmaLinux, RHEL 6+, Ubuntu, Debian, and Alpine on `x86_64`) directly from [GitHub Releases (`v0.1.1-beta`)](https://github.com/26kyo/fast-mergeit/releases/tag/v0.1.1-beta):

```bash
curl -L -o fast-mergeit https://github.com/26kyo/fast-mergeit/releases/download/v0.1.1-beta/fast-mergeit-x86_64-unknown-linux-musl
chmod +x fast-mergeit
```

## Build from Source (Static Linux Binary)

```bash
cargo build --release --target x86_64-unknown-linux-musl
```

Binary output: `target/x86_64-unknown-linux-musl/release/fast-mergeit`.

## License

Licensed under the [MIT License](LICENSE).
