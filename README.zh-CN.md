# fast-mergeit

[English](README.md) | **简体中文**

> [!WARNING]
> **尚未稳定（实验阶段）。** 与 AdmixTools `mergeit` 的逐字节一致性，目前仅由 `tests/bit_exact.rs` 中的 oracle 测试验证（用 `MERGEIT_ORACLE` 指向已编译的 `mergeit`）。已知差异：`chr` 前缀在本工具中按 SNP 行单独记录，而 C 版本是全局生效。重要结果请先与上游 `mergeit` 交叉核对。

快速、零依赖、纯 Rust、**逐字节兼容**的 AdmixTools `mergeit`（v7.0.2 / `2710`）替代品，支持单次遍历 N 路（`N >= 2`）合并，也支持无需 parfile 的命令行用法。

## 特点

- **逐字节一致**：在 `EIGENSTRAT` 与 `PACKEDANCESTRYMAP` 下，`.geno`、`.snp`、`.ind` 与 AdmixTools v7.0.2 `mergeit` 输出一致，覆盖 `checkmatch` 等位基因翻转（`0 <-> 2`）、`'X'` 回填、`strandcheck`（A/T 与 C/G 丢弃及互补翻转）、`polarmode`、`phasedmode`、`malexhet`、`allowdups`、`Ignore` 个体、`numchrom` 性染色体、遗传距离推导，以及 `GENO` 头部 `hashit` / `hasharr` 校验。
- **免去重复写 parfile**：用 `--in` 直接传任意数量的数据集（前缀、`.geno`/`.snp`/`.ind` 路径，或自定义文件名的 `<geno>,<snp>,<ind>` 逗号三元组），或用 `--in-list`；同时保留 `-p <parfile>` 的完全兼容。
- **单次遍历 N 路合并**：以数据集 1 为基准（严格取交集），一次合并 2、3、4 乃至 N 个数据集，磁盘上不再产生多 GB 的中间文件。
- **两级流式引擎**：
  - **Tier 1（O(1) 内存，约 10 MB）**：所有数据集已排序且 SNP 对齐时的同步流式处理。
  - **Tier 2（紧凑扁平索引 + 单调 `.geno` 流式读取）**：处理 SNP 缺失子集与乱序，无需把完整 `.geno` 矩阵载入内存。
- **零运行时依赖**：可编译为单个静态 `x86_64-unknown-linux-musl` 二进制，在较老的 HPC 集群（如 CentOS 7 / glibc 2.17）上运行。

## 最新实测：真实 2,166 万 SNP 数据集（YuHe 集群）

测于 YuHe 集群（Slurm `cn-long`，2 CPU，`EIGENSTRAT` 输出，`--strandcheck NO`，静态 `x86_64-unknown-linux-musl` 二进制），对照原版 AdmixTools `mergeit` 5 步链式合并日志（`merge.logfile1..5`，5 个 parfile，产生 11.7 GB 纯中间文件 / 含 Test 1 产物共 17.9 GB）。`fast-mergeit` 两次实测产物经 `cmp` 对拍全部逐字节一致（`EXACT`，14.68 GB `.geno`/`.snp`/`.ind` 产物 0 字节差异）：

| 测试项 | 原版 `mergeit`（5 轮链式） | `fast-mergeit`（Job 765352，最新排序键/gpos 修复版） | `fast-mergeit`（Job 765349，`v0.1.0`） | 提速（最新版 / `v0.1.0`） | 峰值内存降低 | `cmp` 对拍 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Test 1**：4 路对齐（替代 `parfile1..3`）<br>21,656,053 SNPs × 223 例（4.85 GB `.geno`） | 2,607.3 s CPU（43.5 min）<br>23.4 GB 内存 | **65.8 s** 墙钟（59.1 s CPU）<br>**10.4 MiB**（10,628 KB） | **57.0 s** 墙钟（50.7 s CPU）<br>**10.4 MiB**（10,636 KB） | **39.6×** / **45.8×** | **~2,250×** | `EXACT` |
| **Test 2**：3 路子集，自定义 `_mod.snp` / `_pop.ind`（替代 `parfile4..5`）<br>21,655,918 SNPs × 327 例（7.10 GB `.geno`） | 4,274.7 s CPU（71.2 min）<br>23.6 GB 内存 | **100.3 s** 墙钟（89.8 s CPU）<br>**3.12 GiB**（3,267,016 KB） | **85.1 s** 墙钟（75.5 s CPU）<br>**3.12 GiB**（3,267,008 KB） | **42.6×** / **50.3×** | **~7.4×** | `EXACT` |
| **合计（5 轮合并）** | **6,882.0 s** CPU（1 h 55 m）<br>5 parfile + 11.7–17.9 GB 中间文件 | **166.1 s** 墙钟（2 m 46 s）<br>0 parfile + 0 中间文件 | **142.0 s** 墙钟（2 m 22 s）<br>0 parfile + 0 中间文件 | **41.4×** / **48.5×** | — | 14.68 GB 全 `EXACT` |

说明：

- 原版 `mergeit` 耗时为其自身输出的 CPU 秒数（`365.81 + 565.74 + 1675.75` s 与 `1963.87 + 2310.78` s，峰值内存来自 `calcmem`）；`fast-mergeit` 耗时为 `/usr/bin/time -v` 墙钟时间，提速按 `原版 CPU / fast-mergeit 墙钟` 计算。
- Job 765352（含 `isgdis` 排序键修复与 Tier 1 `gpos` 预扫描）与 Job 765349 之间的时间差异主要来自共享文件系统 I/O 波动及新增的 Tier 1 `.snp` 预扫描。
- Tier 1 内存不随 SNP 数增长（稳定约 10.4 MiB）；Tier 2 内存随 SNP 数增长（2,166 万 SNP 时约 3.12 GiB，用于索引与逐 SNP 元数据），是后续最主要的优化空间。

## 基准测试（1,227,869 SNP × 252 样本，早期 v0.1.0 测量）

在本地对比编译的上游 `AdmixTools v7.0.2 mergeit` 与静态 `fast-mergeit`（`x86_64-unknown-linux-musl`），所有配对均经 `cmp` 验证（0 字节差异）：

| 任务 | `AdmixTools mergeit` | `fast-mergeit` | 加速 | 峰值内存降低 |
| :--- | :---: | :---: | :---: | :---: |
| 2 路 `EIGENSTRAT`（Tier 1 对齐） | 26.99 s / 1.33 GB | **1.29 s / 6.6 MB** | **20.9×** | **206×** |
| 2 路 `PACKEDANCESTRYMAP`（Tier 1 对齐） | 16.44 s / 1.33 GB | **1.46 s / 6.4 MB** | **11.3×** | **214×** |
| 3 路 `EIGENSTRAT`（207+31+14，Tier 1） | 49.58 s（2 步）/ 1.33 GB | **1.80 s / 8.5 MB** | **27.5×** | **160×** |
| 2 路子集（缺 122 个 SNP，Tier 2） | 20.96 s / 1.38 GB | **4.02 s / 266 MB** | **5.2×** | **5.3×** |
| 3 路 `.snp` 乱序（2 步 vs 1 次遍历，Tier 2） | 45.51 s / 1.33 GB | **8.90 s / 272 MB** | **5.1×** | **5.0×** |

## 用法

### 1. 无 parfile 的 N 路合并（前缀或任意 `.geno`/`.snp`/`.ind` 路径）
```bash
fast-mergeit \
  --in ds1 ds2 ds3 ds4 \
  --out merged_panel \
  --format PACKEDANCESTRYMAP \
  --numchrom 30 \
  --strandcheck NO
```

### 2. 自定义 `.snp` / `.ind` 文件名（`<geno>,<snp>,<ind>` 逗号三元组）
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
三元组中的空位会自动继承第一个非空路径（例如 `Sample.geno,,Sample_pop.ind` 会把 `.snp` 补全为 `Sample.snp`）。

### 3. 数据集列表文件（`--in-list`）与 `.ind` 覆盖（`--ind1`）
```bash
fast-mergeit --in-list datasets.txt --ind1 custom_panel.ind --out merged --numchrom 30
```

### 4. 兼容 AdmixTools parfile 模式
```bash
fast-mergeit -p mergeit.par
```

## 编译（静态 Linux 二进制）

```bash
cargo build --release --target x86_64-unknown-linux-musl
```

输出：`target/x86_64-unknown-linux-musl/release/fast-mergeit`。

## 测试

```bash
MERGEIT_ORACLE=/path/to/AdmixTools/mergeit cargo test --release
```
