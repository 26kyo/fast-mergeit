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

## 最新证据：真实 2166 万 SNP 数据集（v0.1.0 + 排序键 / gpos 修复）

测于 YuHe HPC（Slurm `cn-long`，2 CPU，作业 765352，`EIGENSTRAT` 输出，`--strandcheck NO`，静态 musl 二进制）。所有输出都用 `cmp` 与此前原版 `mergeit` 链式运行产生的参考结果比对：`.geno`、`.snp`、`.ind` 全部逐字节一致（`EXACT`）。

| 任务 | 输入 SNP 数 | 输出 SNP × 样本 | 层级 | 墙钟时间 | User / Sys CPU | 峰值内存 | `.geno` 大小 | 对比参考 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 4 路对齐（替代链式 3 次 `mergeit`） | 21,656,053 ×4 | 21,656,053 × 223 | Tier 1 | **65.8 s** | 53.4 s / 5.7 s | **10.4 MB** | 4.85 GB | EXACT |
| 3 路子集，自定义 `_mod.snp` / `_pop.ind`（替代 2 次） | 21,656,042 / 21,655,918 / 21,656,053 | 21,655,918 × 327 | Tier 2 | **100.3 s** | 77.8 s / 12.0 s | **3.27 GB** | 7.10 GB | EXACT |

说明：

- Tier 1 的内存不随 SNP 数增长，稳定在约 10 MB；Tier 2 的内存随 SNP 数增长（索引加逐 SNP 元数据），是剩余优化空间最大的部分。
- 共享文件系统上重复运行的墙钟时间有波动（同一测试更早的一次为 57 s / 85 s）。
- 这两个数据集上原版 `mergeit` 的耗时与内存未在此记录；下方加速比表来自更早的 120 万 SNP 基准。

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
