# fast-mergeit

[English](README.md) | **简体中文**

> [!WARNING]
> **Beta 阶段（`v0.1.1-beta`）**：已通过 4 物种真实数据集（共 20.9 GB `.geno`/`.snp`/`.ind` 产物）及 9 组 C-oracle 压力测试（`tests/bit_exact.rs`，需设置 `MERGEIT_ORACLE`）验证与 AdmixTools v7.0.2 `mergeit` 逐字节一致。**已知边界**：（1）`chr` 前缀在本工具中按 SNP 行单独记录，而原版 C 实现一旦任意输入行出现 `chr` 会全局生效；（2）`parfile` 不展开 `DIR:` 宏路径替换（亦不支持 `instem1:`/`instem2:`/`outstem:`），请改用显式路径（或 `prefix1:`/`prefix2:`/`outprefix:`）。关键分析建议仍与上游 `mergeit` 交叉核对。

快速、零依赖、纯 Rust、**逐字节兼容**的 AdmixTools `mergeit`（v7.0.2 / `2710`）替代品，支持单次遍历 N 路（`N >= 2`）合并，也支持无需 parfile 的命令行用法。

## 特点

- **逐字节一致**：在 `EIGENSTRAT` 与 `PACKEDANCESTRYMAP` 下，`.geno`、`.snp`、`.ind` 与 AdmixTools v7.0.2 `mergeit` 输出一致，覆盖 `checkmatch` 等位基因翻转（`0 <-> 2`）、`'X'` 回填、`strandcheck`（A/T 与 C/G 丢弃及互补翻转）、`polarmode`、`phasedmode`、`malexhet`、`allowdups`、`Ignore` 个体、`numchrom` 性染色体、遗传距离推导，以及 `GENO` 头部 `hashit` / `hasharr` 校验。
- **免去重复写 parfile**：用 `--in` 直接传任意数量的数据集（前缀、`.geno`/`.snp`/`.ind` 路径，或自定义文件名的 `<geno>,<snp>,<ind>` 逗号三元组），或用 `--in-list`；同时保留 `-p <parfile>` 的完全兼容。
- **单次遍历 N 路合并**：以数据集 1 为基准（严格取交集），一次合并 2、3、4 乃至 N 个数据集，磁盘上不再产生多 GB 的中间文件。
- **两级流式引擎**：
  - **Tier 1（O(1) 内存，配 8 MiB I/O 缓冲约 50–80 MiB）**：所有数据集已排序且 SNP 对齐时的同步流式处理（零开销首行门禁 + 内存缓冲窥探 `gpos`）。
  - **Tier 2（紧凑 `u32` 内存池 + Tag 过滤哈希 + 顺序游标前瞻）**：处理 SNP 缺失子集与乱序，无需把完整 `.geno` 矩阵载入内存（2,166 万 SNP 下峰值约 1.61 GiB）。
- **零运行时依赖**：可编译为单个 `static-pie` `x86_64-unknown-linux-musl` ELF 二进制（不依赖系统 glibc 或任何动态库，可在 `x86_64` 架构的 **CentOS 6 / 7 / 8+**、Rocky/AlmaLinux、RHEL、Ubuntu、Debian、Alpine 等任意 Linux 发行版直接运行，已在 CentOS 7 / glibc 2.17 老集群实测通过）。

## 最新实测：4 物种真实数据集（20.9 GB 全量对拍，Linux HPC 集群）

测于 Linux HPC 集群（Slurm，2 CPU，`EIGENSTRAT` 输出，`--strandcheck NO`，静态 `x86_64-unknown-linux-musl` 二进制），对照原版 AdmixTools v7.0.2 `mergeit` 在驴、马、鸡、牛（4 组真实项目数据）上的跑测记录。全部 5 组 `.geno`（~18 GB）与 `.snp`（~3.3 GB）产物经 `cmp` 验证 **0 字节差异（`EXACT`）**：

| 测试项（SNP × 样本 / 产物大小） | 原版 `mergeit`（C `-O2`） | `fast-mergeit`（最新版） | 墙钟提速 | 纯 CPU 提速 | 峰值内存降低 | `cmp` 对拍 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **驴** `1,227,869 × 252`（`392 MB`） | 87.8 s 墙钟（87.3 s CPU）/ 1.40 GB | **2.25 s**（1.52 s CPU）/ **48.2 MiB** | **39.1×** | **57.4×** | **28×** | `EXACT` |
| **马** `3,021,627 × 459`（`1.58 GB`） | 387.2 s 墙钟（386.1 s CPU）/ 3.73 GB | **7.66 s**（5.32 s CPU）/ **48.4 MiB** | **50.5×** | **72.6×** | **75×** | `.geno`/`.snp` `EXACT`* |
| **鸡** `4,539,099 × 868`（`4.23 GB`） | 1,073.0 s 墙钟（1,072.2 s CPU）/ 6.79 GB | **14.57 s**（9.09 s CPU）/ **48.5 MiB** | **73.6×** | **118.0×** | **137×** | `EXACT` |
| **牛 4 路对齐** `21,656,053 × 223`（`6.22 GB`） | 2,607.3 s CPU（3 步）/ 23.39 GB | **54.11 s**（47.66 s CPU）/ **80.4 MiB** | — | **54.7×** | **291×** | `EXACT` |
| **牛 3 路子集** `21,655,918 × 327`（`8.47 GB`） | 4,274.7 s CPU（2 步）/ 23.58 GB | **49.01 s**（38.64 s CPU）/ **1.61 GiB** | — | **110.6×** | **14×** | `EXACT` |
| **合计** | **1,548.0 s 墙钟（3 项）/ 8,427.6 s CPU（5 项）** + 17.9 GB 中间文件 | **24.48 s 墙钟（3 项）/ 127.6 s 墙钟、102.23 s CPU（5 项）** + 0 中间文件 | **63.2×** | **82.4×** | — | 20.9 GB 已校验 |

\*马数据集的 `.geno` 与 `.snp` 完全逐字节一致（`EXACT`）；参考 `.ind` 在原版 `mergeit` 运行结束 4 分钟后被手工修改过 5 个样本的群体名。两项 2,166 万 SNP 牛基线为原版自报 CPU 秒数，驴/马/鸡基线为 `/usr/bin/time -v` 墙钟与 CPU 秒数；因此合计墙钟提速（**63.2×**，`1,548.0 s / 24.48 s`）仅统计双方均有墙钟实测的前 3 项，合计纯 CPU 提速（**82.4×**，`8,427.6 s / 102.23 s`）涵盖全部 5 项。鸡数据运行期间 CPU 占用 62%，主要受限于共享存储 ~290 MB/s 写入带宽。

## 基准测试（1,227,869 SNP × 252 样本，早期 v0.1.0 测量）

在本地对比编译的上游 `AdmixTools v7.0.2 mergeit` 与静态 `fast-mergeit`（`x86_64-unknown-linux-musl`），所有配对均经 `cmp` 验证（0 字节差异）：

| 任务 | `AdmixTools mergeit` | `fast-mergeit` | 加速 | 峰值内存降低 |
| :--- | :---: | :---: | :---: | :---: |
| 2 路 `EIGENSTRAT`（Tier 1 对齐） | 26.99 s / 1.33 GB | **1.29 s / 6.6 MB** | **20.9×** | **206×** |
| 2 路 `PACKEDANCESTRYMAP`（Tier 1 对齐） | 16.44 s / 1.33 GB | **1.46 s / 6.4 MB** | **11.3×** | **214×** |
| 3 路 `EIGENSTRAT`（252 样本，Tier 1） | 49.58 s（2 步）/ 1.33 GB | **1.80 s / 8.5 MB** | **27.5×** | **160×** |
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

## 直接下载静态二进制包（免编译）

可直接在 [GitHub Releases (`v0.1.1-beta`)](https://github.com/26kyo/fast-mergeit/releases/tag/v0.1.1-beta) 下载 ~613 KB 静态 `x86_64` Linux 二进制包（`static-pie` 链接，**不依赖系统 glibc 版本**，开箱兼容 **CentOS 6 / 7 / 8+**、Rocky/AlmaLinux、RHEL 6+、Ubuntu、Debian、Alpine 等 `x86_64` 平台）：

```bash
curl -L -o fast-mergeit https://github.com/26kyo/fast-mergeit/releases/download/v0.1.1-beta/fast-mergeit-x86_64-unknown-linux-musl
chmod +x fast-mergeit
```

## 从源码编译（静态 Linux 二进制）

```bash
cargo build --release --target x86_64-unknown-linux-musl
```

输出：`target/x86_64-unknown-linux-musl/release/fast-mergeit`。

## 测试

```bash
MERGEIT_ORACLE=/path/to/AdmixTools/mergeit cargo test --release
```

## 开源协议

基于 [MIT License](LICENSE) 开源。
