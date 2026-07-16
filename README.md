# cfDNA Features

面向 **35 bp 单端（single-end, SE）NIPT/cfDNA BAM** 的 Python 特征计算包，
提供可导入的 Python 接口和批量 motif 命令。

当前计算：

- 5′ 4-mer end-motif count、frequency 和 motif diversity score（MDS）
- 转录起始位点（TSS）周围的 read coverage profile
- TSS 中心区覆盖和中心/背景覆盖比

仓库只负责特征计算和结果汇总，不包含样本清单生成、FASTQ 比对、数据下载或下游建模。

> 双端 BAM 也会被逐 read 读取，但本包不会配对或重建 fragment。因此双端结果仍是
> read-level 统计，不能解释为 fragment-level motif 或 fragment coverage。

## 快速开始

准备两列、制表符分隔的 `samples.tsv`：

```text
sample	bam
sample01	/data/nipt/sample01.sorted.bam
sample02	/data/nipt/sample02.sorted.bam
```

安装并运行：

```bash
git clone https://github.com/yf8578/cfdna-motif-tss-pipeline.git
cd cfdna-motif-tss-pipeline
python -m pip install -e .

python extract_motif_batch.py \
  -i samples.tsv \
  -r /reference/Homo_sapiens_assembly38.fasta \
  -o motif_results \
  --k 4 \
  --min-mapq 20 \
  --max-nm 2 \
  --workers 4 \
  --skip-existing
```

> **重要：参数由使用者负责选择。** 程序不会根据 BAM 自动推断最合适的 k、MAPQ、NM、
> duplicate 或染色体策略。命令中未提供的参数会直接使用下文 `AnalysisConfig` 的默认值，
> 不会弹出询问，也不会自动调参。默认值是针对 35 bp 单端 NIPT 数据的起始建议，不是所有
> BAM 的通用最优值。正式队列运行前应由使用者确认参数，并保证所有比较样本完全一致。

最常用的队列结果是：

```text
motif_results/motif.4mer.frequency_matrix.tsv
motif_results/motif.4mer.count_matrix.tsv
motif_results/motif.4mer.batch_summary.tsv
```

## 数据范围与算法语义

- 输入是已经比对的 BAM，不是 FASTQ。
- motif 使用 read 在参考基因组上的 **5′ 端**。正链从 `reference_start` 向后取 k 个碱基；
  负链从 `reference_end` 向前取 k 个碱基并取反向互补。
- 默认计算 4-mer，因此每个样本固定得到 256 个 motif 特征。
- TSS coverage 使用单端 read 的实际 aligned blocks，不推断、延伸或重建片段长度。
- secondary、supplementary、低质量和不满足 NM 阈值的 reads 默认不参与特征计算。
- paired-end BAM 不会报错，但 read1/read2 会作为独立 read 处理，不能解释成 fragment-level 结果。

## 仓库结构

```text
cfdna_features/
  analysis.py          高层 analyze_sample() 接口和 AnalysisConfig
  motif.py             5′ motif、过滤统计、FASTA/BAM 一致性检查
  tss.py               单端 read-span TSS coverage
extract_motif_batch.py 两列 TSV 批处理、并行、断点续跑和矩阵汇总
tests/                 toy BAM/FASTA 集成测试
.github/workflows/     Python 3.10/3.12 CI
AGENTS.md              AI agent 的项目约束和修改检查清单
```

## 安装

```bash
python -m pip install -e .
```

默认只依赖 `pysam`。如需使用 `pyfastx` 加速 FASTA 随机访问：

```bash
python -m pip install -e '.[fast-fasta]'
```

要求 Python 3.10 或更高版本。批量 motif 不要求 BAM 索引，但 TSS coverage 要求存在
`pysam` 可发现的 BAM 索引，通常为相邻的 `.bai` 或 `.csi`。使用 `pysam` FASTA backend
时需要对应 `.fai`；使用 `pyfastx` 时会创建或读取 `.fxi`。无论使用哪种 backend，FASTA
都必须与 BAM 使用同一参考版本和染色体长度。

## 最小用法

```python
from cfdna_features import analyze_sample

features = analyze_sample(
    "sample.bam",
    "reference.fa",
)

print(features.motifs.total)
print(features.motifs.frequencies)
print(features.motifs.frequencies_by_motif)
print(features.motifs.mds)
```

同时计算 TSS 特征：

```python
from cfdna_features import analyze_sample

features = analyze_sample(
    "sample.bam",
    "reference.fa",
    tss_bed="tss.bed",
)

print(features.tss.coverage)
print(features.tss.gene_mid_coverage)
print(features.tss.mid_to_background_ratio)
```

函数返回内存对象，不会自动创建输出目录或 manifest。调用者可直接转成 pandas、写入数据库，
或在 notebook 中继续分析。

## 批量 BAM 脚本

`extract_motif_batch.py` 接受一个两列 TSV：第一列为样本名，第二列为 BAM 路径。
可以带表头，也可以不带表头。

```text
sample	bam
sample01	/path/to/sample01.bam
sample02	/path/to/sample02.bam
```

输入规则：

- 必须使用真正的 tab 分隔，不是连续空格。
- 样本名必须唯一；大小写或 Unicode 归一化后冲突的名称也会被拒绝。
- 样本名不能包含 `/` 或 `\`。
- BAM 可以是绝对路径；相对路径以 `samples.tsv` 所在目录为基准。
- 路径中可以包含空格，不需要在 TSV 字段内额外添加引号。

如果 BAM 路径是相对路径，则相对于输入 TSV 所在目录解析。所有样本的结果统一写入
`-o` 指定的目录：

```bash
python extract_motif_batch.py \
  -i samples.tsv \
  -r /path/to/reference.fa \
  -o motif_results
```

安装本包后也可以使用等价命令：

```bash
cfdna-motif-batch -i samples.tsv -r /path/to/reference.fa -o motif_results
```

每个样本生成：

- `<sample>.motif.4mer.tsv`：256 个 motif 的 count 和 frequency
- `<sample>.motif.4mer.summary.tsv`：输入指纹、参数、过滤原因、有效 read 数和 MDS

每批任务还会生成：

- `motif.4mer.frequency_matrix.tsv`：样本 × 256 motif frequency 矩阵
- `motif.4mer.count_matrix.tsv`：样本 × 256 motif count 矩阵
- `motif.4mer.batch_summary.tsv`：成功、跳过和失败状态，过滤统计及错误原因

### 输出实例

单样本 motif 文件：

```text
motif	count	frequency
AAAA	1250	0.0125
AAAT	740	0.0074
...
```

以上以及下方矩阵中的数字均为虚构格式示例，不代表真实样本结果。

单样本 summary 为两列 `metric/value`，记录以下信息：

```text
metric	value
sample	sample01
software_version	0.2.0
bam	/data/nipt/sample01.sorted.bam
reference_fasta	/reference/Homo_sapiens_assembly38.fasta
k	4
min_mapq	20
max_nm	2
valid_motif_reads	100000
mds	0.9500
filtered_low_mapq	20000
...
```

frequency matrix 可直接用于 pandas 或 R：

```text
sample	AAAA	AAAT	...	CCCC
sample01	0.0125	0.0074	...	0.0091
sample02	0.0119	0.0078	...	0.0088
```

batch summary 每个输入样本一行，`status` 可能为：

- `succeeded`：本次成功计算。
- `skipped`：`--skip-existing` 验证旧结果完整且输入、参数一致。
- `failed`：该样本失败；详细原因位于 `error` 列，脚本继续处理其他样本。

### read 过滤统计

过滤原因互斥；每条 read 只计入第一个不合格原因。理论上：

```text
total_reads_seen = valid_motif_reads + 所有 filtered_* 计数之和
```

| summary 字段 | 含义 |
|---|---|
| `filtered_unmapped` | 未比对 read |
| `filtered_secondary` | secondary alignment |
| `filtered_supplementary` | supplementary alignment |
| `filtered_duplicate` | duplicate 标记 read，除非使用 `--keep-duplicates` |
| `filtered_low_mapq` | MAPQ 小于 `min_mapq` |
| `filtered_noncanonical_contig` | alt/random 等非标准染色体 |
| `filtered_missing_nm` | 启用 NM 过滤但 read 缺少 `NM` tag |
| `filtered_high_nm` | `NM` 大于 `max_nm` |
| `filtered_invalid_coordinates` | 无法确定参考坐标 |
| `filtered_reference_boundary` | 5′ 端不足 k 个参考碱基 |
| `filtered_ambiguous_motif` | motif 含有 N 或其他非 ATCG 字符 |

脚本在参数未显式设置时使用下文列出的默认值。使用者可按数据和分析方案覆盖，例如：

```bash
# 提高比对质量阈值
python extract_motif_batch.py -i samples.tsv -r reference.fa -o results --min-mapq 30

# BAM 没有 NM tag 时关闭 NM 过滤
python extract_motif_batch.py -i samples.tsv -r reference.fa -o results --max-nm none
```

样本较多时，可以按照 BAM 并行：

```bash
python extract_motif_batch.py \
  -i samples.tsv -r reference.fa -o results \
  --workers 4
```

建议从 `2–4` 个 worker 开始。机械硬盘、NAS 或共享文件系统不宜设置过高。

安全断点续跑：

```bash
python extract_motif_batch.py \
  -i samples.tsv -r reference.fa -o results \
  --workers 4 --skip-existing
```

只有以下信息全部一致且 motif 文件结构完整时才会跳过：软件版本、BAM/FASTA 路径、
文件大小和纳秒修改时间、k、MAPQ、NM、duplicate、染色体范围和使用者请求的 FASTA
backend 设置。任一项变化都会重新计算。若设置为 `auto`，summary 会记录上次实际使用的
backend，但断点续跑比较的是请求值 `auto`，不会因为当前环境改用另一个可用 backend 而
单独强制重算。

单个 BAM 失败不会阻止其他样本运行；只要存在失败样本，脚本最终退出码为 `1`，
失败样本不会保留容易误用的旧结果。

同一时间只允许一个批任务写入同一个 `-o` 目录。不同参数的并行任务应使用不同输出目录。

## 默认参数与使用者责任

默认值集中在 `AnalysisConfig`，针对 35 bp 单端 NIPT 数据。**参数应由使用者根据数据、
实验设计和分析方案自行设置；如果未在命令行或 Python 代码中显式设置，程序就使用下面
这些默认值。**“默认值”只表示程序的缺省行为，不表示它们是任意数据集的最优参数。

```python
from cfdna_features import AnalysisConfig, analyze_sample

config = AnalysisConfig(
    k=4,
    min_mapq=20,
    max_nm=2,
    keep_duplicates=False,
    canonical_only=True,
    ignore_truncation=False,
    reference_backend="auto",
    tss_window=1000,
    tss_mid_start=-250,
    tss_mid_end=250,
)

features = analyze_sample(
    "sample.bam",
    "reference.fa",
    tss_bed="tss.bed",
    config=config,
)
```

| 参数 | 默认值 | 默认设置说明 |
|---|---:|---|
| `k` | `4` | 主流 cfDNA end-motif 定义，共 256 个特征 |
| `min_mapq` | `20` | 35 bp 单端 read 的工程折中；强调特异性时可改为 `30` |
| `max_nm` | `2` | 35 bp read 最多允许 2 个 mismatch/indel |
| `keep_duplicates` | `False` | PCR duplicate 不重复贡献 motif 或 coverage |
| `canonical_only` | `True` | 默认排除 alt/random contig，兼容 `chr1` 与 `1` 命名 |
| `ignore_truncation` | `False` | 默认拒绝可能不完整的 BAM |
| `tss_window` | `1000` | TSS 上下游各 1 kb |
| TSS center | `-250..+250` | 中心区 coverage，其余窗口作为背景 |

`k=4` 和 TSS ±1 kb 有常见方法学依据；MAPQ/NM 没有跨研究统一标准，当前值是工程默认值。
正式队列应通过 read 保留率、技术重复一致性、批次效应和 motif 稳定性进行验证。

### 使用者运行前必须确认

1. read 是否为约 35 bp 的单端 NIPT/cfDNA 数据。
2. BAM 是否包含 `NM` tag；没有时必须设置 `--max-nm none`。
3. duplicate 是否已在上游去除，以及是否需要使用 `--keep-duplicates`。
4. 是否只分析标准染色体；需要 alt/random contig 时使用 `--all-contigs`。
5. BAM 和 FASTA 是否来自完全一致的参考版本。
6. case/control、训练/验证和不同批次是否使用完全相同的参数。

下面两条命令等价。第一条省略参数并使用默认值：

```bash
python extract_motif_batch.py \
  -i samples.tsv -r reference.fa -o results
```

第二条把关键默认值明确写出，更适合正式分析记录：

```bash
python extract_motif_batch.py \
  -i samples.tsv -r reference.fa -o results \
  --k 4 \
  --min-mapq 20 \
  --max-nm 2 \
  --reference-backend auto
```

两条命令默认都会删除 duplicate，并只保留标准染色体。只有显式添加
`--keep-duplicates` 或 `--all-contigs` 才会改变这两个行为。

注意：

- 默认 `max_nm=2` 要求 BAM 包含 `NM` tag；没有该 tag 时设置 `max_nm=None`
- read 长度明显长于 35 bp 时，应重新评估 `max_nm`
- 所有 case/control 必须使用相同参考基因组、TSS BED、配置和软件版本
- TSS coverage 要求 BAM 已建立索引
- 超低深度 NIPT 的单基因 TSS coverage 可能很稀疏，聚合 profile 通常更稳健
- 跨批次 TSS 分析还应单独评估和校正 GC bias

## 运行实例

### 单个样本或小批次

```bash
python extract_motif_batch.py \
  -i samples.tsv \
  -r /reference/Homo_sapiens_assembly38.fasta \
  -o results \
  --reference-backend pysam \
  --k 4 \
  --min-mapq 20 \
  --max-nm 2 \
  --workers 1
```

### 8 CPU / 32 GB 服务器

如果 BAM 和 FASTA 位于本地 SSD/NVMe，建议从 6 个 worker 开始：

```bash
/usr/bin/time -p python extract_motif_batch.py \
  -i samples.tsv \
  -r /reference/Homo_sapiens_assembly38.fasta \
  -o results \
  --reference-backend pysam \
  --k 4 \
  --min-mapq 20 \
  --max-nm 2 \
  --workers 6 \
  --skip-existing \
  2>&1 | tee results.log
```

如果 BAM 和 FASTA 位于同一个机械硬盘、NAS 或低吞吐共享存储，建议先使用
`--workers 2`。worker 越多并不一定越快，最终应以目标服务器上 10–20 个代表样本的
墙钟时间为准。

建议先选取 10–20 个具有代表性的 BAM，在最终服务器和存储上记录 `/usr/bin/time` 的
`real` 时间。若 n 个样本耗时 T，则相似数据规模下 N 个样本的初步估算为
`T × N / n`；并行效率还应根据 SSD、机械盘、NAS 或共享文件系统重新校正。

### Python 中构建 DataFrame

```python
import pandas as pd
from cfdna_features import analyze_sample

features = analyze_sample("sample.bam", "reference.fa")

motif_table = pd.DataFrame(
    {
        "motif": features.motifs.motifs,
        "count": features.motifs.counts,
        "frequency": features.motifs.frequencies,
    }
)

print(features.motifs.total)
print(features.motifs.mds)
print(features.motifs.stats["filter_counts"])
```

## TSS coverage 实例

推荐使用标准 BED6：

```text
chr1	11868	11869	DDX11L1	0	+
chr1	29553	29554	WASH7P	0	-
```

坐标遵循 BED 的 0-based、half-open 定义。负链 profile 会翻转，使负坐标始终代表
转录上游，正坐标代表转录下游。

```python
from cfdna_features import AnalysisConfig, analyze_sample

features = analyze_sample(
    "sample.bam",
    "reference.fa",
    tss_bed="genes.tss.bed",
    config=AnalysisConfig(
        tss_window=1000,
        tss_mid_start=-250,
        tss_mid_end=250,
    ),
)

print(features.tss.valid_tss)
print(features.tss.skipped_tss)
print(features.tss.coverage)
print(features.tss.mid_coverage)
print(features.tss.mid_to_background_ratio)
```

这里统计的是单端 read 在参考序列上的实际 aligned blocks，不按假定片段长度向外延伸。
低深度 NIPT 的单基因 coverage 可能很稀疏，聚合 profile 通常更稳定。

## 直接调用底层模块

```python
from cfdna_features import count_end_motifs
from cfdna_features import compute_tss_coverage, load_tss_bed

motifs, counts, stats = count_end_motifs(
    "sample.bam",
    "reference.fa",
    min_mapq=30,
    max_nm=None,
)

tss = compute_tss_coverage(
    "sample.bam",
    load_tss_bed("tss.bed"),
    window=1000,
    mid_start=-250,
    mid_end=250,
)
```

## 方法依据

- 4-mer 5′ end motif：
  [Jiang et al., Cancer Discovery, 2020](https://doi.org/10.1158/2159-8290.CD-19-0622)
- 单端 35 bp NIPT 的 4-mer motif 与 MDS：
  [cfGWAS reveal genetic basis of cell-free DNA end motifs](https://pmc.ncbi.nlm.nih.gov/articles/PMC12913877/)
- cfDNA TSS/nucleosome footprint：
  [Snyder et al., Cell, 2016](https://doi.org/10.1016/j.cell.2015.11.050)
- NIPT TSS ±1 kb profile 与 GC bias：
  [A Deep-Learning Pipeline for TSS Coverage Imputation](https://pmc.ncbi.nlm.nih.gov/articles/PMC8678047/)
- TSS ±500 bp、中心 ±250 bp 与侧翼归一化示例：
  [Longitudinal integrative cfDNA analysis in gestational diabetes](https://pmc.ncbi.nlm.nih.gov/articles/PMC11384941/)

## 常见问题

### `No valid motif records were produced`

优先检查单样本 summary 或 BAM：

- BAM 是否缺少 `NM` tag；若缺少，使用 `--max-nm none`。
- BAM 与 FASTA 是否为同一参考版本。
- 染色体是否使用不兼容的命名。
- MAPQ/NM 阈值是否过严。

### `BAM contigs missing from FASTA` 或长度不一致

不能混用 hg19、GRCh37、hg38、GRCh38 或不同 decoy/alt 版本。应使用产生 BAM 时的原始
FASTA。代码会在计算前比较所需 contig 的长度并拒绝不匹配组合。

### FASTA 无法打开

确认 FASTA 索引存在：

```bash
samtools faidx reference.fa
```

### 输出目录提示已锁定

说明另一个批任务正在写同一目录。等待其结束，或者为新任务指定不同 `-o`。异常退出后
操作系统会释放 advisory lock，原锁文件可以保留，不影响下次运行。

### 运行速度慢

- 先用单个或 10–20 个代表样本 benchmark。
- SSD/NVMe 可逐步增加 worker；单机械盘通常使用 1–2 个。
- 不要把 CPU 核数直接等同于最优 worker 数，批处理经常受磁盘吞吐限制。
- 使用 `--skip-existing` 安全恢复已中断任务。

## 开发与验证

```bash
python -m unittest discover -s tests -v
python -m compileall -q cfdna_features extract_motif_batch.py
python -m pip wheel . --no-deps --wheel-dir dist
```

GitHub Actions 在 Python 3.10 和 3.12 上执行相同的测试、编译和 wheel 构建。提交代码前
不要加入真实样本清单、患者标识、绝对路径、BAM、FASTA 或分析输出。AI agent 应先阅读
[`AGENTS.md`](AGENTS.md)。
