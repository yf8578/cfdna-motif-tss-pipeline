# cfDNA Features

用于 **35 bp 单端（single-end, SE）NIPT/cfDNA BAM** 的 Python 特征计算包。

当前计算：

- 5′ 4-mer end-motif count、frequency 和 motif diversity score（MDS）
- 转录起始位点（TSS）周围的 read coverage profile
- TSS 中心区覆盖和中心/背景覆盖比

仓库只保留可导入的特征计算模块，不包含 CLI、样本清单生成、比对流程或下游建模代码。

> 双端 BAM 也会被逐 read 读取，但本包不会配对或重建 fragment。因此双端结果仍是
> read-level 统计，不能解释为 fragment-level motif 或 fragment coverage。

## 安装

```bash
python -m pip install -e .
```

默认只依赖 `pysam`。如需使用 `pyfastx` 加速 FASTA 随机访问：

```bash
python -m pip install -e '.[fast-fasta]'
```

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

脚本默认使用下文的推荐参数。常用覆盖方式：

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
文件大小和纳秒修改时间、k、MAPQ、NM、duplicate、染色体范围和 FASTA backend。
任一项变化都会重新计算。

单个 BAM 失败不会阻止其他样本运行；只要存在失败样本，脚本最终退出码为 `1`，
失败样本不会保留容易误用的旧结果。

## 推荐默认参数

默认值集中在 `AnalysisConfig`，针对 35 bp 单端 NIPT 数据：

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

| 参数 | 默认值 | 推荐理由 |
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

注意：

- 默认 `max_nm=2` 要求 BAM 包含 `NM` tag；没有该 tag 时设置 `max_nm=None`
- read 长度明显长于 35 bp 时，应重新评估 `max_nm`
- 所有 case/control 必须使用相同参考基因组、TSS BED、配置和软件版本
- TSS coverage 要求 BAM 已建立索引
- 超低深度 NIPT 的单基因 TSS coverage 可能很稀疏，聚合 profile 通常更稳健
- 跨批次 TSS 分析还应单独评估和校正 GC bias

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

TSS BED 推荐使用标准 BED6。坐标遵循 BED 的 0-based、half-open 定义。负链 TSS 会翻转，
使负坐标始终表示转录上游、正坐标表示转录下游。coverage 使用 read 的实际比对跨度，
不会根据假定片段长度向外延伸。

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

## 测试

```bash
python -m unittest discover -s tests -v
```
