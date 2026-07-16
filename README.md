# Single-end cfDNA / NIPT Feature Extraction

面向 **35 bp 单端（single-end, SE）NIPT/cfDNA BAM** 的特征计算代码，当前提供：

- 5′ end motif 频率、count 和 motif diversity score（MDS）
- 转录起始位点（TSS）周围的 read coverage profile
- TSS 中心区覆盖、百万归一化分数和中心/背景覆盖比

本仓库只保留特征计算核心，不包含样本清单生成、数据下载、比对或下游统计建模代码。

> 双端 BAM 可以逐 read 运行，但代码不会重建 fragment。read1/read2 会分别计数，
> 结果不能解释为 fragment-level motif 或 fragment coverage。

## 核心文件

- `end_motif_batch.py`：单样本或批量特征计算入口
- `end_motif_utils.py`：motif 提取、过滤、计数和参考序列访问
- `tss_coverage.py`：单端 read 的 TSS coverage 与 TSS score
- `tests/`：toy BAM 集成测试

## 推荐默认参数

下表是针对 **35 bp 单端 NIPT BAM** 的默认配置。`k=4` 和 TSS ±1 kb 是常见方法定义；
MAPQ、NM 等阈值没有跨研究统一标准，当前值是质量与保留率之间的工程折中。

| 参数 | 默认值 | 建议与含义 |
|---|---:|---|
| `--k` | `4` | 生成 256 个 4-mer，便于与主流 cfDNA end-motif 研究比较 |
| `--min-mapq` | `20` | 适合 35 bp 单端数据的折中；强调特异性时可提高到 `30` |
| `--max-nm` | `2` | 35 bp read 最多允许 2 个 mismatch/indel；不同 read 长度应重新评估 |
| duplicate | 默认删除 | PCR duplicate 不重复贡献 motif 或 TSS coverage |
| secondary/supplementary | 默认删除 | 避免同一 read 的多条比对重复计数 |
| chromosome | 默认常染色体、X、Y、M/MT | 排除 alt/random contig；兼容 `chr1` 和 `1` 命名 |
| BAM 完整性 | 默认严格 | 缺少 EOF 标记时失败；只有确认文件完整时才使用 `--ignore-truncation` |
| `--tss-window` | `1000` | 输出 TSS 上下游各 1 kb 的方向统一 coverage profile |
| TSS center | `-250..+250` | 用于中心区 coverage；其余窗口作为背景计算中心/背景比 |
| duplicate TSS | 不自动合并 | BED 中每一行作为一个独立 TSS，建议输入前完成注释版本控制和去重 |

建议所有 case/control 样本使用完全一致的参考基因组、TSS BED、过滤参数和软件版本。
如果 BAM 不是 35 bp 单端 NIPT 数据，不要机械沿用 `NM≤2`；应根据 read 长度和比对器重新校准。

## 安装

```bash
python -m pip install -r requirements.txt
```

输入 BAM 必须与 FASTA 使用同一参考版本。TSS coverage 还要求 BAM 已建立 `.bai` 索引。

## 单样本运行

只计算 4-mer motif，直接使用推荐默认值：

```bash
python end_motif_batch.py \
  --bam /path/to/sample.bam \
  --sample sample01 \
  --group all \
  --fasta /path/to/reference.fa \
  --outdir /path/to/output \
  --workers 1
```

同时计算 motif 与 TSS 特征：

```bash
python end_motif_batch.py \
  --bam /path/to/sample.bam \
  --sample sample01 \
  --group all \
  --fasta /path/to/reference.fa \
  --tss-bed /path/to/tss.bed \
  --outdir /path/to/output \
  --workers 1
```

不传 `--sample` 时，会从 BAM 文件名自动去除常见后缀得到样本名。

## 批量运行

批量模式接受三列、无表头 TSV：

```text
group1 sample01 /path/to/sample01.bam
group1 sample02 /path/to/sample02.bam
group2 sample03 /path/to/sample03.bam
```

列之间使用制表符。运行命令：

```bash
python end_motif_batch.py \
  --bam-list /path/to/bam_list.tsv \
  --fasta /path/to/reference.fa \
  --tss-bed /path/to/tss.bed \
  --outdir /path/to/output \
  --workers 4 \
  --skip-existing \
  --merge-out /path/to/output/motif.merge.tsv
```

`--skip-existing` 只有在输出表完整，且 BAM、FASTA、TSS BED 与参数元数据一致时才跳过。

## TSS BED

推荐使用标准 BED6：

```text
chr1  11868  11869  DDX11L1  0  +
```

同时兼容 BED3，以及第 4 列为 strand、最后一列为名称的扩展 BED7。坐标为 BED 的
0-based、half-open 定义。一碱基区间直接作为 TSS；已扩展的对称窗口取区间中点。
负链 TSS 会翻转，使负坐标始终表示转录上游、正坐标表示转录下游。

这里的 coverage 是单端 read 在参考基因组上的**实际比对跨度**，不会根据假定片段长度
向外延伸。超低深度 NIPT 中单个基因的 TSS score 可能很稀疏，聚合 profile 通常更稳健；
跨批次比较还应评估 GC bias。

## 输出

每个样本默认生成：

- `<sample>.end_motif.4mer.freq.tsv`：motif、count、frequency
- `<sample>.end_motif.4mer.freq.tsv.meta.json`：输入文件身份和运行参数

启用 TSS 时增加：

- `<sample>.tss.profile.tsv`：相对位置、coverage sum、mean coverage、coverage CPM
- `<sample>.tss.scores.tsv`：每个 TSS 的中心区 coverage 和百万归一化分数
- `<sample>.tss.summary.tsv`：有效 TSS、合格 read 数和中心/背景覆盖比

批量任务还会生成 `run_summary.tsv`、`freq_manifest.tsv`，并可通过 `--merge-out`
输出 motif frequency 与 MDS 矩阵。

## 何时覆盖默认值

- 想提高比对特异性：使用 `--min-mapq 30`
- 上游已可靠去重但希望保留 duplicate 标记记录：明确使用 `--keep-duplicates`
- read 长度明显长于 35 bp：重新评估 `--max-nm`，不要直接沿用 `2`
- 需要 6-mer 探索：使用 `--k 6`，但特征数会从 256 增至 4096
- 调试小样本：使用 `--sample-limit 10000 --workers 1`
- 机械盘或网络盘：建议 `--workers 2` 到 `4`，避免并发随机读取拖慢整体速度

## 方法依据

- 4-mer 5′ end motif 和按全部 fragment ends 归一化：
  [Jiang et al., Cancer Discovery, 2020](https://doi.org/10.1158/2159-8290.CD-19-0622)
- 单端 35 bp NIPT 数据中的 4-mer motif 与 MDS：
  [cfGWAS reveal genetic basis of cell-free DNA end motifs](https://pmc.ncbi.nlm.nih.gov/articles/PMC12913877/)
- cfDNA TSS/nucleosome footprint 基础：
  [Snyder et al., Cell, 2016](https://doi.org/10.1016/j.cell.2015.11.050)
- NIPT TSS profile 使用 TSS ±1 kb，并指出 GC bias 的影响：
  [A Deep-Learning Pipeline for TSS Coverage Imputation](https://pmc.ncbi.nlm.nih.gov/articles/PMC8678047/)
- TSS ±500 bp、中心 ±250 bp 与侧翼归一化示例：
  [Longitudinal integrative cfDNA analysis in gestational diabetes](https://pmc.ncbi.nlm.nih.gov/articles/PMC11384941/)

这些论文支持特征定义，但不意味着 MAPQ/NM 存在唯一标准。默认过滤值应在正式队列中通过
read 保留率、motif 稳定性、批次效应和重复样本一致性进一步验证。
