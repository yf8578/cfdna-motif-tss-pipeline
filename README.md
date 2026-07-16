# Single-end cfDNA / NIPT Motif and TSS Pipeline

> **适用范围：本 pipeline 面向单端测序（single-end, SE）NIPT/cfDNA 数据开发并完成验证。**
>
> 双端 BAM 可以被逐 read 读取，但当前代码**不会配对、去重 fragment 或重建完整片段**，
> 因而双端结果仍是 read-level 统计，不能解释为 fragment-level motif 或 fragment coverage。

可迁移的单端 cfDNA / NIPT `5' end motif` 与 TSS 覆盖度批量分析工具包。

这套目录可以单独拷走使用。建议保留整目录，不只拷单个脚本。

## 目录说明

- `end_motif_batch.py`: 主批量入口，按样本提取 motif
- `end_motif_utils.py`: 底层取序列和计数逻辑
- `make_bam_list.py`: 从 BAM 目录生成 `bam_list.tsv`
- `merge_existing_freqs.py`: 不重跑 BAM，只把已有 `freq.tsv` 合并成矩阵
- `run_end_motif.sh`: 可直接改路径复用的运行模板
- `compare_soft_logic.py`: 对照软著逻辑和 Python 逻辑
- `tss_coverage.py`: 单端 read 的 TSS 覆盖曲线和中心区分数
- `soft_logic_biostrings_compare.R`: 软著 `Biostrings` 逻辑复现
- `requirements.txt`: Python 依赖

## 分析对象

| 输入与分析类型 | 支持情况 | 统计单位与说明 |
|---|---|---|
| 单端 BAM：5′ end motif | **正式支持，推荐** | 每条合格 read 贡献 1 个 motif |
| 单端 BAM：TSS coverage | **正式支持，推荐** | 统计 read 的实际参考基因组比对跨度，不外推 fragment |
| 双端 BAM：逐 read motif/coverage | 可运行，但未作为主要场景验证 | read1/read2 分别计数，不合并为 fragment |
| 双端 BAM：fragment-level motif/coverage | **暂不支持** | 未根据配对关系重建 fragment，不应作 fragment-level 解释 |

当前脚本提取的是：

- 每条有效 read 的 `5' 端`
- 在参考基因组上的对应 `k-mer`
- 默认 `k=4`

对单端数据：

- 每条 read 贡献 1 个 `5' end motif`
- 可以统计该 read 在参考基因组上的实际比对区间对 TSS 的覆盖
- 不会根据假定片段长度向外延伸，因此不把单端 read 伪装成完整 fragment

对双端数据：

- 当前实现会把 read1 和 read2 当作两条独立 read，因此一个完整配对通常产生 2 个 motif 记录
- 不检查两个 mate 是否共同构成有效 fragment，也不输出 fragment-level motif
- TSS coverage 同样只叠加两条 read 各自的比对区间，不填充两端之间的完整 fragment 区域

## 依赖

```bash
pip install -r requirements.txt
```

## 输入格式

### 方式 1：`bam_list.tsv`

三列，无表头：

```tsv
group	sample	/path/to/sample.bam
```

如果你暂时没有分组，`group` 可以全部写成同一个值，例如 `all`。

### 快速生成 `bam_list.tsv`

如果你的 BAM 都在一个大目录里，可以直接生成：

```bash
python make_bam_list.py \
  --bam-root /path/to/bam_root \
  --out /path/to/bam_list.tsv \
  --group-mode all \
  --group-name all
```

如果想把父目录名当分组：

```bash
python make_bam_list.py \
  --bam-root /path/to/bam_root \
  --out /path/to/bam_list.tsv \
  --group-mode parent
```

### 方式 2：自动扫描目录

假设目录结构类似：

```text
bam_root/
  batch01/sample01.bam
  batch02/sample02.bam
```

脚本会把父目录名当成 `group`。

## 推荐运行方式

### 1. 大队列生产模式

默认只输出每个样本的频率表，不输出逐条 motif 明细，适合大样本量。

```bash
python end_motif_batch.py \
  --bam-list /path/to/bam_list.tsv \
  --fasta /path/to/reference.fa \
  --outdir /path/to/motif_out \
  --k 4 \
  --workers auto \
  --skip-existing \
  --merge-out /path/to/motif_out/motif.merge.tsv
```

### 2. 同时统计单端 TSS 覆盖

```bash
python end_motif_batch.py \
  --bam-list /path/to/bam_list.tsv \
  --fasta /path/to/reference.fa \
  --outdir /path/to/motif_out \
  --min-mapq 15 \
  --max-nm 3 \
  --tss-bed /path/to/hg38.tss.bed \
  --tss-window 1000 \
  --tss-mid-start -150 \
  --tss-mid-end 50 \
  --workers 4 \
  --skip-existing
```

`--tss-bed` 支持：

- 标准 BED6：`chrom start end name score strand`
- 泳洁旧流程的 BED7：第 4 列为 `strand`，最后一列为基因/TSS 名称
- BED3：按正链处理并自动生成名称

一碱基区间直接作为 TSS；已经扩展成 2001 bp 的旧版 TSS BED 会取区间中点。
脚本自动兼容 `chr1` 与 `1` 两类染色体命名。TSS 覆盖定义与泳洁流程一致：
统计过滤后单端 read 的实际比对跨度，不推断未知的 fragment 另一端。

推荐参数如果你想和软著逻辑保持一致：

```bash
python end_motif_batch.py \
  --bam-list /path/to/bam_list.tsv \
  --fasta /path/to/reference.fa \
  --outdir /path/to/motif_out \
  --k 4 \
  --min-mapq 15 \
  --max-nm 3 \
  --workers auto \
  --skip-existing \
  --merge-out /path/to/motif_out/motif.merge.tsv
```

### 3. 自动发现 BAM

```bash
python end_motif_batch.py \
  --bam-root /path/to/bam_root \
  --fasta /path/to/reference.fa \
  --outdir /path/to/motif_out \
  --k 4 \
  --workers auto \
  --skip-existing
```

### 4. 调试模式

先限制每个样本只处理部分 reads：

```bash
python end_motif_batch.py \
  --bam-list /path/to/bam_list.tsv \
  --fasta /path/to/reference.fa \
  --outdir /path/to/motif_out \
  --k 4 \
  --workers 1 \
  --sample-limit 10000
```

### 5. 直接改模板运行

如果你不想每次敲长命令，直接复制并编辑：

```bash
bash run_end_motif.sh
```

## 输出

默认每个样本输出：

```text
outdir/<group>/<sample>/<sample>.end_motif.4mer.freq.tsv
```

文件内容：

```tsv
motif	count	freq
AAAA	1234	0.0123
AAAT	567	0.00567
...
```

整个任务还会输出：

- `run_summary.tsv`
- `freq_manifest.tsv`
- 可选 `motif.merge.tsv`
- `<sample>.end_motif.<k>mer.freq.tsv.meta.json`：断点续跑参数和输入文件身份

启用 `--tss-bed` 时，每个样本还会输出：

- `<sample>.tss.profile.tsv`：相对 TSS 位置、覆盖总和、每 TSS 平均覆盖和 CPM
- `<sample>.tss.scores.tsv`：各基因/TSS 中心区覆盖及旧流程兼容的百万分数
- `<sample>.tss.summary.tsv`：有效 TSS 数、过滤后 read 数、中心/背景覆盖比等

负链 TSS 会翻转方向，因此 profile 中的负坐标始终表示转录上游，正坐标表示转录下游。

如果后续分组改了，不想重跑 BAM，可以直接重建矩阵：

```bash
python merge_existing_freqs.py \
  --manifest /path/to/freq_manifest.tsv \
  --out /path/to/new_grouped.merge.tsv \
  --k 4
```

## 参数说明

- `--k`: motif 长度，常用 `4` 或 `6`
- `--min-mapq`: 最低 MAPQ，默认 `0`
- `--max-nm`: 最大 NM，不设则不按 NM 过滤
- `--workers`: 并发进程数，`auto` 默认最多 8
- `--skip-existing`: 频率文件完整且输入文件、参数和元数据一致时才跳过
- `--write-detail`: 额外输出逐条 motif 明细，不建议大规模启用
- `--ignore-truncation`: 容忍缺少 EOF 标记的 BAM；生产分析默认严格读取
- `--tss-bed`: 可选 TSS BED，启用单端 read 覆盖统计
- `--tss-window`: TSS 上下游窗口，默认 1000 bp
- `--tss-mid-start/--tss-mid-end`: 中心区，默认 −150 到 +50 bp

## 复用建议

推荐长期保留的最小文件集：

- `end_motif_batch.py`
- `end_motif_utils.py`
- `make_bam_list.py`
- `merge_existing_freqs.py`
- `run_end_motif.sh`
- `requirements.txt`
- `tss_coverage.py`（需要 TSS 统计时）

推荐标准流程：

1. 用 `make_bam_list.py` 生成 `bam_list.tsv`
2. 用 `end_motif_batch.py` 批量跑每个样本的 `freq.tsv`
3. 用 `motif.merge.tsv` 或 `merge_existing_freqs.py` 做后续矩阵整理

## case/control 的建议

正确流程是：

1. 每个样本先单独提取 motif
2. 得到每个样本自己的 `freq.tsv`
3. 再根据 `group` 做 case/control 比较

不要先把 case 或 control 的 BAM 合并后再计算 motif。

## 十万样本时的建议

- 默认不要开 `--write-detail`
- 先只生成每样本 `freq.tsv`
- 使用 `--skip-existing` 支持断点续跑
- 如果 BAM 在机械盘、外接盘或网络盘，先把 `--workers` 设成 `4`
- 如果 BAM 在本地 SSD，再尝试 `--workers 6` 或 `8`
