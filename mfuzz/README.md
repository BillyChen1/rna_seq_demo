# Mfuzz 三阶段表达分析

本目录可以独立复制和运行。只需一张样本表、每个样本一份 Salmon 定量和一张转录本映射表。所有设置集中在 [config.yml](config.yml)。默认配置使用 `0h`、`12h`、`48h` 三组，并同时运行 pairwise 与 LRT 两套完整分析。

## 先检查输入

本机备有 9 个样本。在 `mfuzz/` 目录打开 PowerShell：

```powershell
$r = 'D:\APP_lab\R-4.5.0\bin\Rscript.exe'
& $r --vanilla run_all.R --check
```

在项目根目录时使用 `& $r --vanilla mfuzz/run_all.R --check`。检查模式读取配置、样本表、Salmon 表头与 MD5、映射表，列出所选方法、比较和样本顺序。它不执行分析、不联网、不创建结果目录，也不检验全部分析包。

```text
mfuzz/
  config.yml
  run_all.R             统一入口
  module.R              配置、输入、分支路径及输出保护
  01_deseq2.R           pairwise / LRT 差异分析
  02_cluster.R          Mfuzz 聚类
  03_figures.R          韦恩图（仅 pairwise）与热图
  04_enrich.R           GO / KEGG 富集
  input/
    samples.csv          本机样本表（Git 忽略）
    samples.example.csv
    tx2gene.csv
    tx2gene_grch38.csv
    quant/<sample>/quant.sf
  library/               可选的本地 R 包
  runs/T_methods/        默认运行根目录
    pairwise/
    lrt/
  tests/check.R          离线接口测试
```

实际样本表、定量文件、`library/` 和 `runs/` 默认被 Git 忽略。

## 更换数据

1. 将 [input/samples.example.csv](input/samples.example.csv) 复制为本地 `input/samples.csv`。必需列为 `sample,group`，样本 ID 唯一，组名精确匹配 `stages`。当前每组至少 2 个独立样本。实际样本表也可用可选 `file` 列指定绝对路径或相对于样本表目录的定量文件。
2. 将各样本的 `quant.sf` 放入 `input/quant/<sample>/`，或通过 `file` 列指定。保留 Salmon 制表符格式和五列 `Name, Length, EffectiveLength, TPM, NumReads`。
3. 放入 `input/tx2gene.csv`，第一行为表头，前两列依次为转录本 ID 和基因 ID。保留参考注释版本号。当前小鼠配置使用 GRCm39。
4. 修改 `stages`、物种、差异方法、阈值和输出路径，再运行 `--check`。

## 独立配置

默认读取入口旁的 `config.yml`。用 `--config FILE` 可指定其他配置；命令行 FILE 相对于启动目录，配置内路径相对于该配置文件所在目录。Windows 路径建议写为 `D:/data/...`。

| 配置 | 作用 |
| --- | --- |
| `paths.samples`、`quant_dir`、`tx2gene`、`output` | 样本表、定量根目录、映射表和本次运行根目录 |
| `paths.bulk_reference` | 默认 `null`。设为 `../output` 时，pairwise 可按比较名核对旧 bulk 结果；没有参考表时为 `NA` |
| `stages` | 恰好三个有序组。pairwise 按第二组相对第一组、第三组相对第一组、第三组相对第二组生成比较；LRT 把三组全部放入一个模型 |
| `species.orgdb`、`species.kegg_organism` | 差异注释与富集共用 OrgDb，KEGG 使用对应物种代码 |
| `differential.method` | `pairwise`、`lrt` 或 `both`；旧配置缺省时按 `pairwise` |
| `differential.min_replicates`、`min_count_per_sample`、`fold_change` | 最少重复数、最低计数门槛、原始倍数门槛 |
| `differential.pvalue_type` | pairwise 与 LRT 共用：`pvalue` 使用原始 P，`padj` 使用 BH 校正 P |
| `differential.pvalue`、`padj` | 两种指标各自的阈值，判定均为严格小于 |
| `clustering` | `centers` 控制簇数，`seed` 控制随机种子，`iter_max` 控制最大迭代次数 |
| `plotting` | dataset、title 调整图中文字，show_categories 控制富集图展示条目数 |
| `enrichment` | GO/KEGG 的 P、q 阈值及 KEGG 代理设置 |

`enrichment.proxy_enabled: true` 时，每个 KEGG 请求使用 `proxy_url`；设为 `false` 时临时清除继承的代理环境变量后直连，请求结束或报错后恢复原环境。开启代理时 `proxy_url` 必须为非空地址，关闭时可为 `null`。请求失败会直接报告，不自动切换线路重试。

## 运行方式与目录保护

```powershell
# 按 differential.method 运行完整流程
& $r --vanilla run_all.R

# 分步执行
& $r --vanilla run_all.R --de-only
& $r --vanilla run_all.R --plots-only
& $r --vanilla run_all.R --enrich-only

# 另一份配置
& $r --vanilla run_all.R --config other.yml
```

`paths.output` 是运行根目录，实际结果按方法放入两个独立分支：

```text
<paths.output>/
  pairwise/    pairwise DESeq2、并集/韦恩、Mfuzz、热图、GO/KEGG
  lrt/         LRT 整体检验、入选基因、Mfuzz、热图、GO/KEGG
```

- `method: pairwise` 只生成 `pairwise/`。
- `method: lrt` 只生成 `lrt/`。
- `method: both` 在一次调用中依次生成两个完整分支。开始计算前会检查所有目标分支，任一已有同阶段结果就整体停止。

| 模式 | 读取 | 生成（每个所选分支内） |
| --- | --- | --- |
| 默认/full | 完整输入 | DE 结果、`de_input.rds`、Mfuzz、图、富集 |
| `--de-only` | 完整输入 | DE 结果和 `de_input.rds` |
| `--plots-only` | 分支内 `de_input.rds` | 重新聚类，生成分簇表、热图；pairwise 另有韦恩图 |
| `--enrich-only` | 分支内 `mfuzz_genes.csv` | 每簇 GO/KEGG 表及图 |

完整运行及 `--de-only` 要求所选分支不存在或为空。后两个模式可以接续上一步，并保护已有的同阶段结果。可以在同一根目录下先运行一个方法，再用另一方法配置补建尚未存在的分支；已有分支不会被覆盖。

旧版直接平铺在 `paths.output/` 下的结果不自动迁移，检测到这些文件时会报错。请换用新的输出根目录。当前默认根目录 `runs/T_methods` 与旧 `runs/T` 分开。

- 改变定量、映射、分组、方法、指标或阈值时，从差异分析重新开始。`de_input.rds` 保存方法、指标、阈值、设置和分支专属结果，聚类步骤会严格核对。
- 仅改变聚类或热图时，可将对应分支的 `de_input.rds` 复制到新根目录下的同名方法分支，再执行 `--plots-only` 和 `--enrich-only`。
- 仅改变富集参数时，可复制对应分支的 `mfuzz_genes.csv` 到新根目录下同名分支，再执行 `--enrich-only`。

RStudio 中 `source("run_all.R")` 默认运行完整流程；只读检查可写为：

```r
local({
  mfuzz_args <- c("--check")
  source("run_all.R", local = TRUE)
})
```

## 差异基因选取

两种方法都使用 `tximport(type="salmon", tx2gene=...)`，转录本 ID 忽略首个 `|` 后文字，基因汇总后去版本号。统计量或阈值所依赖的指标为 `NA` 时不入选。随后都用 `orgdb` 把 Ensembl ID 映射为 symbol 和 Entrez；symbol 或 Entrez 缺失的基因不进入输出表。

### pairwise：传统两两比较

对三个比较分别独立拟合 6 个样本，设计为 `~ group`。每个比较先保留：

```text
总计数 >= min_count_per_sample × 该次比较样本数
```

再运行 `DESeq()` 的默认 Wald 检验，`results()` 使用 `contrast=c("group","treat","control")`、BH 校正，并把独立过滤的 `alpha` 设为配置的 `differential.padj`。

方向由所选指标判定：

```text
direction = UP   当所选指标 < 对应阈值 且 log2FC >  log2(fold_change)
direction = DOWN 当所选指标 < 对应阈值 且 log2FC < -log2(fold_change)
```

`pvalue_type: pvalue` 使用原始 P 与 `differential.pvalue`；`pvalue_type: padj` 使用 BH `padj` 与 `differential.padj`。`passes_padj` 始终按配置的 `padj` 阈值和倍数单独计算。每次比较分别校正，三次比较的上下调并集形成 pairwise 分支的聚类输入，不跨三次比较联合校正。

### lrt：三组整体检验

将全部 9 个样本放进同一个模型：

```r
design = ~ group
DESeq(dds, test = "LRT", reduced = ~ 1)
```

每个基因做一次自由度为 2 的整体检验，回答“三组之间是否存在某种差异”，能覆盖持续上升/下降、峰型、谷型及其他非单调变化。计数过滤只做一次，门槛为 `min_count_per_sample × 全部样本数`，与 pairwise 的各比较独立过滤不同。

整体检验同样支持两种判定指标：

- `pvalue_type: pvalue`：LRT 原始 `pvalue < differential.pvalue`；
- `pvalue_type: padj`：LRT BH `padj < differential.padj`。

多水平 LRT 的默认 `log2FoldChange` 不能直接解释为某一对组的方向。因此脚本在同一个全模型上显式提取三个模型内两两 Wald 对比的 `log2FoldChange`，只用于效应量和方向描述，不用这些两两 P 值再次筛选。最终入选条件为：

```text
所选整体检验指标 < 对应阈值
且 max(|三个模型内两两 log2FC|) > log2(fold_change)
```

例如 `fold_change: 2` 时，整体检验通过后还要求至少有一对组的模型估计倍数超过 2。`lrt_omnibus.csv` 列出全部被检验基因及三个两两 `log2FC`、最大绝对效应和三个判定列；`lrt_selected_genes.csv` 是最终入选基因。`lrt_summary.csv` 同时记录所选指标、阈值、效应达标数、入选数及 `padj` 对照数。

## 聚类、绘图与富集

两个分支的后续实现相同，各自读取自己的差异缓存：

1. 对入选基因计算每个阶段的样本 TPM 算术均值。
2. 去掉三阶段均值完全相同的基因，记录到 `excluded_constant.csv`。
3. 对每个基因跨三个阶段做逐行 Z 分数标准化。
4. `mestimate()` 自动估算模糊系数，用配置的 `centers`、`seed`、`iter_max` 运行 Mfuzz。默认配置为 3 簇、seed 2026；四簇时按峰、谷、升、降模板重排展示编号，其他簇数保留模型编号。
5. 基因按最大隶属度归入硬簇，同时保留全部隶属度。没有最大隶属度阈值，全部非恒定入选基因都会获得簇号。
6. 每簇用全部硬分配基因的 SYMBOL，经 `bitr()` 转为去重 ENTREZID，再做 GO 和 KEGG 过度代表分析。使用数据库默认背景；GO 为 BP/CC/MF，KEGG 为配置物种。

默认组均值 TPM 和阶段连线是对分组轮廓的探索，不代表同一个体随访；聚类没有直接使用重复样本方差。富集使用数据库全局背景，不等同于以全部检测基因或聚类基因为背景。

### 图形差别

- pairwise 分支：`venn6` 展示三个比较各自上/下调的六集合重叠，`venn3` 合并每次比较的上下调后展示三个比较之间的重叠。区域数为互斥基因数，集合总数为包含重叠的总数。
- lrt 分支：没有三次独立的方向性显著集合，因此不生成方向性韦恩图；只生成 Mfuzz 热图，并在表中通过三个两两 `log2FC` 描述方向。
- 两个分支都生成同结构的 `mfuzz_heatmap.*`：左图每线一个基因，按最大隶属度着色，深线为中心；右图按三组均值 Z 分数着色，簇内按最大隶属度降序。

GO/KEGG 的 `pvalueCutoff` 与 `qvalueCutoff` 来自 `enrichment`。条目出现在 CSV 中不等于达到常规显著性，应查看 `pvalue`、`p.adjust`、`qvalue`。图只展示前 `show_categories` 个条目。

## 安装与离线测试

完整项目可在根目录运行 `Rscript install_packages.R`。仅复制本模块时可在模块目录运行：

```r
dir.create("library", showWarnings = FALSE)
.libPaths(c("library", .libPaths()))
install.packages(c("venn","e1071","BiocManager","yaml","ggplot2"), lib=.libPaths()[1],
                 repos="https://cran.r-project.org")
BiocManager::install(c("Mfuzz","Biobase","DESeq2","AnnotationDbi","org.Mm.eg.db",
                       "tximport","clusterProfiler","enrichplot","GO.db"),
                     lib=.libPaths()[1], ask=FALSE, update=FALSE)
capabilities(c("tcltk", "cairo", "png"))
```

历史结果环境为 R 4.5.0、Bioconductor 3.21、Mfuzz 2.68.0、venn 1.13。入口会优先加载 `library/`。

离线测试：

```powershell
& $r --vanilla tests/check.R
```

测试只需 R 与 yaml，覆盖配置兼容、指标切换、LRT 阈值与效应量逻辑、单/双方法调度、分支目录隔离、分步缓存、全目标预检与覆盖保护；不执行真实生物信息分析。

## 结果索引

### pairwise 分支

| 文件 | 内容 |
| --- | --- |
| `12h_vs_0h.csv`、`48h_vs_0h.csv`、`48h_vs_12h.csv` | 各比较完整 DESeq2 结果、注释、`direction`、`passes_padj` |
| `contrast_summary.csv` | 各比较注释数、所选指标上下调数、`padj` 数和旧结果核对 |
| `deg_union.csv` | 并集基因在三次比较的方向、倍数、P/padj 与六集合标记 |
| `union_sample_tpm.csv` | 并集基因在各独立样本的 TPM |
| `venn6.pdf/png`、`venn3.pdf/png`、`venn*_regions.csv` | 方向性和跨比较韦恩图及区域计数 |

### lrt 分支

| 文件 | 内容 |
| --- | --- |
| `lrt_omnibus.csv` | 全部整体检验结果、三个模型内两两 `log2FC`、`max_abs_log2FC`、通过指标/效应/最终入选标记 |
| `lrt_selected_genes.csv` | 通过所选指标和效应量门槛的最终入选基因 |
| `lrt_summary.csv` | 样本数、检验基因数、指标和阈值、各阶段通过数 |
| `selected_sample_tpm.csv` | 入选基因在各独立样本的 TPM |

### 两个分支共有

| 文件 | 内容 |
| --- | --- |
| `de_input.rds`、`mfuzz_fit.rds` | DE 缓存和 Mfuzz 模型；包含方法、指标、阈值及设置 |
| `mfuzz_genes.csv`、`cluster_k.csv` | 注释、簇号、最大隶属度、全部隶属度、三组 TPM 均值和 Z 分数 |
| `cluster_centers.csv` | 每簇基因数、原始簇编号、标准化中心 |
| `excluded_constant.csv` | 组均值恒定而未进入聚类的入选基因 |
| `summary.csv` | 差异/效应阈值、指标、入选或并集基因数、聚类数、m、seed |
| `mfuzz_heatmap.pdf/png` | 隶属度轨迹图和三阶段 Z 分数热图 |
| `enrich/go_cluster_k.*`、`enrich/kegg_cluster_k.*` | 每簇 CSV、柱状图和气泡图，各有 PNG/PDF |
| `session_info.txt`、`plot_session.txt`、`enrich_session.txt` | 对应运行阶段的 R 与包版本 |

`runs/` 中旧版单层结果不会作为新缓存读取；所有新结果均以实际运行后的分支输出为准。
