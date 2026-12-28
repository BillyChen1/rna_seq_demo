# Mfuzz 三阶段表达分析

本目录可以独立复制和运行。只需一张样本表、每个样本一份 Salmon 定量和一张转录本映射表。所有分析设置集中在 [config.yml](config.yml)。默认不读取上级项目的配置、工具函数、分组表或 bulk 结果。

## 先检查输入

本机已备好 9 个样本。在 `mfuzz/` 目录打开 PowerShell，执行以下命令。

```powershell
$r = 'D:\APP_lab\R-4.5.0\bin\Rscript.exe'
& $r --vanilla run_all.R --check
```

在上级项目根目录时使用 `& $r --vanilla mfuzz/run_all.R --check`。在其他机器上将 `$r` 换为本机的 Rscript 路径。检查模式读取配置、样本表、Salmon 表头与 MD5、映射表，并列出比较和样本顺序。它不执行分析、不联网、不创建结果目录，也不检验全部转录本覆盖率或分析包是否可用。

```text
mfuzz/
  config.yml
  run_all.R             统一入口
  module.R              配置、输入、分组及输出保护
  01_deseq2.R
  02_cluster.R
  03_figures.R
  04_enrich.R
  input/
    samples.csv          本机样本表（Git 忽略）
    samples.example.csv
    tx2gene.csv
    tx2gene_grch38.csv
    quant/
      .gitkeep
      Hnormal-1/quant.sf
      Hnormal-2/quant.sf
      ...
  library/              可选的本地 R 包
  runs/                 首次执行分析时在此生成 default/
  tests/check.R         离线接口测试
```

`input/` 下仅 Git 管理 `samples.example.csv`、`tx2gene.csv`、
`tx2gene_grch38.csv` 和 `quant/.gitkeep`。实际样本表（如 `samples.csv`、
`samples.human.csv`）与所有定量文件均被忽略；`library/` 和 `runs/` 也被
忽略。仅复制 Git 管理的文件时，需另行提供本地样本表、定量文件并安装 R 包。
本模块不依赖项目根目录中的旧流程目录。

## 更换数据

1. 将 [input/samples.example.csv](input/samples.example.csv) 复制为本地样本表（例如 `input/samples.csv`），每个样本一行，必需列为 `sample,group`。样本 ID 唯一，组名精确匹配 `stages`。名称使用英文字母或数字开头，可包含点、下划线、短横线，组名避开 `_vs_`。当前每组至少 2 个独立样本。各比较按样本表中的行序取样。实际样本表由 Git 忽略。
2. 将各样本的 `quant.sf` 放入 `input/quant/<sample>/`。保留 Salmon 原始制表符格式和五列 Name、Length、EffectiveLength、TPM、NumReads。所有样本使用同一参考转录本。
3. 放入 `input/tx2gene.csv`，第一行为表头，前两列依次为转录本 ID 和基因 ID。每个转录本一行，保留参考注释的版本号。当前使用小鼠 GRCm39，转录本如 `ENSMUST00000193812.2`，基因如 `ENSMUSG00000102693.2`。
4. 在配置中修改组名、物种、标题和结果目录，运行 `--check` 核对比较方向。

[input/samples.example.csv](input/samples.example.csv) 是三个有序分组的最小
格式模板，可复制后修改为实际样本；实际表需要与配置中的 `stages` 对应。

如果已有定量文件分散在不同位置，可在样本表增加可选的 `file` 列直接引用文件。该列允许绝对路径，或相对于**样本表所在目录**的路径。空值沿用默认规则。例如，以下两行分别采用默认和自定义路径，完整样本表仍需包含三个组。

```csv
sample,group,file
Hnormal-1,normal,
Hnormal-2,normal,other/Hnormal-2_quant/quant.sf
```

## 独立配置

默认读取入口旁的 `config.yml`。可复制一份用于另一个项目，使用 `--config FILE` 指定。命令行中的 FILE 相对于启动目录，配置中的路径相对于**该配置文件所在目录**。Windows 路径建议写为 `D:/data/...`。自定义配置应保留完整字段。

| 配置 | 作用 |
| --- | --- |
| `paths.samples`、`quant_dir`、`tx2gene`、`output` | 样本表、定量根目录、映射表和本次输出位置 |
| `paths.bulk_reference` | 默认为 null。设为 `../output` 可在本项目按比较名核对已有的 `deseq2/DEseq2_final_diffRes.csv`，缺少参考表时 matches_bulk 为 NA |
| `stages` | 恰好三个有序组。按第二组相对第一组、第三组相对第一组、第三组相对第二组生成比较 |
| `species.orgdb`、`species.kegg_organism` | DE 注释与富集共用 OrgDb，KEGG 使用对应物种代码。需支持 ENSEMBL、SYMBOL 和 ENTREZID |
| `differential` | min_replicates 控制最少重复数，min_count_per_sample 控制总计数门槛，fold_change 填原始倍数；pvalue_type 选择 pvalue 或 padj，pvalue/padj 分别设置对应阈值 |
| `clustering` | centers 控制簇数，seed 控制随机种子，iter_max 控制最大迭代次数 |
| `plotting` | dataset、title 调整图中文字，show_categories 控制富集图展示条目数。建议用简短的英文标题及标签 |
| `enrichment` | 分别设置 GO 和 KEGG 的 P、q 阈值。只有 KEGG 获取在线注释；`proxy_enabled` 选择走 `proxy_url` 或直连，失败不自动切换重试 |

`enrichment.proxy_enabled: true` 时，每个 KEGG 请求使用 `enrichment.proxy_url`；
设为 `false` 时临时清除继承的 HTTP/HTTPS/ALL/NO_PROXY 环境变量后直连，请求
结束或报错后恢复原环境。关闭代理时 `proxy_url` 可为 `null`；开启时必须提供非空
地址。请求失败会直接报告，不再捕获连接错误后切换线路重试。

## 运行与保护已有结果

以下命令均从模块目录运行。需要生成新结果时，选择完整流程或分步流程中的一种。

```powershell
# 默认完整流程
& $r --vanilla run_all.R

# 或依次分步运行
& $r --vanilla run_all.R --de-only
& $r --vanilla run_all.R --plots-only
& $r --vanilla run_all.R --enrich-only

# 另一份配置的只读检查
& $r --vanilla run_all.R --config other.yml --check
```

| 模式 | 读取 | 生成 |
| --- | --- | --- |
| 不加模式 | 完整输入 | 全部结果 |
| `--de-only` | 完整输入 | 样本记录、三次 DESeq2 结果和 de_input.rds |
| `--plots-only` | 输出目录内的 de_input.rds | 重新聚类，导出分簇表、两张韦恩图和热图 |
| `--enrich-only` | 输出目录内的 mfuzz_genes.csv | 每簇的 GO、KEGG 表及图 |

完整流程及差异分析要求输出目录为空或不存在。后两个模式可以接续上一步，检测到已有同阶段结果会停止。默认输出为 `runs/default/`。重复分析或失败后重试时，请指定新的 `paths.output`。复用缓存时只需把所需的输入文件复制到新输出目录。

- 变更定量、映射、分组、差异阈值或注释库时应从差异分析重新开始。新版 `de_input.rds` 会保存所选指标、阈值和完整差异设置并由聚类步骤严格核对；不含这些字段的旧版缓存会被拒绝，需重新执行 `--de-only`。
- 仅改变聚类或热图时，可复制 `de_input.rds`，依次执行绘图和富集。仅改变富集参数时可复制 `mfuzz_genes.csv`，要求包含唯一 gene_id、可映射的 symbol 和正整数 cluster。
- 现有入口不直接接受单张 TPM 表或差异基因表。RStudio 中 `source("run_all.R")` 默认运行完整流程。只读检查可用以下写法。

```r
local({
  mfuzz_args <- c("--check")
  source("run_all.R", local = TRUE)
})
```

## 分析逻辑

1. 默认 normal、caries、pulpitis 各 3 个独立样本。自动生成 caries_vs_normal、pulpitis_vs_normal、pulpitis_vs_caries。每个比较独立使用 tximport 与 DESeq2，设计为 `~ group`。转录本忽略首个竖线之后的文字，基因汇总后去版本号。保留总计数 ≥ 1.5 × 该次比较样本数的基因，去除注释缺失的行。DESeq2 结果使用 BH 方法计算 `padj`，独立过滤的 `alpha` 使用配置的 `differential.padj`；仅 `padj` 或统计量为 NA 的行仍保留，供原始 P 模式筛选。
2. 默认筛选 BH 校正 `padj < 0.05` 且 |log2FC| > log2(1.5)；将 `differential.pvalue_type` 设为 `pvalue` 可改用原始 P 阈值，默认同样为 0.05。每次比较分别进行多重检验校正，再取三次比较上下调并集，以 Ensembl gene ID 去重，不跨比较联合校正。输出中的 `direction` 和聚类使用选定指标；`passes_padj` 始终按配置的 `padj` 阈值单独汇总，便于核对两种口径。
3. 将各组 TPM 算术平均，去掉组均值无变化的基因，再按行标准化。组均值 TPM 是本项目对参考图的复现假设，三个阶段的连线不代表同一个体随访。
4. 使用 Mfuzz 的 mestimate 估计模糊系数，默认 4 簇，种子 2026。4 簇按峰、谷、升、降模板重排编号，其余簇数保留模型编号，隶属度列、分簇文件和热图高度同步变化。基因按最大隶属度归类，保留全部隶属度。原始四簇来自参考图，未进行簇数择优检验。
5. 按簇使用全部分配基因，SYMBOL 转 Entrez ID 后进行过度代表分析，使用数据库默认背景。GO 涵盖 BP、CC、MF，KEGG 使用配置物种。两者默认均与 `clusterProfiler` 一致：富集 P < 0.05 且 q < 0.2；GO/KEGG 阈值可在 `enrichment` 中分别调整。图中展示条目是否显著应查表中 p.adjust。

## 安装与离线测试

使用完整项目时，可在项目根目录运行 `Rscript install_packages.R`，统一安装 bulk 和 Mfuzz 依赖到 R 的默认包库。安装脚本默认通过 `http://127.0.0.1:7897` 访问官方仓库，可通过环境变量 `RNA_SEQ_INSTALL_PROXY` 修改代理地址。此设置与分析时由 `enrichment.proxy_enabled` 和 `enrichment.proxy_url` 控制的 KEGG 请求相互独立。仅复制 Mfuzz 模块时可使用下方安装命令。

历史结果使用的环境为 R 4.5.0、Bioconductor 3.21、Mfuzz 2.68.0、venn 1.13。入口会优先加载 `library/`。DESeq2 步骤使用 tximport、DESeq2、AnnotationDbi、org.Mm.eg.db。聚类绘图使用 Mfuzz、Biobase、e1071、venn，需要 R 支持 Tcl/Tk 和 Cairo PNG。富集使用 clusterProfiler、enrichplot、ggplot2、GO.db 和物种注释包。新环境可从模块目录执行以下安装命令。

```r
dir.create("library", showWarnings = FALSE)
.libPaths(c("library", .libPaths()))
install.packages(c("venn","e1071","BiocManager","yaml","ggplot2"), lib=.libPaths()[1],
                 repos="https://cloud.r-project.org")
BiocManager::install(c("Mfuzz","Biobase","DESeq2","AnnotationDbi","org.Mm.eg.db",
                       "tximport","clusterProfiler","enrichplot","GO.db"),
                     lib=.libPaths()[1], ask=FALSE, update=FALSE)
capabilities(c("tcltk", "cairo", "png"))
```

在模块目录执行 `& $r --vanilla tests/check.R`，仅需 R 和 yaml。测试用临时样本和占位脚本验证配置解析、比较顺序、分步调度、路径和覆盖保护，不执行生物信息分析。

## 结果索引

| 文件（位于 paths.output 下） | 内容 |
| --- | --- |
| caries_vs_normal.csv、pulpitis_vs_normal.csv、pulpitis_vs_caries.csv | 各次完整注释结果，含 direction 和 passes_padj |
| deg_union.csv | 每个并集基因在三次比较的方向、倍数、原始 P 与 BH 校正 padj，NA 表示该统计量在该次结果中缺失 |
| venn6.pdf、venn3.pdf | 上下调分开的六集合韦恩图、忽略方向的三集合韦恩图。均有同名 PNG |
| venn6_regions.csv、venn3_regions.csv | 每个互斥区域的基因数。六位编码依次对应图中 A 至 F，1 表示属于该集合 |
| union_sample_tpm.csv | 并集基因在各独立样本的 TPM |
| mfuzz_heatmap.pdf、mfuzz_heatmap.png | 左图按隶属度着色，深线为中心。右图按基因 Z 分数着色，簇内按最大隶属度降序 |
| mfuzz_genes.csv、cluster_1.csv 至 cluster_K.csv | 图中行序、基因注释、分簇、各簇隶属度、三组 TPM 均值与 Z 分数 |
| cluster_centers.csv、mfuzz_fit.rds | 簇中心、原始簇编号、标准化 ExpressionSet 和 Mfuzz 模型 |
| enrich/go_cluster_*.csv、enrich/kegg_cluster_*.csv | 每簇的 GO 和 KEGG 富集表，编号与热图一致。每张表附柱状图和气泡图，各有 PNG 和 PDF |
| enrich_session.txt | 单独运行 `--enrich-only` 时记录的 R 和软件包版本 |
| summary.csv、contrast_summary.csv、session_info.txt | 所选显著性指标与阈值、padj 对照计数、模型参数、复现核对与 R 版本 |

旧分析结果已清理，`runs/` 初始为空。重新运行后，基因总数、并集和簇形状应以当次输出为准。
