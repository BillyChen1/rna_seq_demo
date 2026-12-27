# Bulk RNA-seq 独立模块

`bulk_rna_seq/` 可以单独复制、配置和运行。默认输入、配置、脚本和运行输出
都在本目录内，不依赖项目根目录中的任何旧流程目录。

默认分析为 **caries 相对 normal**，沿用原流程的 DESeq2、VST/TPM 热图、
GO/KEGG 富集、preranked GSEA 和通路绘图逻辑。模块内的 `config.yml` 是唯一
唯一配置来源。旧版根目录流程及其历史分析结果已清理。

## 目录

```text
bulk_rna_seq/
  config.yml
  run_all.R                统一入口：串行执行 00 -> 05
  module.R                 配置校验、输入解析、输出路径与绘图辅助
  00_QualityCtr.R          Salmon 汇总、低表达过滤与 QC
  01_Desseq2.R             差异分析、VST 与注释
  02_volcano.R             火山图与 MD 图
  03_heatmap.R             差异基因与候选基因热图
  04_enrich.R              上/下调基因的 KEGG、GO 富集
  05_gsea.R                preranked GSEA
  input/
    samples.csv            本机样本与分组表（Git 忽略）
    samples.example.csv    最小样本表格式示例
    quant/.gitkeep         Git 仅跟踪该占位文件
    tx2gene.csv            转录本到基因映射（纳入 Git）
    tx2gene_grch38.csv     人类 GRCh38 转录本映射（纳入 Git）
  library/                 可选的模块专用 R 包库
  runs/                    运行输出；首次默认生成 runs/default/
  tests/check.R            离线接口与调度测试
```

模块内包含 Salmon 定量、转录本映射和默认配置。`input/` 下仅 Git 管理
`samples.example.csv`、`tx2gene.csv`、`tx2gene_grch38.csv` 和
`quant/.gitkeep`；实际样本表（如 `samples.csv`、`samples.human.csv`）及
定量文件均被忽略。`library/` 和 `runs/` 也被忽略。迁移到其他机器时需另行
提供本地样本表、定量文件，或修改配置指向所需位置。

## 先做只读检查

本机 R 位于 `D:\APP_lab\R-4.5.0\bin\Rscript.exe`。在任意目录均可运行：

```powershell
$r = 'D:\APP_lab\R-4.5.0\bin\Rscript.exe'
& $r --vanilla D:\bioInfo\rna_seq_demo\bulk_rna_seq\run_all.R --check
```

在 `bulk_rna_seq/` 目录中可简写为 `& $r --vanilla run_all.R --check`。
检查会读取配置、样本表、所选样本的 Salmon 表头与 MD5、转录本映射表，并
显示项目、输出位置、比较方向和样本顺序。它不执行分析、不联网、不创建输出
目录，也不检查所有分析包是否安装或转录本覆盖率。

离线接口测试只需 R 和 `yaml`，不会读取真实定量或运行分析：

```powershell
& $r --vanilla tests/check.R
```

## 独立配置

入口默认读取自身旁边的 [config.yml](config.yml)。也可复制一份用于另一个
项目，用 `--config FILE` 指定。`FILE` 相对于启动目录；配置文件中的相对路径
相对于**该配置文件所在目录**。Windows 绝对路径建议写作 `D:/data/...`。

| 配置 | 作用 |
| --- | --- |
| `project` | 本次分析标签，仅用于运行提示；输出位置由 `paths.output` 单独决定 |
| `paths.samples` | 样本表，必需列为 `sample,group`，可选 `file` 列 |
| `paths.quant_dir` | 默认定量位置 `<quant_dir>/<sample>/quant.sf` |
| `paths.tx2gene` | 转录本映射表，前两列为转录本 ID 和基因 ID |
| `paths.output` | 结果根目录；其下按 `qc`、`deseq2` 等阶段分目录 |
| `groups.control_desc`、`groups.treat_desc` | 样本表中对照组和处理组的 `group` 值；差异方向为处理组相对对照组 |
| `thresholds` | QC 低表达过滤和差异基因筛选阈值；`log2FC` 填原始倍数 |
| `species` | DE 注释和富集共用的 OrgDb，以及 KEGG 物种代码 |
| `enrichment` | GO、KEGG 的 P/q 阈值，以及 KEGG 请求使用的可选代理 |
| `gsea` | 排序字段、重复 Entrez 合并方法、基因集来源及 GSEA 参数 |
| `plotting` | 热图色阶数量、候选基因数、富集图条目数和火山图坐标范围 |

`input/samples.example.csv` 给出最小可复制模板；复制为本地样本表（例如
`input/samples.csv`）后替换 `sample` 和 `group`，使两个 `group` 值分别匹配
配置中的 `control_desc` 与 `treat_desc`。本地样本表不会被 Git 跟踪。

样本表每个样本一行，样本 ID 必须唯一；只读取 `group` 等于
`control_desc` 或 `treat_desc` 的行，并保持表中行序。默认 `file` 为空时读取
`paths.quant_dir/<sample>/quant.sf`；非空值可为绝对路径，或相对于样本表所在
目录的路径。例如：

```csv
sample,group,file
Hnormal-1,normal,
Hnormal-2,normal,other/Hnormal-2/quant.sf
```

处理组和对照组至少都要有 `thresholds.min_replicates` 个样本。
`groups.control`、`groups.treat` 是 DESeq2 的内部组标签，保持 `control`、
`treat` 即可。

### 切换另外两个比较

模块已带齐 9 个样本。切换比较时复制 `config.yml` 为一个新配置文件，并至少
修改下面三处；推荐同时改 `project` 和 `paths.output`，避免复用同一运行目录。

```yaml
# pulpitis_vs_normal
project: "pulpitis_vs_normal"
paths:
  output: "runs/pulpitis_vs_normal"
groups:
  control_desc: "normal"
  treat_desc: "pulpitis"
```

```yaml
# pulpitis_vs_caries
project: "pulpitis_vs_caries"
paths:
  output: "runs/pulpitis_vs_caries"
groups:
  control_desc: "caries"
  treat_desc: "pulpitis"
```

`gsea.gene_sets.source` 为 `gmt` 时，`gsea.gene_sets.gmt.file` 也按配置目录
解析。各基因集来源的输入格式见 [GSEA 基因集说明](docs/gene_sets.md)。
`enrichment.proxy_retry` 设为 `null` 可在不经过本机代理的环境关闭代理。

## 运行与保护已有结果

在模块目录运行完整流程：

```powershell
& $r --vanilla run_all.R
```

完整流程让每一步在独立 R 进程中执行，遇到失败立即停止，并将日志写到
`<paths.output>/logs/run_<时间>/`。六个阶段都成功后，输出位于
`<paths.output>/{qc,deseq2,volcano,heatmap,enrich,gsea}/`。

`run_all.R` 在 `paths.output` 已存在且非空时会拒绝覆盖。重复分析、换参数或
失败后重试时，请新建输出目录或复制配置并修改 `paths.output`。需要单独重跑
某一阶段时可直接运行对应脚本，所有阶段脚本都接受 `--config FILE`：

```powershell
& $r --vanilla 04_enrich.R --config other.yml
```

分阶段直接运行会写入该配置的对应阶段目录；请先确认依赖的前序文件已存在，
并自行保留需要的历史结果。

在 RStudio 中可用下列方式只读检查，或把参数改为完整运行：

```r
local({
  bulk_args <- c("--check")
  source("run_all.R", local = TRUE)
})
```

## 输出索引

| 目录（位于 `paths.output` 下） | 主要内容 |
| --- | --- |
| `qc/` | `counts.Rdata`（含 counts、TPM、过滤矩阵、metadata、group_list、txi）、表达分布、样本距离、聚类、PCA、Top 500 热图和相关热图，均导出 PNG/PDF |
| `deseq2/` | `exprSet_vst.Rdata`、`deseq2_pca.png/.pdf`、`DEseq2_final_diffRes.Rdata/.csv` |
| `volcano/` | `volcano_basic`、`volcano_enhanced`、`volcano_md` 的 PNG/PDF |
| `heatmap/` | 全部显著基因、上下调各前 N 个基因的 VST 热图，以及候选基因 TPM 热图，均导出 PNG/PDF |
| `enrich/` | `go_up/down.csv`、`kegg_up/down.csv` 及对应柱状图、气泡图 PNG/PDF |
| `gsea/` | Entrez 排序、完整与显著 GSEA 表、`gsea_results.Rdata`、总览图、单通路富集图及会话信息 |
| `logs/` | 仅完整入口生成的六阶段运行日志 |

## GSEA 单通路绘图

单通路 GSEA 绘图已拆成项目根目录下的独立脚本
[`plot/plot_gsea_pathway.R`](../plot/plot_gsea_pathway.R)。它直接接收 GO ID
以及差异分析 `.rds` 或 `.csv`，不读取本模块的配置、函数或 GSEA 缓存。输入
列要求、参数和示例见 [绘图说明](../plot/README.md)。

## 分析口径与依赖

各步骤保持原 bulk 流程口径：Salmon 经 tximport 汇总；QC 保留 count 高于
`low_expression` 的样本数达到 `min_replicates` 的基因；DESeq2 设计为
`~group`，保留总计数大于等于 `1.5 × 样本数` 的基因；按 `log2FC` 与
`pvalue` 划分上下调；GO 使用全部本体，KEGG 使用配置物种；GSEA 默认用
Wald `stat` 对 Entrez ID 排序并从本机 OrgDb 构建 GO 基因集。默认阈值与历史
配置一致。

入口会优先加载模块内 `library/`。所需分析包包括 tximport、DESeq2、
AnnotationDbi、org.Mm.eg.db、ggplot2、ggrepel、pheatmap、FactoMineR、
factoextra、clusterProfiler、fgsea、GO.db、yaml 等。可在期望的 R 库中安装
这些包；完整项目的依赖清单见根目录 `install_packages.R`，但本模块运行时不
读取该文件。

旧版根目录历史结果已清理，`runs/` 初始为空。首次完整运行时结果写入
`runs/default/`；之后重跑请在新输出目录中进行。
