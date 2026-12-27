# 独立 GO GSEA 单通路绘图

[plot_gsea_pathway.R](plot_gsea_pathway.R) 是一个独立脚本。它直接读取一份
差异分析表和一个标准 GO term ID，在脚本内完成 Entrez 排序、GO 基因集提取、
单通路 preranked GSEA，并同时输出 PDF 和 300 dpi PNG。

脚本不加载 `bulk_rna_seq/` 的配置或函数，也不读取 `gsea_results.Rdata`；
不依赖 `mfuzz/` 或任何模块的运行缓存。绘制布局、配色、坐标和富集曲线算法
沿用原 `plot_gsea_pathway.R`。

## 输入

差异分析表支持：

- `.rds`：`readRDS()` 返回 `data.frame`，或包含 `diff_res` / 唯一一个
  `data.frame` 的列表。
- `.csv`：UTF-8 表格，例如 `bulk_rna_seq` 的
  `DEseq2_final_diffRes.csv`。
- 兼容旧 `.Rdata` / `.rda`，其中包含 `diff_res` 或唯一一个 `data.frame`。

默认自动识别以下列名：

| 用途 | 默认列名 | 可用参数覆盖 |
| --- | --- | --- |
| Entrez 基因 ID | `entrez`，其次 `ENTREZID`、`EntrezID`、`entrez_id` | `--gene-col NAME` |
| 排序统计量 | `stat`，其次 `wald_stat`、`waldStat`、`WaldStat` | `--stat-col NAME` |

同一 Entrez ID 有多行时默认保留绝对值最大的统计量，与原 GSEA 流程一致。
非有限统计量或空 Entrez ID 会被排除；排序统计量的正负方向决定通路富集在
排序高端还是低端。

GO 基因集从本机 OrgDb 的 `GOALL` 注释读取，自动包含子 term 并取与排序
Entrez 集的交集。默认物种为小鼠 `org.Mm.eg.db`，可用 `--orgdb PACKAGE`
切换其他已安装且支持 `GOALL` 的注释包。`--go-id` 必须是标准 GO ID，如
`GO:0002250`。

## 运行

在项目根目录执行：

```powershell
$r = 'D:\APP_lab\R-4.5.0\bin\Rscript.exe'

& $r --vanilla plot/plot_gsea_pathway.R `
  --go-id GO:0002250 `
  --deg bulk_rna_seq/runs/pulpitis_vs_caries/deseq2/DEseq2_final_diffRes.csv
```

默认在脚本旁生成：

- `plot/output/gsea_GO_0002250.pdf`
- `plot/output/gsea_GO_0002250.png`

可指定输出路径，PNG 默认与 PDF 同名；也可用 `--output-png` 单独指定：

```powershell
& $r --vanilla plot/plot_gsea_pathway.R `
  --go-id GO:0002250 `
  --deg D:/data/de_results.rds `
  --output D:/figures/adaptive_immune_response.pdf

& $r --vanilla plot/plot_gsea_pathway.R --help
```

`--pathway` 是 `--go-id` 的别名，`--deg-file` 是 `--deg` 的别名。

## 主要参数

| 参数 | 默认值 | 作用 |
| --- | --- | --- |
| `--orgdb` | `org.Mm.eg.db` | 本地物种注释包 |
| `--gene-col`、`--stat-col` | 自动识别 | Entrez 和排序统计量列名 |
| `--duplicate-policy` | `max_abs` | 重复 Entrez 合并：`max_abs`、`mean` 或 `median` |
| `--min-size`、`--max-size` | `15`、`500` | GO 基因集与排序集交集大小范围 |
| `--gsea-param` | `1` | 命中基因权重指数 |
| `--eps` | `0` | fgsea 自适应 P 值估计边界 |
| `--n-perm-simple` | `1000` | 初始置换次数 |
| `--seed` | `2026` | 随机种子 |
| `--width`、`--height` | `7.5`、`4.7` | 图幅英尺寸 |
| `--bins` | `90` | 排序统计量色带分组数 |
| `--title` | 自动 | `GO<ONTOLOGY>:<Description>`，可覆盖 |

统计设置与原流程一致：`fgsea(..., scoreType = "std", nproc = 1)`，再按
自定义算法计算展示用 running ES。图的标题、NOM p-val、NES、命中条带、排序
统计量色带和坐标轴布局保持不变。

单独计算一条通路时，fgsea 的随机归一化集合不同于批量运行全部 GO term，
因此 `NES` 和置换 `P` 值可能与 `05_gsea.R` 的批量结果略有差异；曲线和
`ES` 由当前差异表与 GO 基因集确定。需要与批量结果完全一致时，应比较同一次
批量运行的结果。

## 依赖

需要 R 包：`fgsea`、`AnnotationDbi`、`GO.db`、`ragg` 及所选 OrgDb，例如
`org.Mm.eg.db`。PDF 设备使用 R 自带 `cairo_pdf`，不支持时回退到 `pdf`。
脚本不需要 `yaml` 或 `bulk_rna_seq/module.R`。
