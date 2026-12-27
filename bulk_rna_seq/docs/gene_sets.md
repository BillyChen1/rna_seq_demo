# GSEA 基因集输入说明

`05_gsea.R` 使用 Entrez ID 作为统一命名空间，默认从本机小鼠注释包
`org.Mm.eg.db` 构建 GO 基因集。基因集来源在模块根目录 `config.yml` 的
`gsea.gene_sets` 中切换。

## 1. 本机 GO 注释（默认）

设置 `source: "go"`，无需联网。

- `ontology` 可选 `BP`、`MF` 或 `CC`。
- `term_ids: []` 表示分析该本体下的全部 GO term。
- 只分析一条 GO 通路时，填写标准 GO ID，例如 `term_ids: ["GO:0006954"]`。
- GO ID 可以从当前运行目录的 `enrich/go_up.csv` 或
  `enrich/go_down.csv` 的 `ID` 列获取，并用同一行的
  `Description`、`ONTOLOGY` 核对名称和本体。

该入口通过 `org.Mm.eg.db` 的 `GOALL` 和 `ONTOLOGYALL` 注释，将 GO term
映射到小鼠 Entrez ID；`GOALL` 包含向上传播的父 term，适合常规 GO GSEA。
`GO.db` 只提供 GO ID、名称和本体，不提供小鼠基因成员，因此物种注释仍来自
OrgDb。

## 2. 自定义 GMT

设置 `source: "gmt"` 并在 `gsea.gene_sets.gmt.file` 中填写文件路径（相对
`config.yml` 所在目录解析）。GMT 每行是一条基因集，列为：

1. 基因集 ID；
2. 描述（可为空）；
3. 一个或多个小鼠 Entrez ID，以制表符分隔。

示例结构（仅示意）：

```text
GO:0006954	inflammatory response	12345	67890
CUSTOM_IMMUNE	custom Entrez gene set	12345	24680
```

GMT 中的 ID 必须与排序表使用同一命名空间，即小鼠 Entrez ID。

## 3. MSigDB / msigdbr

设置 `source: "msigdbr"`，脚本会读取 `ncbi_gene`（Entrez ID）列。默认配置
使用小鼠原生 MSigDB 的 Hallmark 集合。其他集合可参考本机
`msigdbr::msigdbr_collections(db_species = "MM")` 的返回值填写
`collection`、`subcollection`。

当前安装的 msigdbr 会在首次使用时联网下载基因集数据；若网络不可用，可先
取得 GMT，再通过上面的 `gmt` 入口离线分析。
