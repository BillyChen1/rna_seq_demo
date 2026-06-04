#  提取GTF文件
library(GenomicFeatures)
library(rtracklayer)
library(GenomicRanges)
library(BSgenome)
library(BSgenome.Hsapiens.UCSC.hg38)
library(dplyr)

# 读取gtf文件
gtf <- rtracklayer::import("data/gencode.vM36.annotation.gtf")
gtf_df <- as.data.frame(gtf)