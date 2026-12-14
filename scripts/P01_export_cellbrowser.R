## P01: 最終Seuratオブジェクトから UCSC Cell Browser 用の入力ファイルを書き出す
## usage: Rscript P01_export_cellbrowser.R <ol_pituitary_multiome_final.rds> <portal/cb_input> <portal/config/celltypes.tsv>
## 出力: cb_input/{rna,atac,motif}/（行列, メタデータ, UMAP 座標）, cb_input/peak_gene_links.tsv,
##       cb_input/macs3_peaks.bed, cb_input/cell_celltype.tsv
## マーカー表は論文・Zenodo と同じものを使う（P03 で zenodo_upload の表から作る）ので、ここでは計算しない。
## 細胞型の順番・グループ・色は論文の図（18_fig2.R など）と同じ config/celltypes.tsv に従う。
suppressPackageStartupMessages({
  library(Seurat); library(Signac); library(Matrix); library(data.table)
})
args <- commandArgs(trailingOnly = TRUE)
RDS <- args[1]; OUT <- args[2]; CT <- fread(args[3])
so <- readRDS(RDS)
cells <- colnames(so)
stopifnot(setequal(CT$celltype, levels(so$celltype)))

wmtx <- function(m, dir, prefix, rownames_out) {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  m <- as(m, "CsparseMatrix")
  f <- file.path(dir, paste0(prefix, ".mtx"))
  writeMM(m, f); system(paste("gzip -f", f))
  fwrite(data.table(rownames_out, rownames_out), file.path(dir, "features.tsv.gz"), sep = "\t", col.names = FALSE)
  fwrite(data.table(colnames(m)), file.path(dir, "barcodes.tsv.gz"), col.names = FALSE)
}

## ---- メタデータ（3データセット共通）----
md <- so@meta.data
ct <- as.character(md$celltype)
meta <- data.table(
  cellId                  = cells,
  cell_type               = ct,
  group                   = CT$group[match(ct, CT$celltype)],
  WNN_cluster_res1        = as.character(md$wsnn_res.1),
  Siddique2021_label      = as.character(md$henkel2021_pred),     # 列名 henkel2021_* は Siddique et al. 2021 (GSE162787)
  Siddique2021_score      = round(md$henkel2021_score, 3),
  RNA_UMI                 = md$nCount_RNA,
  RNA_genes               = md$nFeature_RNA,
  ATAC_fragments_in_peaks = md$nCount_peaks,
  TSS_enrichment          = round(md$TSS.enrichment, 3),
  nucleosome_signal       = round(md$nucleosome_signal, 3),
  FRiP                    = round(md$FRiP_macs3, 3),
  WNN_RNA_weight          = round(md$SCT.weight, 3)
)
for (d in c("rna", "atac", "motif")) {
  dd <- file.path(OUT, d); dir.create(dd, showWarnings = FALSE, recursive = TRUE)
  fwrite(meta, file.path(dd, "meta.tsv"), sep = "\t")
  writeLines(CT$celltype, file.path(dd, "celltype_order.txt"))
  writeLines(unique(CT$group), file.path(dd, "group_order.txt"))
  for (r in c("umap.wnn", "umap.rna", "umap.atac")) {
    e <- Embeddings(so, r)[cells, 1:2]
    fwrite(data.table(cellId = cells, x = round(e[, 1], 4), y = round(e[, 2], 4)),
           file.path(dd, paste0(gsub("\\.", "_", r), ".coords.tsv")), sep = "\t")
  }
}

## ---- RNA: SoupX 補正カウントを log 正規化（CP10k, log1p）----
DefaultAssay(so) <- "RNAsoup"
so <- NormalizeData(so, assay = "RNAsoup", normalization.method = "LogNormalize", scale.factor = 1e4, verbose = FALSE)
m <- LayerData(so, assay = "RNAsoup", layer = "data")[, cells]
m <- m[Matrix::rowSums(m > 0) >= 3, ]                    # 3細胞以上で検出される遺伝子
wmtx(round(m, 3), file.path(OUT, "rna"), "matrix", rownames(m))

## ---- ATAC: MACS3 ピーク × 細胞のカウント ----
pk <- LayerData(so, assay = "peaks", layer = "counts")[, cells]
pn <- sub("-", ":", rownames(pk))                         # chr1-100-200 -> chr1:100-200
wmtx(pk, file.path(OUT, "atac"), "matrix", pn)

## ---- chromVAR モチーフ活性（z-score）----
cv <- as.matrix(LayerData(so, assay = "chromvar", layer = "data")[, cells])
fwrite(data.table(gene = rownames(cv), round(cv, 3)), file.path(OUT, "motif", "exprMatrix.tsv.gz"), sep = "\t")

## ---- peak–gene link（最終オブジェクトの Links。gb.2/gb.3 の座標は修正済み）----
lk <- as.data.table(as.data.frame(Links(so[["peaks"]])))
fwrite(lk, file.path(OUT, "peak_gene_links.tsv"), sep = "\t")
gr <- granges(so[["peaks"]])
fwrite(data.table(as.character(GenomicRanges::seqnames(gr)), GenomicRanges::start(gr) - 1L, GenomicRanges::end(gr), pn),
       file.path(OUT, "macs3_peaks.bed"), sep = "\t", col.names = FALSE)
fwrite(data.table(barcode = cells, cell_type = ct), file.path(OUT, "cell_celltype.tsv"), sep = "\t")
cat("done\n")
