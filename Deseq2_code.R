suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
  library(ggplot2)
  library(apeglm)
  library(pheatmap)
})

infile <- "Raw_Counts.txt"
outdir <- "DESEQ2_out"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

dt <- fread(infile, sep = "\t", header = TRUE, data.table = TRUE)


stopifnot("annotgroup" %in% names(dt))
sample_cols <- names(dt)[(match("annotgroup", names(dt)) + 1):ncol(dt)]
stopifnot(length(sample_cols) >= 2)

counts <- as.data.frame(dt[, ..sample_cols])
counts[] <- lapply(counts, function(x) as.integer(round(as.numeric(x))))
rownames(counts) <- make.unique(as.character(dt$Geneid))

anno_cols <- intersect(c("Geneid","name","symbol","full_name","description","annotgroup"), names(dt))
gene_anno <- as.data.frame(dt[, ..anno_cols])
gene_anno$Geneid <- make.unique(as.character(gene_anno$Geneid))
rownames(gene_anno) <- rownames(counts)

condition <- sub("_.*$", "", sample_cols)
coldata <- data.frame(
  sample = sample_cols,
  condition = factor(condition),
  row.names = sample_cols,
  stringsAsFactors = FALSE
)

counts <- counts[, rownames(coldata), drop = FALSE]

keep <- rowSums(counts) > 0
counts_f <- counts[keep, , drop = FALSE]
gene_anno_f <- gene_anno[keep, , drop = FALSE]


dds <- DESeqDataSetFromMatrix(
  countData = counts_f,
  colData = coldata,
  design = ~ condition
)

dds <- dds[rowSums(counts(dds)) >= 10, ]
dds <- DESeq(dds)

saveRDS(dds, file = file.path(outdir, "dds.rds"))

# Normalized counts
norm_counts <- counts(dds, normalized = TRUE)
fwrite(
  data.table(Geneid = rownames(norm_counts), gene_anno_f[rownames(norm_counts), , drop = FALSE], norm_counts),
  file = file.path(outdir, "normalized_counts.tsv"),
  sep = "\t"
)

# VST and PCA
vsd <- vst(dds, blind = FALSE)
saveRDS(vsd, file = file.path(outdir, "vsd.rds"))

pca_df <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
percentVar <- round(100 * attr(pca_df, "percentVar"))
p_pca <- ggplot(pca_df, aes(PC1, PC2, color = condition, label = name)) +
  geom_point(size = 3) +
  xlab(paste0("PC1: ", percentVar[1], "%")) +
  ylab(paste0("PC2: ", percentVar[2], "%")) +
  theme_bw()
ggsave(file.path(outdir, "PCA.png"), p_pca, width = 7, height = 5, dpi = 300)

# Sample distance heatmap
sample_dists <- dist(t(assay(vsd)))
sample_dist_mat <- as.matrix(sample_dists)
rownames(sample_dist_mat) <- colnames(sample_dist_mat) <- colnames(vsd)
png(file.path(outdir, "sample_distance_heatmap.png"), width = 1400, height = 1200, res = 200)
pheatmap(sample_dist_mat, annotation_col = coldata, fontsize = 10)
dev.off()


write_de_results <- function(dds_obj, contrast_vec, prefix, gene_anno_tbl) {
  
  res <- results(dds_obj, contrast = contrast_vec, alpha = 0.05)
  res <- res[rownames(dds_obj), ]
  
  rn <- resultsNames(dds_obj)
  v <- contrast_vec[1]; a <- contrast_vec[2]; b <- contrast_vec[3]
  
  coef_name <- paste0(v, "_", a, "_vs_", b)
  
  if (!(coef_name %in% rn)) {

    res_shr <- res
  } else {
    res_shr <- lfcShrink(dds_obj, coef = coef_name, type = "apeglm")
  }
  
  gene_anno_tbl <- gene_anno_tbl[rownames(dds_obj), , drop = FALSE]
  
  out_res <- data.table(Geneid = rownames(res), gene_anno_tbl, as.data.frame(res))
  out_res_shr <- data.table(Geneid = rownames(res_shr), gene_anno_tbl, as.data.frame(res_shr))
  
  setnames(out_res, make.unique(names(out_res)))
  setnames(out_res_shr, make.unique(names(out_res_shr)))
  
  fwrite(out_res, file = file.path(outdir, paste0(prefix, "_DESeq2_results.tsv")), sep = "\t")
  fwrite(out_res_shr, file = file.path(outdir, paste0(prefix, "_DESeq2_results_LFCshrink.tsv")), sep = "\t")
  
  png(file.path(outdir, paste0(prefix, "_MA.png")), width = 1200, height = 900, res = 200)
  plotMA(res_shr, main = prefix, ylim = c(-6, 6))
  dev.off()
  
  vv <- out_res_shr
  vv[, neglog10padj := -log10(padj)]
  vv[, sig := ifelse(!is.na(padj) & padj < 0.05 & abs(log2FoldChange) >= 1, "sig", "ns")]
  vv <- vv[is.finite(neglog10padj)]
  
  p_volc <- ggplot(vv, aes(log2FoldChange, neglog10padj, color = sig)) +
    geom_point(size = 1.2, alpha = 0.8) +
    theme_bw() +
    labs(title = prefix, x = "log2FC", y = "-log10(padj)")
  
  ggsave(file.path(outdir, paste0(prefix, "_volcano.png")), p_volc, width = 7, height = 5, dpi = 300)
  
  invisible(list(res = res, res_shr = res_shr, coef = ifelse(coef_name %in% rn, coef_name, NA)))
}




conds <- levels(coldata$condition)
writeLines(paste("Conditions detected:", paste(conds, collapse = ", ")))

contrasts_to_run <- list()

if (all(c("liv","control") %in% conds)) contrasts_to_run[["liv_vs_control"]] <- c("condition", "liv", "control")
if (all(c("tbe","control") %in% conds)) contrasts_to_run[["tbe_vs_control"]] <- c("condition", "tbe", "control")
if (all(c("tbe","liv") %in% conds)) contrasts_to_run[["tbe_vs_liv"]] <- c("condition", "tbe", "liv")

# If none matched, run all pairwise contrasts
if (length(contrasts_to_run) == 0 && length(conds) >= 2) {
  for (i in seq_len(length(conds) - 1)) {
    for (j in (i + 1):length(conds)) {
      nm <- paste0(conds[j], "_vs_", conds[i])
      contrasts_to_run[[nm]] <- c("condition", conds[j], conds[i])
    }
  }
}

# Run contrasts
for (nm in names(contrasts_to_run)) {
  cv <- contrasts_to_run[[nm]]
  writeLines(paste("Running contrast:", nm, "=>", paste(cv, collapse = " ")))
  write_de_results(dds, cv, nm, gene_anno_f[rownames(dds), , drop = FALSE])
}

# Top variable genes heatmap (VST)
top_n <- 500
rv <- rowVars(assay(vsd))
top_genes <- head(order(rv, decreasing = TRUE), top_n)
mat <- assay(vsd)[top_genes, ]
mat <- mat - rowMeans(mat)

ann_col <- coldata
png(file.path(outdir, paste0("heatmap_top", top_n, "_vst.png")), width = 1600, height = 2000, res = 200)
pheatmap(mat, annotation_col = ann_col, show_rownames = FALSE, fontsize = 10)
dev.off()

# Session info
sink(file.path(outdir, "sessionInfo.txt"))
print(sessionInfo())
sink()

writeLines(paste("Done. Outputs in:", normalizePath(outdir)))
