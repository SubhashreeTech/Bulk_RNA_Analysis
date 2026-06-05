# ==============================
# 0. Libraries
# ==============================
library(edgeR)
library(dplyr)
library(ggplot2)
library(pheatmap)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(matrixStats)
library(ggrepel)

# ==============================
# 1. Load data
# ==============================
counts <- read.table("Gene_Counts.txt", header=TRUE, sep="\t", check.names=FALSE)
meta <- read.csv("metadata.csv")

# ==============================
# 2. Prepare count matrix
# ==============================
rownames(counts) <- counts$Geneid
counts <- counts[, -1]

colnames(counts) <- gsub("GT$", "G", colnames(counts))

counts <- counts[, meta$sample_id]
meta <- meta[match(colnames(counts), meta$sample_id), ]

stopifnot(all(colnames(counts) == meta$sample_id))

# ==============================
# 3. Clean Ensembl IDs
# ==============================
rownames(counts) <- trimws(rownames(counts))
rownames(counts) <- sub("\\..*", "", rownames(counts))

# ==============================
# 4. Ensembl → Gene Symbol
# ==============================
gene_symbols <- mapIds(org.Hs.eg.db,
                       keys = rownames(counts),
                       column = "SYMBOL",
                       keytype = "ENSEMBL",
                       multiVals = "first")

counts$symbol <- gene_symbols
counts <- counts[!is.na(counts$symbol), ]
counts <- counts[!duplicated(counts$symbol), ]

rownames(counts) <- counts$symbol
counts <- counts[, !(colnames(counts) %in% "symbol")]

run_edger <- function(counts, meta, group_name){
  
  message("\nProcessing edgeR: ", group_name)
  outdir <- paste0(group_name, "_edgeR")
  dir.create(outdir, showWarnings = FALSE)
  
  # ==========================
  # Subset
  # ==========================
  meta_sub <- meta[meta$group == group_name, ]
  counts_sub <- counts[, meta_sub$sample_id, drop=FALSE]
  
  group <- factor(meta_sub$condition)
  
  # ==========================
  # edgeR pipeline
  # ==========================
  dge <- DGEList(counts=counts_sub, group=group)
  
  keep <- filterByExpr(dge)
  dge <- dge[keep,, keep.lib.sizes=FALSE]
  
  dge <- calcNormFactors(dge)
  
  # ==========================
  # SAVE NORMALIZED COUNTS
  # ==========================
  norm_counts <- cpm(dge, normalized.lib.sizes=TRUE)
  write.csv(norm_counts,
            file.path(outdir, paste0(group_name, "_normalized_CPM.csv")))
  
  logCPM <- cpm(dge, log=TRUE)
  write.csv(logCPM,
            file.path(outdir, paste0(group_name, "_logCPM.csv")))
  
  # ==========================
  # Model
  # ==========================
  design <- model.matrix(~group)
  dge <- estimateDisp(dge, design)
  
  fit <- glmQLFit(dge, design)
  qlf <- glmQLFTest(fit, coef=2)
  
  res <- topTags(qlf, n=Inf)$table
  res$gene <- rownames(res)
  
  # ==========================
  # DEG classification
  # ==========================
  res$Significant <- "No"
  res$Significant[res$PValue < 0.01 & res$logFC > 1] <- "Up"
  res$Significant[res$PValue < 0.01 & res$logFC < -1] <- "Down"
  
  res$Significant <- factor(res$Significant, levels=c("Up","Down","No"))
  
  conds <- levels(group)
  prefix <- paste0(group_name, "_", conds[2], "_vs_", conds[1])
  
  # ==========================
  # SAVE RESULTS
  # ==========================
  write.csv(res, file.path(outdir, paste0(prefix,"_ALL.csv")), row.names=FALSE)
  write.csv(res[res$Significant=="Up",], file.path(outdir, paste0(prefix,"_UP.csv")), row.names=FALSE)
  write.csv(res[res$Significant=="Down",], file.path(outdir, paste0(prefix,"_DOWN.csv")), row.names=FALSE)
  
  # ==========================
  # VOLCANO (FINAL FIXED)
  # ==========================
  # ==========================
  # VOLCANO (FINAL CLEAN)
  # ==========================
  res$logP <- -log10(res$PValue)
  
  top_labels <- res %>%
    dplyr::filter(Significant != "No") %>%
    dplyr::arrange(PValue) %>%
    head(10)
  
  # gene counts
  up_n <- sum(res$Significant == "Up")
  down_n <- sum(res$Significant == "Down")
  
  p_vol <- ggplot(res, aes(logFC, logP, color=Significant)) +
    geom_point(alpha=0.6) +
    
    geom_text_repel(data=top_labels,
                    aes(label=gene),
                    size=3,
                    fontface="italic") +
    
    scale_color_manual(
      values=c("Up"="red","Down"="blue","No"="grey"),
      labels=c(
        paste0("Up (", up_n, ")"),
        paste0("Down (", down_n, ")"),
        "NS"
      )
    ) +
    
    guides(color = guide_legend(
      override.aes = list(size=5, alpha=1)
    )) +
    
    theme_classic() +
    theme(
      legend.position = "right",   # ✅ OUTSIDE RIGHT
      legend.title = element_blank(),
      legend.text = element_text(size=11),
      plot.title = element_text(hjust=0.5, face="bold")
    ) +
    
    ggtitle(prefix)
  
  ggsave(file.path(outdir, paste0(prefix,"_volcano.png")),
         p_vol, width=7, height=8, dpi=600)
  
  # ==========================
  # PCA
  # ==========================
  pca <- prcomp(t(logCPM))
  pcaData <- data.frame(pca$x, condition=group)
  
  p_pca <- ggplot(pcaData, aes(PC1, PC2, color=condition, label=rownames(pcaData))) +
    geom_point(size=4) +
    geom_text_repel(size=3) +
    theme_classic() +
    ggtitle(prefix)
  
  ggsave(file.path(outdir, paste0(prefix,"_PCA.png")),
         p_pca, width=6, height=5, dpi=600)
  
  # ==========================
  # PERFECT HEATMAP (FIXED LAYOUT)
  # ==========================
  # ==========================
  # SIMPLE PROPER HEATMAP
  # ==========================
  
  # choose top 30 genes ONLY (important)
  top_genes <- head(order(matrixStats::rowVars(logCPM), decreasing=TRUE), 50)
  
  mat <- logCPM[top_genes, ]
  
  # annotation
  annotation <- data.frame(condition = group)
  rownames(annotation) <- colnames(mat)
  
  # SAVE PROPERLY (IMPORTANT)
  png(file.path(outdir, paste0(prefix, "_heatmap.png")),
      width = 6, height = 5, units = "in", res = 600)
  
  pheatmap(
    mat,
    scale = "row",   # ✅ THIS IS KEY (from tutorial)
    
    annotation_col = annotation,
    
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    
    show_rownames = TRUE,
    show_colnames = TRUE,
    
    fontsize = 10,
    
    cellheight = 12,   # ✅ prevents zoom effect
    cellwidth = 20,    # ✅ spreads samples properly
    
    color = colorRampPalette(c("navy", "white", "red"))(50),
    
    main = "Top variable genes"
  )
  
  dev.off()
  # ==========================
  # SUMMARY
  # ==========================
  cat("\n", prefix, "\n")
  cat("Up:", sum(res$Significant=="Up"), "\n")
  cat("Down:", sum(res$Significant=="Down"), "\n")
  
  return(res)
}


# ==============================
# RUN ALL GROUPS
# ==============================
for(g in unique(meta$group)){
  run_edger(counts, meta, g)
}







###########################################
library(clusterProfiler)
library(msigdbr)
run_pathway <- function(res, group_name){
  
  message("\nRunning pathway: ", group_name)
  
  dir.create("Pathway", showWarnings = FALSE)
  outdir <- file.path("Pathway", group_name)
  dir.create(outdir, showWarnings = FALSE)
  
  # ==========================
  # FILTER GENES
  # ==========================
  sig_genes <- res$gene[res$PValue < 0.05]
  
  entrez <- mapIds(org.Hs.eg.db,
                   keys = sig_genes,
                   column = "ENTREZID",
                   keytype = "SYMBOL",
                   multiVals = "first")
  
  entrez <- na.omit(entrez)
  
  # ==========================
  # KEGG
  # ==========================
  if(length(entrez) > 10){
    
    kegg <- enrichKEGG(gene = entrez, organism = "hsa")
    
    if(!is.null(kegg) && nrow(kegg@result) > 0){
      
      write.csv(kegg@result,
                file.path(outdir, paste0(group_name, "_KEGG.csv")),
                row.names=FALSE)
      
      p <- dotplot(kegg, showCategory=12) +
        ggtitle(paste0(group_name," KEGG")) +
        theme(
          axis.text.y = element_text(size=10),
          plot.title = element_text(hjust=0.5, face="bold")
        )
      
      ggsave(file.path(outdir, paste0(group_name, "_KEGG.png")),
             plot=p, width=8, height=8, dpi=600)
    }
  }
  
  # ==========================
  # GO (BP + MF)
  # ==========================
  for(ont in c("BP","MF")){
    
    go <- enrichGO(
      gene = entrez,
      OrgDb = org.Hs.eg.db,
      ont = ont,
      readable = TRUE
    )
    
    if(!is.null(go) && nrow(go@result) > 0){
      
      write.csv(go@result,
                file.path(outdir, paste0(group_name, "_GO_", ont, ".csv")),
                row.names=FALSE)
      
      p <- dotplot(go, showCategory=12) +
        ggtitle(paste0(group_name," GO-", ont)) +
        theme(
          axis.text.y = element_text(size=10),
          plot.title = element_text(hjust=0.5, face="bold")
        )
      
      ggsave(file.path(outdir, paste0(group_name, "_GO_", ont, ".png")),
             plot=p, width=8, height=8, dpi=600)
    }
  }
  
  # ==========================
  # GSEA (MSigDB)
  # ==========================
  
  gene_list <- res$logFC
  names(gene_list) <- res$gene
  gene_list <- gene_list[!is.na(gene_list)]
  
  entrez_all <- mapIds(org.Hs.eg.db,
                       keys = names(gene_list),
                       column = "ENTREZID",
                       keytype = "SYMBOL",
                       multiVals = "first")
  
  valid <- !is.na(entrez_all)
  gene_list <- gene_list[valid]
  names(gene_list) <- entrez_all[valid]
  
  gene_list <- sort(gene_list, decreasing = TRUE)
  
  msig_sets <- list(
    H = msigdbr(species = "Homo sapiens", category = "H"),
    BP = msigdbr(species = "Homo sapiens", category = "C5", subcategory = "BP"),
    MF = msigdbr(species = "Homo sapiens", category = "C5", subcategory = "MF")
  )
  
  for(name in names(msig_sets)){
    
    m_df <- msig_sets[[name]]
    term2gene <- m_df[, c("gs_name","entrez_gene")]
    
    gsea <- tryCatch({
      GSEA(gene_list,
           TERM2GENE = term2gene,
           verbose = FALSE)
    }, error=function(e) NULL)
    
    if(!is.null(gsea) && nrow(gsea@result) > 0){
      
      write.csv(gsea@result,
                file.path(outdir, paste0(group_name, "_GSEA_", name, ".csv")),
                row.names=FALSE)
      
      p <- dotplot(gsea, showCategory=12) +
        ggtitle(paste0(group_name," GSEA-", name)) +
        theme(
          axis.text.y = element_text(size=10),
          plot.title = element_text(hjust=0.5, face="bold")
        )
      
      ggsave(file.path(outdir, paste0(group_name, "_GSEA_", name, ".png")),
             plot=p, width=8, height=8, dpi=600)
    }
  }
}

for(g in names(all_results)){
  run_pathway(all_results[[g]], g)
}