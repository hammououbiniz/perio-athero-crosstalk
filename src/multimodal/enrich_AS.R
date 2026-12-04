# enrich_AS.R : GO (BP) + KEGG sur les gènes robustes de GSE28829
#   setwd("C:/Users/Windows11/Documents/perio-athero-crosstalk")
#   source("src/multimodal/enrich_AS.R")
#
# Fond statistique (universe) = les 5000 gènes entrés dans WGCNA, pas tout le génome,
# pour ne pas gonfler l'enrichissement (les gènes très variables sont déjà biaisés).

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
})

run_enrich <- function(genes, universe, label, out = "results/AS") {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  genes    <- intersect(genes, universe)
  cat(sprintf("\n[%s] %d gènes (dans l'univers de %d)\n", label, length(genes), length(universe)))

  # ---- GO Biological Process
  ego <- enrichGO(gene = genes, universe = universe, OrgDb = org.Hs.eg.db,
                  keyType = "SYMBOL", ont = "BP", pAdjustMethod = "BH",
                  pvalueCutoff = 0.05, qvalueCutoff = 0.05)
  go_df <- as.data.frame(ego)
  write.csv(go_df, file.path(out, paste0("go_bp_", label, ".csv")), row.names = FALSE)
  cat(sprintf("  GO BP : %d termes enrichis (p.adjust < 0.05)\n", nrow(go_df)))
  if (nrow(go_df) > 0) {
    print(head(go_df[, c("Description", "Count", "p.adjust")], 10), row.names = FALSE)
    png(file.path(out, paste0("go_bp_dotplot_", label, ".png")), width = 1000, height = 700)
    print(dotplot(ego, showCategory = 15))
    dev.off()
  }

  # ---- KEGG (nécessite internet : requête sur le serveur KEGG)
  kegg_df <- tryCatch({
    g_ent <- bitr(genes,    fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
    u_ent <- bitr(universe, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
    ek <- enrichKEGG(gene = g_ent$ENTREZID, universe = u_ent$ENTREZID,
                     organism = "hsa", pvalueCutoff = 0.05)
    ek <- setReadable(ek, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
    as.data.frame(ek)
  }, error = function(e) {
    cat("  KEGG indisponible :", conditionMessage(e), "\n")
    NULL
  })
  if (!is.null(kegg_df)) {
    write.csv(kegg_df, file.path(out, paste0("kegg_", label, ".csv")), row.names = FALSE)
    cat(sprintf("  KEGG : %d voies enrichies (p.adjust < 0.05)\n", nrow(kegg_df)))
    if (nrow(kegg_df) > 0)
      print(head(kegg_df[, c("Description", "Count", "p.adjust")], 10), row.names = FALSE)
  }
  invisible(list(go = go_df, kegg = kegg_df))
}

robust   <- read.csv("results/AS/wgcna_robust_genes_GSE28829.csv")$gene
universe <- read.csv("results/AS/wgcna_gene_table_GSE28829.csv")$gene

res <- run_enrich(robust, universe, "GSE28829_robust")
