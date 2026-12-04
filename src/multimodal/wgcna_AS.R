# wgcna_AS.R (v2) : réseau de co-expression (WGCNA) sur les jeux AS (silver Parquet)
#   setwd("C:/Users/Windows11/Documents/perio-athero-crosstalk")
#   source("src/multimodal/wgcna_AS.R")
#
# Nouveautés v2 :
#   - outlier_cut : hauteur de coupe de l'arbre d'échantillons (les petits groupes < 5 sont retirés)
#   - beta        : forcer une puissance (test de sensibilité)
#   - tag         : suffixe des fichiers de sortie (on garde toutes les versions)
#   - tableau récapitulatif final : results/AS/wgcna_sensitivity_summary.csv

suppressPackageStartupMessages({
  library(arrow)
  library(WGCNA)
})
options(stringsAsFactors = FALSE)
allowWGCNAThreads(nThreads = 2)

load_silver <- function(gse, root = "data/silver") {
  ex <- read_parquet(file.path(root, gse, "expr.parquet"))
  ph <- as.data.frame(read_parquet(file.path(root, gse, "pheno.parquet")))
  m  <- as.matrix(ex[, setdiff(names(ex), "gene")])
  rownames(m) <- ex$gene
  m  <- m[, ph$sample_id]
  list(expr = m, pheno = ph)
}

run_wgcna <- function(gse, tag = "", outlier_cut = NA, beta = NA,
                      top_n = 5000, must_keep = c("BTK", "ITGAL"),
                      out = "results/AS", mm_cut = 0.8, gs_cut = 0.4,
                      mt_cut = 0.5) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  label <- paste0(gse, tag)
  d <- load_silver(gse)
  expr <- d$expr
  ph   <- d$pheno

  # 1) Filtre : top_n gènes les plus variables (MAD) + gènes d'intérêt
  mads <- apply(expr, 1, mad)
  keep <- names(sort(mads, decreasing = TRUE))[seq_len(min(top_n, length(mads)))]
  keep <- union(keep, intersect(must_keep, rownames(expr)))
  datExpr <- t(expr[keep, ])

  gsg <- goodSamplesGenes(datExpr, verbose = 0)
  if (!gsg$allOK) datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes]

  # 2) Arbre des échantillons + retrait optionnel des outliers
  tree <- hclust(dist(datExpr), method = "average")
  removed <- character(0)
  if (!is.na(outlier_cut)) {
    cl <- cutreeStatic(tree, cutHeight = outlier_cut, minSize = 5)
    removed <- rownames(datExpr)[cl == 0]
    datExpr <- datExpr[cl != 0, , drop = FALSE]
  }
  png(file.path(out, paste0("wgcna_sampletree_", label, ".png")), width = 1100, height = 600)
  plot(tree, main = paste(label, "- sample clustering"), xlab = "", sub = "", cex = 0.5)
  if (!is.na(outlier_cut)) abline(h = outlier_cut, col = "red")
  dev.off()

  cat(sprintf("\n[%s] %d échantillons x %d gènes pour WGCNA\n",
              label, nrow(datExpr), ncol(datExpr)))
  if (length(removed) > 0) {
    cat("  Échantillons retirés (outliers):", paste(removed, collapse = ", "), "\n")
    writeLines(removed, file.path(out, paste0("wgcna_removed_samples_", label, ".txt")))
  }

  # 3) Soft-threshold
  sft <- pickSoftThreshold(datExpr, powerVector = 1:20, networkType = "unsigned",
                           verbose = 0)
  fi <- sft$fitIndices
  n  <- nrow(datExpr)
  fallback <- if (n < 20) 10 else if (n < 30) 9 else if (n < 40) 8 else 7
  if (!is.na(beta)) {
    pw <- beta
    cat(sprintf("  beta forcé à %d\n", pw))
  } else {
    pw <- sft$powerEstimate
    if (is.na(pw)) {
      pw <- fallback
      cat(sprintf("  Pas de puissance avec R2 >= 0.85 : repli sur beta = %d (selon n)\n", pw))
    }
  }
  r2 <- fi$SFT.R.sq[fi$Power == pw]
  cat(sprintf("  beta = %d | R2 (scale-free) = %.2f\n", pw, r2))

  png(file.path(out, paste0("wgcna_softthreshold_", label, ".png")), width = 1000, height = 450)
  par(mfrow = c(1, 2))
  plot(fi$Power, -sign(fi$slope) * fi$SFT.R.sq, type = "n",
       xlab = "Soft threshold (beta)", ylab = "Scale-free fit R^2", main = "Scale independence")
  text(fi$Power, -sign(fi$slope) * fi$SFT.R.sq, labels = fi$Power, col = "red")
  abline(h = 0.85, col = "blue")
  plot(fi$Power, fi$mean.k., type = "n",
       xlab = "Soft threshold (beta)", ylab = "Mean connectivity", main = "Mean connectivity")
  text(fi$Power, fi$mean.k., labels = fi$Power, col = "red")
  dev.off()

  # 4) Modules
  net <- blockwiseModules(datExpr, power = pw, networkType = "unsigned",
                          TOMType = "unsigned", minModuleSize = 30,
                          mergeCutHeight = 0.25, numericLabels = TRUE,
                          pamRespectsDendro = FALSE, maxBlockSize = 8000,
                          saveTOMs = FALSE, verbose = 0)
  colors <- labels2colors(net$colors)
  names(colors) <- colnames(datExpr)
  cat("  Modules (taille) :\n")
  print(table(colors))

  png(file.path(out, paste0("wgcna_dendro_", label, ".png")), width = 1100, height = 500)
  plotDendroAndColors(net$dendrograms[[1]], colors[net$blockGenes[[1]]],
                      "Modules", dendroLabels = FALSE, hang = 0.03,
                      addGuide = TRUE, guideHang = 0.05,
                      main = paste(label, "- gene dendrogram and modules"))
  dev.off()

  # 5) Corrélation modules - phénotype (disease = 1)
  MEs <- orderMEs(moduleEigengenes(datExpr, colors)$eigengenes)
  trait <- as.numeric(ph$group[match(rownames(datExpr), ph$sample_id)] == "disease")
  mt <- data.frame(module = sub("^ME", "", colnames(MEs)),
                   cor = as.numeric(cor(MEs, trait, use = "p")))
  mt$p <- as.numeric(corPvalueStudent(mt$cor, n))
  mt <- mt[order(-abs(mt$cor)), ]
  write.csv(mt, file.path(out, paste0("wgcna_module_trait_", label, ".csv")), row.names = FALSE)
  mt_ng <- mt[mt$module != "grey", ]
  cat("  Corrélation module - maladie (top 5) :\n")
  print(head(mt_ng, 5), row.names = FALSE)

  # 6) GS / MM et gènes clés
  GS <- as.numeric(cor(datExpr, trait, use = "p"))
  names(GS) <- colnames(datExpr)
  MM <- cor(datExpr, MEs, use = "p")
  gene_tab <- data.frame(gene = colnames(datExpr), module = colors, GS = GS,
                         MM = NA_real_, row.names = NULL)
  for (i in seq_len(nrow(gene_tab))) {
    col <- paste0("ME", gene_tab$module[i])
    if (col %in% colnames(MM)) gene_tab$MM[i] <- MM[gene_tab$gene[i], col]
  }

  sig_mods <- mt_ng$module[abs(mt_ng$cor) > mt_cut & mt_ng$p < 0.05]
  if (length(sig_mods) == 0) {
    sig_mods <- mt_ng$module[1]
    cat(sprintf("  Aucun module avec |r| > %.1f : on garde le meilleur (%s) - à signaler dans le rapport\n",
                mt_cut, sig_mods))
  }
  key <- subset(gene_tab, module %in% sig_mods & abs(MM) > mm_cut & abs(GS) > gs_cut)
  key <- key[order(-abs(key$MM)), ]
  write.csv(key, file.path(out, paste0("wgcna_key_genes_", label, ".csv")), row.names = FALSE)
  write.csv(gene_tab, file.path(out, paste0("wgcna_gene_table_", label, ".csv")), row.names = FALSE)

  cat(sprintf("  Modules retenus : %s | gènes clés (|MM|>%.1f & |GS|>%.1f) : %d\n",
              paste(sig_mods, collapse = ", "), mm_cut, gs_cut, nrow(key)))
  cat("  BTK / ITGAL :\n")
  print(gene_tab[gene_tab$gene %in% c("BTK", "ITGAL"), ], row.names = FALSE)

  get1 <- function(g, col) {
    x <- gene_tab[gene_tab$gene == g, col]
    if (length(x) == 0) NA else x[1]
  }
  summ <- data.frame(
    run = label, n_samples = nrow(datExpr), beta = pw, R2 = round(r2, 2),
    n_modules = length(setdiff(unique(colors), "grey")), n_grey = sum(colors == "grey"),
    best_module = mt_ng$module[1], best_r = round(mt_ng$cor[1], 2),
    n_key = nrow(key),
    BTK_module = get1("BTK", "module"), BTK_MM = round(get1("BTK", "MM"), 3),
    ITGAL_module = get1("ITGAL", "module"), ITGAL_MM = round(get1("ITGAL", "MM"), 3)
  )
  invisible(list(net = net, mt = mt, genes = gene_tab, key = key, summary = summ))
}

# --- Exécutions : version de base + tests de sensibilité
runs <- list(
  run_wgcna("GSE28829"),                                      # base
  run_wgcna("GSE28829", tag = "_noout", outlier_cut = 58),    # sans la paire d'échantillons isolée
  run_wgcna("GSE28829", tag = "_b12",   beta = 12),           # beta plus bas
  run_wgcna("GSE20129"),                                      # base
  run_wgcna("GSE20129", tag = "_noout", outlier_cut = 25)     # sans les 2 outliers
)

summary_tab <- do.call(rbind, lapply(runs, function(r) r$summary))
cat("\n================ RÉCAPITULATIF ================\n")
print(summary_tab, row.names = FALSE)
write.csv(summary_tab, "results/AS/wgcna_sensitivity_summary.csv", row.names = FALSE)
