############################################################
## ssGSEA analysis for adrenal differentiation and zonation
## Method: ssGSEA (GSVA package)
##
## Input:
##   - Normalized expression matrix
##     Rows: gene symbols (HGNC)
##     Columns: samples
##
##   - GeneModule.txt(Attached in appendix)
##     Each column represents one zonation gene module
##
## Output:
##   - ADS score per sample
##   - Zonation gene module enrichment scores
############################################################

# ---------------------------
# 1. Load required libraries
# ---------------------------
library(GSVA)

# ---------------------------
# 2. Define ADS gene set
# ---------------------------
ADS_genes <- c(
  "CYP21A2", "CYP11B1", "CYP11B2", "HSD3B2", "MGARP",
  "STAR", "CYP17A1", "CCN3", "SULT2A1", "ATP4A",
  "CYP11A1", "FDXR", "SOAT1", "ABCB1", "SCARB1",
  "INHA", "HOXA5", "FDX1", "TM7SF2", "TBX3",
  "AOX1", "SLC16A9", "DLK1", "MC2R", "NR5A1"
)

# ---------------------------
# 3. Load expression matrix
# ---------------------------
expr_mat <- read.csv(
  "Normalizedcounts.csv",
  row.names = 1,
  check.names = FALSE
)

expr_mat <- as.matrix(expr_mat)
rownames(expr_mat) <- make.unique(rownames(expr_mat))

# ---------------------------
# 4. Z-score normalization
# ---------------------------
# Scale expression per gene across samples
expr_z <- t(scale(t(expr_mat)))
expr_z[is.na(expr_z)] <- 0

# ---------------------------
# 5. Prepare gene sets
# ---------------------------
# ADS gene set
gene_sets_ADS <- list(ADS = ADS_genes)

# Zonation gene modules
gene_modules <- read.delim(
  "GeneModule.txt",
  header = TRUE,
  stringsAsFactors = FALSE
)

gene_sets_zonation <- lapply(
  gene_modules,
  function(x) unique(na.omit(x))
)

# Remove empty gene sets
gene_sets_zonation <- gene_sets_zonation[
  sapply(gene_sets_zonation, length) > 0
]

# ---------------------------
# 6. ssGSEA – ADS score
# ---------------------------
ssgsea_param_ADS <- ssgseaParam(
  exprData = expr_z,
  geneSets = gene_sets_ADS
)

ADS_enrichment <- gsva(
  ssgsea_param_ADS,
  verbose = TRUE
)

ADS_score <- data.frame(
  Sample = colnames(expr_z),
  ADS_score = as.numeric(ADS_enrichment[1, ])
)

# ---------------------------
# 7. ssGSEA – Zonation scores
# ---------------------------
ssgsea_param_zonation <- ssgseaParam(
  exprData = expr_z,
  geneSets = gene_sets_zonation
)

Zonation_enrichment <- gsva(
  ssgsea_param_zonation,
  verbose = TRUE
)

Zonation_scores <- as.data.frame(t(Zonation_enrichment))

write.csv(ADS_score, "ADS_ssGSEA_score.csv", row.names = FALSE)
write.csv(Zonation_scores, "Zonation_ssGSEA_scores.csv", row.names = TRUE)
