# setting up + packages
options(install.packages.compile.from.source = "never")
if (!require("msigdbr", quietly = TRUE)) install.packages("msigdbr", type = "binary")

library(limma)
library(msigdbr)

# xena star counts + levine et al 2013 subtype clinical annotations (from the introductory paper)
counts_path  <- "C:/Users/srisa/OneDrive/Desktop/life/grad school - RU/lab/rnaseq/TCGA-UCEC.star_counts.tsv/TCGA-UCEC.star_counts.tsv"
subtype_path <- "C:/Users/srisa/OneDrive/Desktop/life/grad school - RU/lab/levine2013study/datafile.S1.1.KeyClinicalDataCSV.csv"

xena_data   <- read.delim(counts_path, row.names = 1, header = TRUE, check.names = FALSE)
xena_matrix <- as.matrix(xena_data)

# remove flat/zero-variance genes immediately
xena_matrix <- xena_matrix[rowSums(xena_matrix) > 0 & apply(xena_matrix, 1, var) > 0, ]

# parse TCGA barcodes: keep tumor samples (01-09) and exclude normal (10-29)
sample_ids     <- colnames(xena_matrix)
barcode_splits <- strsplit(sample_ids, "[-.]")

sample_codes <- sapply(barcode_splits, function(x) {
  if (length(x) >= 4) substr(x[4], 1, 2) else NA
})
if (all(is.na(sample_codes))) stop("Could not parse TCGA barcodes; please check column names.")

numeric_codes <- as.numeric(sample_codes)
is_tumor      <- !is.na(numeric_codes) & numeric_codes >= 1 & numeric_codes <= 9

xena_matrix <- xena_matrix[, is_tumor, drop = FALSE]
tumor_ids   <- colnames(xena_matrix)

# obtain patient IDs (e.g., "TCGA-AP-A051") for subtype matching
patient_ids <- substr(gsub("\\.", "-", tumor_ids), 1, 12)

# deduplicate multiple tumor aliquots per patient so samples remain independent
dup_patients <- duplicated(patient_ids)
if (any(dup_patients)) {
  message("Removing ", sum(dup_patients), " duplicate tumor aliquots from the same patient.")
  xena_matrix <- xena_matrix[, !dup_patients, drop = FALSE]
  tumor_ids   <- colnames(xena_matrix)
  patient_ids <- patient_ids[!dup_patients]
}

# load levine et al supplementary clinical csv
subtype_raw <- read.csv(subtype_path, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
print("Columns found in KeyClinicalDataCSV:")
print(colnames(subtype_raw))

# detect the TCGA barcode column in the levine et al supplementary csv ("TCGA-XX-XXXX")
id_col <- names(which.max(sapply(subtype_raw, function(col) {
  sum(grepl("^TCGA[-.]", as.character(col)), na.rm = TRUE)
})))

# detect the molecular subtype column in the levine et al supplementary csv (matches known names or POLE/MSI/CN values)
known_subtype_cols <- intersect(
  c("IntegrativeCluster", "Integrative_Cluster", "integrative_cluster",
    "Molecular_Subtype", "Subtype", "subtype", "cluster"),
  colnames(subtype_raw)
)

if (length(known_subtype_cols) > 0) {
  subtype_col <- known_subtype_cols[1]
} else {
  subtype_hits <- sapply(subtype_raw, function(col) {
    sum(grepl("POLE|MSI|CN.?LOW|CN.?HIGH|COPY.?NUMBER", as.character(col), ignore.case = TRUE), na.rm = TRUE)
  })
  if (max(subtype_hits) == 0) {
    stop("could not auto-detect a subtype column. please check the printed column names above.")
  }
  subtype_col <- names(which.max(subtype_hits))
}

message("Using barcode column: '", id_col, "' and subtype column: '", subtype_col, "'")

subtype_raw$patient_id    <- substr(gsub("\\.", "-", as.character(subtype_raw[[id_col]])), 1, 12)
subtype_raw$subtype_clean <- toupper(trimws(as.character(subtype_raw[[subtype_col]])))

# standardize levine et al labels to POLE, MSI, CN_LOW, CN_HIGH
subtype_raw$subtype_clean <- ifelse(grepl("POLE", subtype_raw$subtype_clean), "POLE",
                                    ifelse(grepl("MSI", subtype_raw$subtype_clean), "MSI",
                                           ifelse(grepl("CN.?LOW|CNL|COPY.?NUMBER.?LOW", subtype_raw$subtype_clean), "CN_LOW",
                                                  ifelse(grepl("CN.?HIGH|CNH|COPY.?NUMBER.?HIGH", subtype_raw$subtype_clean), "CN_HIGH", NA))))

subtype_raw <- subtype_raw[!is.na(subtype_raw$subtype_clean), ]
subtype_raw <- subtype_raw[!duplicated(subtype_raw$patient_id), ]

# match expression matrix columns to levine et al subtype annotations
matched_subtypes <- subtype_raw$subtype_clean[match(patient_ids, subtype_raw$patient_id)]
keep_annotated   <- !is.na(matched_subtypes)

xena_matrix <- xena_matrix[, keep_annotated, drop = FALSE]
sample_info <- data.frame(
  sample_id  = colnames(xena_matrix),
  patient_id = patient_ids[keep_annotated],
  subtype    = factor(matched_subtypes[keep_annotated], levels = c("CN_LOW", "MSI", "POLE", "CN_HIGH")),
  stringsAsFactors = FALSE
)

# print subtype cohort 
print("Levine et al. (2013) subtype cohort breakdown:")
print(table(sample_info$subtype)) 

# low expression filtering/normalization

# filter out lowly expressed genes (>= 1 log2 unit in at LEAST 20% of tumor samples)
keep_genes    <- rowSums(xena_matrix >= 1) >= ceiling(0.20 * ncol(xena_matrix))
xena_filtered <- xena_matrix[keep_genes, , drop = FALSE]

# Strip Ensembl version numbers (e.g., ENSG00000141510.17 -> ENSG00000141510)
rownames(xena_filtered) <- sub("\\..*", "", rownames(xena_filtered))

# Deduplicate Ensembl IDs (keep row with highest mean expression)
xena_filtered <- xena_filtered[order(rowMeans(xena_filtered), decreasing = TRUE), ]
xena_filtered <- xena_filtered[!duplicated(rownames(xena_filtered)), ]

# Normalize between samples using limma's quantile normalization
xena_norm <- normalizeBetweenArrays(xena_filtered, method = "quantile")

print(paste("Retained", nrow(xena_norm), "unique expressed genes."))

# DE analysis across subtypes
design <- model.matrix(~ 0 + subtype, data = sample_info)
colnames(design) <- levels(sample_info$subtype)

fit <- lmFit(xena_norm, design)

# 6 pairwise contrasts + 4 one-vs-rest subtype signature contrasts
cont_matrix <- makeContrasts(
  POLE_vs_CN_LOW    = POLE - CN_LOW,
  MSI_vs_CN_LOW     = MSI - CN_LOW,
  CN_HIGH_vs_CN_LOW = CN_HIGH - CN_LOW,
  POLE_vs_MSI       = POLE - MSI,
  CN_HIGH_vs_POLE   = CN_HIGH - POLE,
  CN_HIGH_vs_MSI    = CN_HIGH - MSI,
  POLE_vs_Rest      = POLE - (MSI + CN_LOW + CN_HIGH) / 3,
  MSI_vs_Rest       = MSI - (POLE + CN_LOW + CN_HIGH) / 3,
  CN_LOW_vs_Rest    = CN_LOW - (POLE + MSI + CN_HIGH) / 3,
  CN_HIGH_vs_Rest   = CN_HIGH - (POLE + MSI + CN_LOW) / 3,
  levels = design
)

fit2 <- contrasts.fit(fit, cont_matrix)
fit2 <- eBayes(fit2, trend = TRUE, robust = TRUE)

# Overall moderated F-test across all 4 subtypes
anova_results <- topTable(fit2, coef = c("POLE_vs_CN_LOW", "MSI_vs_CN_LOW", "CN_HIGH_vs_CN_LOW"),
                          number = Inf, adjust.method = "BH", sort.by = "F")
anova_results$ensembl_id <- rownames(anova_results)

# c2/e3/hallmark sets
hallmark_df <- msigdbr(species = "Homo sapiens", collection = "H")
c2_df       <- msigdbr(species = "Homo sapiens", collection = "C2")
c3_df       <- msigdbr(species = "Homo sapiens", collection = "C3")

er_genes <- unique(hallmark_df$ensembl_gene[
  hallmark_df$gs_name %in% c("HALLMARK_ESTROGEN_RESPONSE_EARLY", "HALLMARK_ESTROGEN_RESPONSE_LATE")
])

ar_genes <- unique(hallmark_df$ensembl_gene[
  hallmark_df$gs_name == "HALLMARK_ANDROGEN_RESPONSE"
])

pr_c2 <- c2_df$ensembl_gene[grepl("PROGESTERONE|PGR_", c2_df$gs_name, ignore.case = TRUE)]
pr_c3 <- c3_df$ensembl_gene[grepl("^PGR_|_PGR_", c3_df$gs_name, ignore.case = TRUE)]
pr_genes <- unique(c(pr_c2, pr_c3))

id_lookup <- unique(rbind(
  hallmark_df[, c("ensembl_gene", "gene_symbol")],
  c2_df[, c("ensembl_gene", "gene_symbol")],
  c3_df[, c("ensembl_gene", "gene_symbol")]
))

annotate_modules <- function(deg_df) {
  deg_df$gene_symbol <- id_lookup$gene_symbol[match(deg_df$ensembl_id, id_lookup$ensembl_gene)]
  
  in_ER <- deg_df$ensembl_id %in% er_genes
  in_PR <- deg_df$ensembl_id %in% pr_genes
  in_AR <- deg_df$ensembl_id %in% ar_genes
  
  deg_df$Module <- "Non_Receptor_DEG"
  deg_df$Module[in_ER & !in_PR & !in_AR] <- "ER"
  deg_df$Module[in_PR & !in_ER & !in_AR] <- "PR"
  deg_df$Module[in_AR & !in_ER & !in_PR] <- "AR"
  deg_df$Module[in_ER & in_PR & !in_AR]  <- "ER/PR"
  deg_df$Module[in_ER & in_AR & !in_PR]  <- "ER/AR"
  deg_df$Module[in_PR & in_AR & !in_ER]  <- "PR/AR"
  deg_df$Module[in_ER & in_PR & in_AR]   <- "ER/PR/AR"
  deg_df
}

# extract, annotate, and export DEGs for all subtype contrasts

out_dir <- "subtype_de_results"
dir.create(out_dir, showWarnings = FALSE)

anova_sig <- subset(anova_results, adj.P.Val < 0.05)
anova_sig <- annotate_modules(anova_sig)
write.csv(anova_sig, file.path(out_dir, "TCGA_UCEC_Subtype_ANOVA_Ftest_DEGs.csv"), row.names = FALSE)

summary_list <- list()

for (contrast_name in colnames(cont_matrix)) {
  res <- topTable(fit2, coef = contrast_name, number = Inf, adjust.method = "BH", sort.by = "P")
  res$ensembl_id <- rownames(res)
  
  degs <- subset(res, adj.P.Val < 0.05 & abs(logFC) >= 1)
  degs <- annotate_modules(degs)
  
  write.csv(degs, file.path(out_dir, paste0(contrast_name, "_All_DEGs_Annotated.csv")), row.names = FALSE)
  write.csv(degs[degs$Module == "ER/PR", ], file.path(out_dir, paste0(contrast_name, "_Module_1_ER_PR_DEGs.csv")), row.names = FALSE)
  write.csv(degs[degs$Module == "ER/AR", ], file.path(out_dir, paste0(contrast_name, "_Module_2_ER_AR_DEGs.csv")), row.names = FALSE)
  write.csv(degs[degs$Module == "AR", ],    file.path(out_dir, paste0(contrast_name, "_Module_3_AR_DEGs.csv")),    row.names = FALSE)
  write.csv(degs[degs$Module == "ER", ],    file.path(out_dir, paste0(contrast_name, "_Module_4_ER_DEGs.csv")),    row.names = FALSE)
  write.csv(degs[degs$Module == "PR", ],    file.path(out_dir, paste0(contrast_name, "_Module_5_PR_DEGs.csv")),    row.names = FALSE)
  
  counts <- table(factor(degs$Module, levels = c("ER/PR", "ER/AR", "AR", "ER", "PR", "PR/AR", "ER/PR/AR", "Non_Receptor_DEG")))
  summary_list[[contrast_name]] <- data.frame(
    Contrast   = contrast_name,
    Total_DEGs = nrow(degs),
    t(as.matrix(counts)),
    check.names = FALSE
  )
}

summary_df <- do.call(rbind, summary_list)
write.csv(summary_df, file.path(out_dir, "Subtype_DEG_Module_Summary.csv"), row.names = FALSE)

print("Summary of DEGs per subtype contrast and receptor module:")
print(summary_df)

# wilcoxon rank sum test for log counts vs. limma trend - comparison

# define sample indices (group1 vs. group2) for all 10 contrasts (in other words: compare group 1 with group 2)
contrast_groups <- list(
  POLE_vs_CN_LOW    = list(g1 = sample_info$subtype == "POLE",    g2 = sample_info$subtype == "CN_LOW"),
  MSI_vs_CN_LOW     = list(g1 = sample_info$subtype == "MSI",     g2 = sample_info$subtype == "CN_LOW"),
  CN_HIGH_vs_CN_LOW = list(g1 = sample_info$subtype == "CN_HIGH", g2 = sample_info$subtype == "CN_LOW"),
  POLE_vs_MSI       = list(g1 = sample_info$subtype == "POLE",    g2 = sample_info$subtype == "MSI"),
  CN_HIGH_vs_POLE   = list(g1 = sample_info$subtype == "CN_HIGH", g2 = sample_info$subtype == "POLE"),
  CN_HIGH_vs_MSI    = list(g1 = sample_info$subtype == "CN_HIGH", g2 = sample_info$subtype == "MSI"),
  POLE_vs_Rest      = list(g1 = sample_info$subtype == "POLE",    g2 = sample_info$subtype != "POLE"),
  MSI_vs_Rest       = list(g1 = sample_info$subtype == "MSI",     g2 = sample_info$subtype != "MSI"),
  CN_LOW_vs_Rest    = list(g1 = sample_info$subtype == "CN_LOW",  g2 = sample_info$subtype != "CN_LOW"),
  CN_HIGH_vs_Rest   = list(g1 = sample_info$subtype == "CN_HIGH", g2 = sample_info$subtype != "CN_HIGH")
)

wilcox_comparison <- list()

for (cname in names(contrast_groups)) {
  message("Running Wilcoxon test for: ", cname)
  g1 <- contrast_groups[[cname]]$g1
  g2 <- contrast_groups[[cname]]$g2
  
  mat1 <- xena_norm[, g1, drop = FALSE]
  mat2 <- xena_norm[, g2, drop = FALSE]
  
  # two-sided Wilcoxon rank-sum test (normal approximation for speed & ties)
  pvals <- vapply(seq_len(nrow(xena_norm)), function(i) {
    wilcox.test(mat1[i, ], mat2[i, ], exact = FALSE)$p.value
  }, numeric(1))
  
  wilcox_df <- data.frame(
    ensembl_id  = rownames(xena_norm),
    logFC_mean  = rowMeans(mat1) - rowMeans(mat2),
    wilcox_P    = pvals,
    wilcox_FDR  = p.adjust(pvals, method = "BH"),
    stringsAsFactors = FALSE
  )
  
  # pull matching limma-trend DEGs
  limma_res  <- topTable(fit2, coef = cname, number = Inf, adjust.method = "BH", sort.by = "none")
  limma_degs <- rownames(limma_res)[limma_res$adj.P.Val < 0.05 & abs(limma_res$logFC) >= 1]
  
  wilcox_degs <- wilcox_df$ensembl_id[wilcox_df$wilcox_FDR < 0.05 & abs(wilcox_df$logFC_mean) >= 1]
  overlap     <- intersect(limma_degs, wilcox_degs)
  
  # merge and save per-contrast comparison table
  merged <- merge(
    data.frame(ensembl_id = rownames(limma_res), limma_logFC = limma_res$logFC, limma_FDR = limma_res$adj.P.Val),
    wilcox_df,
    by = "ensembl_id"
  )
  merged <- annotate_modules(merged)
  write.csv(merged, file.path(out_dir, paste0(cname, "_Limma_vs_Wilcoxon.csv")), row.names = FALSE)
  
  wilcox_comparison[[cname]] <- data.frame(
    Contrast            = cname,
    Limma_DEGs          = length(limma_degs),
    Wilcoxon_DEGs       = length(wilcox_degs),
    Overlap             = length(overlap),
    Pct_Limma_Confirmed = round(100 * length(overlap) / max(1, length(limma_degs)), 1)
  )
}

comparison_df <- do.call(rbind, wilcox_comparison)
write.csv(comparison_df, file.path(out_dir, "Limma_vs_Wilcoxon_Summary.csv"), row.names = FALSE)
print(comparison_df)

# ==============================================================================
# DEG LISTS: LIMMA-TREND VS. WILCOXON
# ==============================================================================

one_vs_rest <- c(
  POLE    = "POLE_vs_Rest",
  MSI     = "MSI_vs_Rest",
  CN_LOW  = "CN_LOW_vs_Rest",
  CN_HIGH = "CN_HIGH_vs_Rest"
)

limma_deg_lists   <- list()
wilcoxon_deg_lists <- list()
combined_deg_lists <- list()

for (subtype_name in names(one_vs_rest)) {
  
  contrast_name <- one_vs_rest[[subtype_name]]
  
  # --------------------------------------------------------------------------
  # LIMMA-TREND DEGs
  # --------------------------------------------------------------------------
  
  limma_res <- topTable(
    fit2,
    coef = contrast_name,
    number = Inf,
    adjust.method = "BH",
    sort.by = "P"
  )
  
  limma_res$ensembl_id <- rownames(limma_res)
  limma_res <- annotate_modules(limma_res)
  
  limma_degs <- limma_res[
    limma_res$adj.P.Val < 0.05 &
      abs(limma_res$logFC) >= 1,
  ]
  
  limma_degs$Subtype <- subtype_name
  limma_degs$Test <- "Limma-trend"
  limma_degs$Direction <- ifelse(
    limma_degs$logFC > 0,
    "Higher_in_subtype",
    "Lower_in_subtype"
  )
  
  limma_deg_lists[[subtype_name]] <- limma_degs
  
  write.csv(
    limma_degs,
    file.path(out_dir, paste0(subtype_name, "_LimmaTrend_DEG_List.csv")),
    row.names = FALSE
  )
  
  # --------------------------------------------------------------------------
  # WILCOXON DEGs
  # --------------------------------------------------------------------------
  
  g1 <- contrast_groups[[contrast_name]]$g1
  g2 <- contrast_groups[[contrast_name]]$g2
  
  pvals <- vapply(
    seq_len(nrow(xena_norm)),
    function(i) {
      wilcox.test(
        xena_norm[i, g1],
        xena_norm[i, g2],
        exact = FALSE
      )$p.value
    },
    numeric(1)
  )
  
  wilcox_res <- data.frame(
    ensembl_id = rownames(xena_norm),
    logFC_mean = rowMeans(xena_norm[, g1, drop = FALSE]) -
      rowMeans(xena_norm[, g2, drop = FALSE]),
    wilcox_P = pvals,
    wilcox_FDR = p.adjust(pvals, method = "BH"),
    stringsAsFactors = FALSE
  )
  
  wilcox_res$gene_symbol <- id_lookup$gene_symbol[
    match(wilcox_res$ensembl_id, id_lookup$ensembl_gene)
  ]
  
  wilcox_degs <- wilcox_res[
    wilcox_res$wilcox_FDR < 0.05 &
      abs(wilcox_res$logFC_mean) >= 1,
  ]
  
  wilcox_degs$Subtype <- subtype_name
  wilcox_degs$Test <- "Wilcoxon"
  wilcox_degs$Direction <- ifelse(
    wilcox_degs$logFC_mean > 0,
    "Higher_in_subtype",
    "Lower_in_subtype"
  )
  
  wilcoxon_deg_lists[[subtype_name]] <- wilcox_degs
  
  write.csv(
    wilcox_degs,
    file.path(out_dir, paste0(subtype_name, "_Wilcoxon_DEG_List.csv")),
    row.names = FALSE
  )
  
  # DEG list per subtype (limma-trend and wilcoxon)
  
  limma_combined <- data.frame(
    Subtype = subtype_name,
    Test = "Limma-trend",
    ensembl_id = limma_degs$ensembl_id,
    gene_symbol = limma_degs$gene_symbol,
    Direction = limma_degs$Direction,
    effect = limma_degs$logFC,
    P.Value = limma_degs$P.Value,
    FDR = limma_degs$adj.P.Val,
    stringsAsFactors = FALSE
  )
  
  wilcox_combined <- data.frame(
    Subtype = subtype_name,
    Test = "Wilcoxon",
    ensembl_id = wilcox_degs$ensembl_id,
    gene_symbol = wilcox_degs$gene_symbol,
    Direction = wilcox_degs$Direction,
    effect = wilcox_degs$logFC_mean,
    P.Value = wilcox_degs$wilcox_P,
    FDR = wilcox_degs$wilcox_FDR,
    stringsAsFactors = FALSE
  )
  
  combined_deg_lists[[subtype_name]] <- rbind(
    limma_combined,
    wilcox_combined
  )
}

# Combined table containing every subtype and both tests
all_deg_lists <- do.call(rbind, combined_deg_lists)

write.csv(
  all_deg_lists,
  file.path(out_dir, "All_Subtype_DEG_Lists_Limma_vs_Wilcoxon.csv"),
  row.names = FALSE
)