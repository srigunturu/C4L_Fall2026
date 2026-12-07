# Aim 1: Pull subtype-associated DEGs and hormone-module scores for Aim 2 clustering

options(stringsAsFactors = FALSE)

required_packages <- c("limma", "msigdbr")
for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (pkg == "limma") {
      if (!requireNamespace("BiocManager", quietly = TRUE))
        install.packages("BiocManager")
      BiocManager::install("limma", ask = FALSE, update = FALSE)
    } else {
      install.packages(pkg)
    }
  }
}

library(limma)
library(msigdbr)

# file paths and analysis

counts_path <- "C:/Users/srisa/OneDrive/Desktop/life/grad school - RU/lab/rnaseq/TCGA-UCEC.star_counts.tsv/TCGA-UCEC.star_counts.tsv"
clinical_path <- "C:/Users/srisa/OneDrive/Desktop/life/grad school - RU/lab/levine2013study/datafile.S1.1.KeyClinicalDataCSV.csv"
out_dir <- "TCGA_UCEC_Aim1_revised_results"

# from Levine2013Integrated (Clinical info); subtype column = "IntegrativeCluster"
subtype_column <- "IntegrativeCluster"

# adjusted model after accounting for covariates (age, grade, histology, etc)
adjust_for_covariates <- TRUE

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# helpers

stop_if_missing <- function(x, label) {
  if (!file.exists(x)) stop("Could not find ", label, ": ", x)
}

patient_id_from_barcode <- function(x) {
  substr(gsub("\\.", "-", as.character(x)), 1, 12)
}

sample_type_from_barcode <- function(x) {
  pieces <- strsplit(gsub("\\.", "-", as.character(x)), "-")
  vapply(pieces, function(z) {
    if (length(z) >= 4) substr(z[4], 1, 2) else NA_character_
  }, character(1))
}

clean_subtype <- function(x) {
  y <- toupper(trimws(as.character(x)))
  ifelse(grepl("POLE", y), "POLE",
         ifelse(grepl("MSI", y), "MSI",
                ifelse(grepl("CN[ ._-]*LOW|COPY[ ._-]*NUMBER[ ._-]*LOW", y),
                       "CN_LOW",
                       ifelse(grepl("CN[ ._-]*HIGH|COPY[ ._-]*NUMBER[ ._-]*HIGH", y),
                              "CN_HIGH", NA_character_))))
}

safe_gene_symbols <- function(ids, lookup) {
  out <- lookup$gene_symbol[match(ids, lookup$ensembl_gene)]
  out[is.na(out)] <- ""
  out
}

annotate_results <- function(result_df, lookup) {
  result_df$gene_symbol <- safe_gene_symbols(result_df$ensembl_id, lookup)
  result_df
}

# scoring each module as the mean of within-gene z-scored expression values; comparable, sample-level score

score_module <- function(expression_matrix, gene_ids) {
  present <- intersect(gene_ids, rownames(expression_matrix))
  if (length(present) == 0) {
    return(rep(NA_real_, ncol(expression_matrix)))
  }
  x <- expression_matrix[present, , drop = FALSE]
  gene_means <- rowMeans(x)
  gene_sds <- apply(x, 1, sd)
  keep <- is.finite(gene_sds) & gene_sds > 0
  if (!any(keep)) return(rep(NA_real_, ncol(expression_matrix)))
  z <- (x[keep, , drop = FALSE] - gene_means[keep]) /
    gene_sds[keep]
  colMeans(z)
}

# loading expression and clinical data

stop_if_missing(counts_path, "expression matrix")
stop_if_missing(clinical_path, "clinical file")

expression_df <- read.delim(
  counts_path, row.names = 1, header = TRUE,
  check.names = FALSE, stringsAsFactors = FALSE
)
expression <- as.matrix(expression_df)
storage.mode(expression) <- "numeric"

clinical <- read.csv(
  clinical_path, header = TRUE, check.names = FALSE,
  stringsAsFactors = FALSE
)

if (!(subtype_column %in% colnames(clinical))) {
  stop("Clinical subtype column not found: ", subtype_column)
}
if (!("bcr_patient_barcode" %in% colnames(clinical))) {
  stop("Clinical barcode column not found: bcr_patient_barcode")
}

# remove empty/zero-variance genes before analysis (dead weight?)
expression <- expression[
  rowSums(expression, na.rm = TRUE) > 0 &
    apply(expression, 1, var, na.rm = TRUE) > 0,
  , drop = FALSE
]

# keep primary tumor samples and ONE sample per patient (some samples involve duplicate aliquots)

sample_ids <- colnames(expression)
sample_types <- sample_type_from_barcode(sample_ids)
is_primary <- !is.na(sample_types) & sample_types == "01"

message("Expression samples before filtering: ", length(sample_ids))
message("Primary tumor samples retained: ", sum(is_primary))
message("Non-primary samples excluded: ", sum(!is_primary))

expression <- expression[, is_primary, drop = FALSE]
sample_ids <- colnames(expression)
patient_ids <- patient_id_from_barcode(sample_ids)

# agent recommended selecting one primary aliquot per patient deterministically ("Sorting makes the 
# choice reproducible rather than dependent on the input-column order")
sample_order <- order(patient_ids, sample_ids)
expression <- expression[, sample_order, drop = FALSE]
sample_ids <- colnames(expression)
patient_ids <- patient_ids[sample_order]
keep_patient <- !duplicated(patient_ids)

message("Duplicate primary aliquots removed: ", sum(!keep_patient))
expression <- expression[, keep_patient, drop = FALSE]
sample_ids <- colnames(expression)
patient_ids <- patient_ids[keep_patient]

# matching molecular subtype annotations

clinical$patient_id <- patient_id_from_barcode(clinical$bcr_patient_barcode)
clinical$subtype_clean <- clean_subtype(clinical[[subtype_column]])

# the supplied clinical file should be one row per patient. if it is not,
# retain the first row after sorting by barcode and report the issue.
clinical <- clinical[order(clinical$patient_id, clinical$bcr_patient_barcode), ]
duplicate_clinical <- duplicated(clinical$patient_id)
if (any(duplicate_clinical)) {
  message("Duplicate clinical patient rows removed: ", sum(duplicate_clinical))
  clinical <- clinical[!duplicate_clinical, ]
}

matched_row <- match(patient_ids, clinical$patient_id)
matched_subtypes <- clinical$subtype_clean[matched_row]
keep_annotated <- !is.na(matched_subtypes)

message("Primary samples with an assigned subtype: ", sum(keep_annotated))
message("Primary samples excluded because subtype is missing/Notassigned: ",
        sum(!keep_annotated))

expression <- expression[, keep_annotated, drop = FALSE]
sample_ids <- colnames(expression)
patient_ids <- patient_ids[keep_annotated]
matched_row <- matched_row[keep_annotated]
matched_subtypes <- matched_subtypes[keep_annotated]

sample_info <- clinical[matched_row, , drop = FALSE]
sample_info$sample_id <- sample_ids
sample_info$patient_id <- patient_ids
sample_info$subtype <- factor(
  matched_subtypes,
  levels = c("CN_LOW", "MSI", "POLE", "CN_HIGH")
)

sample_info <- sample_info[order(sample_info$subtype, sample_info$sample_id), ]
expression <- expression[, match(sample_info$sample_id, colnames(expression)), drop = FALSE]

write.csv(
  as.data.frame(table(sample_info$subtype)),
  file.path(out_dir, "Subtype_sample_counts.csv"), row.names = FALSE
)
write.csv(sample_info, file.path(out_dir, "Analysis_sample_metadata.csv"), row.names = FALSE)

message("Final subtype counts:")
print(table(sample_info$subtype))

# filter and normalize the already log2-transformed expression matrix (xena, log2(count+1))
keep_genes <- rowSums(expression >= 1, na.rm = TRUE) >=
  ceiling(0.20 * ncol(expression))
expression <- expression[keep_genes, , drop = FALSE]

# remove ensembl version suffixes and keep the highest-mean row for duplicates
rownames(expression) <- sub("\\..*", "", rownames(expression))
expression <- expression[order(rowMeans(expression), decreasing = TRUE), , drop = FALSE]
expression <- expression[!duplicated(rownames(expression)), , drop = FALSE]

expression_norm <- normalizeBetweenArrays(expression, method = "quantile")
message("Unique expressed genes retained: ", nrow(expression_norm))

# -----------------------------------------------------------------------------
# Build MSigDB receptor gene sets and seven requested modules
# -----------------------------------------------------------------------------

hallmark <- msigdbr(species = "Homo sapiens", collection = "H")
c2 <- msigdbr(species = "Homo sapiens", collection = "C2")
c3 <- msigdbr(species = "Homo sapiens", collection = "C3")

id_lookup <- unique(rbind(
  hallmark[, c("ensembl_gene", "gene_symbol")],
  c2[, c("ensembl_gene", "gene_symbol")],
  c3[, c("ensembl_gene", "gene_symbol")]
))
id_lookup <- id_lookup[!is.na(id_lookup$ensembl_gene), ]

er_genes <- unique(hallmark$ensembl_gene[
  hallmark$gs_name %in% c(
    "HALLMARK_ESTROGEN_RESPONSE_EARLY",
    "HALLMARK_ESTROGEN_RESPONSE_LATE"
  )
])
ar_genes <- unique(hallmark$ensembl_gene[
  hallmark$gs_name == "HALLMARK_ANDROGEN_RESPONSE"
])
pr_genes <- unique(c(
  c2$ensembl_gene[grepl("PROGESTERONE|PGR_", c2$gs_name, ignore.case = TRUE)],
  c3$ensembl_gene[grepl("^PGR_|_PGR_", c3$gs_name, ignore.case = TRUE)]
))

module_genes <- list(
  ER = setdiff(er_genes, union(pr_genes, ar_genes)),
  PR = setdiff(pr_genes, union(er_genes, ar_genes)),
  AR = setdiff(ar_genes, union(er_genes, pr_genes)),
  ER_AR = intersect(er_genes, ar_genes),
  ER_PR = intersect(er_genes, pr_genes),
  PR_AR = setdiff(intersect(pr_genes, ar_genes), er_genes),
  ER_PR_AR = Reduce(intersect, list(er_genes, pr_genes, ar_genes))
)

module_membership <- do.call(rbind, lapply(names(module_genes), function(nm) {
  data.frame(Module = nm, ensembl_id = module_genes[[nm]], stringsAsFactors = FALSE)
}))
module_membership$gene_symbol <- safe_gene_symbols(module_membership$ensembl_id, id_lookup)
write.csv(module_membership, file.path(out_dir, "Hormone_module_gene_membership.csv"), row.names = FALSE)

module_scores <- as.data.frame(t(vapply(
  module_genes,
  function(g) score_module(expression_norm, g),
  numeric(ncol(expression_norm))
)))
colnames(module_scores) <- colnames(expression_norm)
module_scores$sample_id <- rownames(module_scores)
module_scores <- merge(
  sample_info[, c("sample_id", "patient_id", "subtype")],
  module_scores, by = "sample_id", sort = FALSE
)
write.csv(module_scores, file.path(out_dir, "Hormone_module_scores_by_sample.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# Covariate-adjusted limma analysis
# -----------------------------------------------------------------------------

# Unknown clinical values are retained as an explicit category. Age is median
# imputed only when missing; the amount of imputation is reported.
sample_info$age_numeric <- suppressWarnings(as.numeric(sample_info$age))
missing_age <- is.na(sample_info$age_numeric)
if (any(missing_age)) {
  sample_info$age_numeric[missing_age] <- median(sample_info$age_numeric, na.rm = TRUE)
}
sample_info$age_centered <- as.numeric(scale(sample_info$age_numeric, scale = FALSE))

as_covariate <- function(x) {
  x <- trimws(as.character(x))
  x[is.na(x) | x == "" | x %in% c("Unknown", "UNKNOWN", "NA")] <- "Unknown"
  factor(make.names(x))
}

sample_info$histology_factor <- as_covariate(sample_info$histology)
sample_info$grade_factor <- as_covariate(sample_info$tumor_grade)
sample_info$stage_factor <- as_covariate(sample_info$`2009stagegroup`)

if (adjust_for_covariates) {
  design <- model.matrix(
    ~ 0 + subtype + age_centered + histology_factor + grade_factor + stage_factor,
    data = sample_info
  )
} else {
  design <- model.matrix(~ 0 + subtype, data = sample_info)
}

# Give subtype columns stable names for makeContrasts().
subtype_design_cols <- grep("^subtype", colnames(design), value = TRUE)
subtype_levels_present <- levels(droplevels(sample_info$subtype))
if (!all(paste0("subtype", subtype_levels_present) %in% subtype_design_cols)) {
  stop("At least one expected subtype is absent from the analysis design.")
}
colnames(design)[match(paste0("subtype", subtype_levels_present), colnames(design))] <-
  subtype_levels_present

contrast_matrix <- makeContrasts(
  POLE_vs_CN_LOW = POLE - CN_LOW,
  MSI_vs_CN_LOW = MSI - CN_LOW,
  CN_HIGH_vs_CN_LOW = CN_HIGH - CN_LOW,
  POLE_vs_MSI = POLE - MSI,
  CN_HIGH_vs_POLE = CN_HIGH - POLE,
  CN_HIGH_vs_MSI = CN_HIGH - MSI,
  POLE_vs_Rest = POLE - (MSI + CN_LOW + CN_HIGH) / 3,
  MSI_vs_Rest = MSI - (POLE + CN_LOW + CN_HIGH) / 3,
  CN_LOW_vs_Rest = CN_LOW - (POLE + MSI + CN_HIGH) / 3,
  CN_HIGH_vs_Rest = CN_HIGH - (POLE + MSI + CN_LOW) / 3,
  levels = design
)

fit <- lmFit(expression_norm, design)
fit2 <- eBayes(contrasts.fit(fit, contrast_matrix), trend = TRUE, robust = TRUE)

annotate_results <- function(result_df) {
  result_df$gene_symbol <- safe_gene_symbols(result_df$ensembl_id, id_lookup)
  result_df
}

all_results <- list()
summary_results <- list()

for (contrast_name in colnames(contrast_matrix)) {
  result <- topTable(
    fit2, coef = contrast_name, number = Inf,
    adjust.method = "BH", sort.by = "P"
  )
  result$ensembl_id <- rownames(result)
  result <- annotate_results(result)
  result$Direction <- ifelse(result$logFC > 0, "Higher_in_first_group", "Lower_in_first_group")
  all_results[[contrast_name]] <- result
  
  deg <- result[result$adj.P.Val < 0.05 & abs(result$logFC) >= 1, , drop = FALSE]
  write.csv(deg, file.path(out_dir, paste0(contrast_name, "_Limma_DEGs.csv")), row.names = FALSE)
  
  summary_results[[contrast_name]] <- data.frame(
    Contrast = contrast_name,
    Total_DEGs = nrow(deg),
    ER = sum(deg$ensembl_id %in% module_genes$ER),
    PR = sum(deg$ensembl_id %in% module_genes$PR),
    AR = sum(deg$ensembl_id %in% module_genes$AR),
    ER_AR = sum(deg$ensembl_id %in% module_genes$ER_AR),
    ER_PR = sum(deg$ensembl_id %in% module_genes$ER_PR),
    PR_AR = sum(deg$ensembl_id %in% module_genes$PR_AR),
    ER_PR_AR = sum(deg$ensembl_id %in% module_genes$ER_PR_AR),
    stringsAsFactors = FALSE
  )
}

write.csv(do.call(rbind, summary_results),
          file.path(out_dir, "Limma_DEG_module_summary.csv"), row.names = FALSE)

# Omnibus F-test across the four subtype means.
f_test <- topTable(
  fit2,
  coef = c("POLE_vs_CN_LOW", "MSI_vs_CN_LOW", "CN_HIGH_vs_CN_LOW"),
  number = Inf, adjust.method = "BH", sort.by = "F"
)
f_test$ensembl_id <- rownames(f_test)
f_test <- annotate_results(f_test)
f_test_sig <- f_test[f_test$adj.P.Val < 0.05, , drop = FALSE]
write.csv(f_test_sig, file.path(out_dir, "Omnibus_subtype_F_test_DEGs.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# Wilcoxon sensitivity analysis (unadjusted, pooled rest groups)
# -----------------------------------------------------------------------------

contrast_groups <- list(
  POLE_vs_CN_LOW = list(g1 = sample_info$subtype == "POLE", g2 = sample_info$subtype == "CN_LOW"),
  MSI_vs_CN_LOW = list(g1 = sample_info$subtype == "MSI", g2 = sample_info$subtype == "CN_LOW"),
  CN_HIGH_vs_CN_LOW = list(g1 = sample_info$subtype == "CN_HIGH", g2 = sample_info$subtype == "CN_LOW"),
  POLE_vs_MSI = list(g1 = sample_info$subtype == "POLE", g2 = sample_info$subtype == "MSI"),
  CN_HIGH_vs_POLE = list(g1 = sample_info$subtype == "CN_HIGH", g2 = sample_info$subtype == "POLE"),
  CN_HIGH_vs_MSI = list(g1 = sample_info$subtype == "CN_HIGH", g2 = sample_info$subtype == "MSI"),
  POLE_vs_Rest = list(g1 = sample_info$subtype == "POLE", g2 = sample_info$subtype != "POLE"),
  MSI_vs_Rest = list(g1 = sample_info$subtype == "MSI", g2 = sample_info$subtype != "MSI"),
  CN_LOW_vs_Rest = list(g1 = sample_info$subtype == "CN_LOW", g2 = sample_info$subtype != "CN_LOW"),
  CN_HIGH_vs_Rest = list(g1 = sample_info$subtype == "CN_HIGH", g2 = sample_info$subtype != "CN_HIGH")
)

wilcox_summary <- list()
for (contrast_name in names(contrast_groups)) {
  g1 <- contrast_groups[[contrast_name]]$g1
  g2 <- contrast_groups[[contrast_name]]$g2
  pvals <- vapply(seq_len(nrow(expression_norm)), function(i) {
    wilcox.test(expression_norm[i, g1], expression_norm[i, g2], exact = FALSE)$p.value
  }, numeric(1))
  
  result <- data.frame(
    ensembl_id = rownames(expression_norm),
    logFC_mean = rowMeans(expression_norm[, g1, drop = FALSE]) -
      rowMeans(expression_norm[, g2, drop = FALSE]),
    wilcox_P = pvals,
    wilcox_FDR = p.adjust(pvals, method = "BH"),
    stringsAsFactors = FALSE
  )
  result <- annotate_results(result)
  deg <- result[result$wilcox_FDR < 0.05 & abs(result$logFC_mean) >= 1, , drop = FALSE]
  write.csv(deg, file.path(out_dir, paste0(contrast_name, "_Wilcoxon_sensitivity_DEGs.csv")), row.names = FALSE)
  
  limma_deg <- all_results[[contrast_name]]
  limma_deg <- limma_deg[limma_deg$adj.P.Val < 0.05 & abs(limma_deg$logFC) >= 1, , drop = FALSE]
  wilcox_summary[[contrast_name]] <- data.frame(
    Contrast = contrast_name,
    Limma_DEGs = nrow(limma_deg),
    Wilcoxon_DEGs = nrow(deg),
    Overlap = length(intersect(limma_deg$ensembl_id, deg$ensembl_id)),
    stringsAsFactors = FALSE
  )
}
write.csv(do.call(rbind, wilcox_summary),
          file.path(out_dir, "Limma_vs_Wilcoxon_sensitivity_summary.csv"), row.names = FALSE)

# Save the normalized expression matrix used in the analysis.
write.table(
  data.frame(Ensembl_ID = rownames(expression_norm), expression_norm, check.names = FALSE),
  file.path(out_dir, "Normalized_expression_matrix_log2.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

message("Analysis complete. Results written to: ", normalizePath(out_dir))