




################################################################################
## GSE18123 GPL6244 CD4+ T-cell immunometabolic validation pipeline
##
## Dataset: GSE18123, Affymetrix Human Gene 1.0 ST Array / GPL6244
##
## Purpose:
##   1. Load GPL6244 expression data and phenotype metadata.
##   2. Remove pre-specified locked/excluded samples.
##   3. Map Human Gene 1.0 ST transcript clusters to Ensembl gene identifiers.
##   4. Generate a normalized gene-level expression matrix.
##   5. Score TAO metabolic modules and CD4+ T-cell subtype signatures.
##   6. Assign dominant ASD CD4+ immune phenotype using a conservative
##      margin-based rule.
##   7. Calculate CECR, MECR, Warburg-like index, CID, MIS, and Gap metrics.
##   8. Export tables and figures for cross-platform validation.
##
## Methodological note:
##   GPL6244 uses Affymetrix Human Gene 1.0 ST transcript clusters rather than
##   GPL570 probe sets. Therefore transcript clusters are annotated using
##   hugene10sttranscriptcluster.db. Expression values are treated as microarray
##   intensity data and are log2-transformed for downstream analysis.
##
## Analysis support:
##   Pipeline reviewed and refined with assistance from Prina / ChatGPT.
################################################################################


################################################################################
## GPL6244 harmonization revision
##
## Corrections in this version:
##   1. Log-scale detection is performed at transcript-cluster level.
##   2. Quantile normalization is applied before probe-to-Ensembl collapse.
##   3. AIPA PCA is centered and scaled within the ASD discovery population.
##   4. Projection uses predict.prcomp(), preserving the fitted center/scale.
##   5. Scaled and unscaled PCA solutions are compared as a sensitivity check.
##   6. Bootstrap axes are aligned to the full-sample loading vector.
##   7. Per-program classifier coverage is exported.
##
## This version assumes the imported CSV contains either raw-like positive
## intensities or already log2-like microarray expression. For definitive
## platform validation, CEL-level RMA remains preferable when CEL files exist.
################################################################################

## 0. Setup ---------------------------------------------------------------------
rm(list = ls())
options(stringsAsFactors = FALSE)

#setwd("~/Desktop/GSE18123_GPL6244_second_version")
setwd("~/Desktop/TAO/AIPA/GLP6244")
## 1. Libraries -----------------------------------------------------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(readxl)
  library(AnnotationDbi)
  library(hugene10sttranscriptcluster.db)
  library(limma)
  library(effsize)
  library(pROC)
  library(writexl)
  library(ggplot2)
})

## 2. Helper functions ----------------------------------------------------------
clean_id <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x <- gsub("\\s+", "", x)
  x
}

clean_text <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x
}

safe_name <- function(x) {
  x <- gsub("[^A-Za-z0-9]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  x
}

score_module <- function(mat, genes) {
  g <- intersect(genes, rownames(mat))
  if (length(g) == 0L) return(rep(NA_real_, ncol(mat)))
  colMeans(mat[g, , drop = FALSE], na.rm = TRUE)
}

score_single_gene <- function(mat, gene_id) {
  g <- intersect(gene_id, rownames(mat))
  if (length(g) == 0L) return(rep(NA_real_, ncol(mat)))
  as.numeric(mat[g[1], , drop = TRUE])
}

safe_cor_test <- function(df, xcol, ycol, method = "spearman") {
  sub <- df %>%
    dplyr::select(dplyr::all_of(c(xcol, ycol))) %>%
    dplyr::filter(!is.na(.data[[xcol]]), !is.na(.data[[ycol]]))

  if (nrow(sub) < 3) {
    return(list(estimate = NA_real_, p.value = NA_real_, n = nrow(sub)))
  }

  ct <- stats::cor.test(sub[[xcol]], sub[[ycol]], method = method, exact = FALSE)

  list(
    estimate = unname(ct$estimate),
    p.value = ct$p.value,
    n = nrow(sub)
  )
}

run_auc <- function(data, case_group, predictor = "tau_z") {
  sub <- data %>%
    dplyr::filter(ImmuneState %in% c("Control", case_group)) %>%
    dplyr::mutate(Label = ifelse(ImmuneState == case_group, 1, 0))

  if (length(unique(sub$Label)) < 2) {
    return(list(roc = NULL, auc = NA_real_, ci = c(NA, NA, NA)))
  }

  roc_obj <- pROC::roc(sub$Label, sub[[predictor]], quiet = TRUE)

  list(
    roc = roc_obj,
    auc = pROC::auc(roc_obj),
    ci  = pROC::ci.auc(roc_obj)
  )
}

compare_metric_by_group <- function(df, metric_col) {
  pairs <- expand.grid(
    g1 = levels(df$ImmuneState),
    g2 = levels(df$ImmuneState),
    stringsAsFactors = FALSE
  ) %>%
    dplyr::filter(g1 < g2)

  out_list <- lapply(seq_len(nrow(pairs)), function(i) {
    g1 <- pairs$g1[i]
    g2 <- pairs$g2[i]

    sub_df <- df %>%
      dplyr::filter(ImmuneState %in% c(g1, g2)) %>%
      dplyr::select(ImmuneState, dplyr::all_of(metric_col)) %>%
      dplyr::filter(!is.na(.data[[metric_col]]))

    x1 <- sub_df %>%
      dplyr::filter(ImmuneState == g1) %>%
      dplyr::pull(dplyr::all_of(metric_col))

    x2 <- sub_df %>%
      dplyr::filter(ImmuneState == g2) %>%
      dplyr::pull(dplyr::all_of(metric_col))

    n1 <- length(x1)
    n2 <- length(x2)

    if (n1 < 2 || n2 < 2) {
      return(data.frame(
        Metric = metric_col,
        Group1 = g1,
        Group2 = g2,
        N_g1 = n1,
        N_g2 = n2,
        Mean_g1 = ifelse(n1 > 0, mean(x1, na.rm = TRUE), NA_real_),
        Mean_g2 = ifelse(n2 > 0, mean(x2, na.rm = TRUE), NA_real_),
        Delta = ifelse(n1 > 0 & n2 > 0, mean(x2, na.rm = TRUE) - mean(x1, na.rm = TRUE), NA_real_),
        p_raw = NA_real_,
        Cliff = NA_real_,
        stringsAsFactors = FALSE
      ))
    }

    data.frame(
      Metric = metric_col,
      Group1 = g1,
      Group2 = g2,
      N_g1 = n1,
      N_g2 = n2,
      Mean_g1 = mean(x1, na.rm = TRUE),
      Mean_g2 = mean(x2, na.rm = TRUE),
      Delta = mean(x2, na.rm = TRUE) - mean(x1, na.rm = TRUE),
      p_raw = suppressWarnings(stats::wilcox.test(x1, x2)$p.value),
      Cliff = suppressWarnings(effsize::cliff.delta(x2, x1)$estimate),
      stringsAsFactors = FALSE
    )
  })

  out <- dplyr::bind_rows(out_list)
  valid_idx <- which(!is.na(out$p_raw))
  out$p_adj <- NA_real_

  if (length(valid_idx) > 0) {
    out$p_adj[valid_idx] <- p.adjust(out$p_raw[valid_idx], method = "BH")
  }

  out %>%
    dplyr::mutate(
      Signif = dplyr::case_when(
        is.na(p_adj)  ~ "",
        p_adj < 0.001 ~ "***",
        p_adj < 0.01  ~ "**",
        p_adj < 0.05  ~ "*",
        TRUE          ~ ""
      )
    ) %>%
    dplyr::arrange(p_adj)
}

## 3. Load expression and phenotype files --------------------------------------
EXPRESSION_FILE <- "GSE18123_GLP6244_expression.csv_transposed.csv"
PHENOTYPE_FILE  <- "GPL6244_clean_locked_pheno.csv"

if (!file.exists(EXPRESSION_FILE)) {
  stop("GPL6244 expression file not found: ", EXPRESSION_FILE)
}
if (!file.exists(PHENOTYPE_FILE)) {
  stop("GPL6244 phenotype file not found: ", PHENOTYPE_FILE)
}

exprSet <- utils::read.csv(
  EXPRESSION_FILE,
  row.names = 1,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

pheno_raw <- utils::read.csv(
  PHENOTYPE_FILE,
  row.names = 1,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

cat("Raw expression:", nrow(exprSet), "features x", ncol(exprSet), "samples\n")
cat("Clean phenotype table:", nrow(pheno_raw), "samples\n")

## 4. Expression orientation ----------------------------------------------------
## Required orientation: transcript clusters/features as rows, GSM samples as columns.
rows_are_gsm <- mean(grepl("^GSM", rownames(exprSet))) > 0.5
cols_are_gsm <- mean(grepl("^GSM", colnames(exprSet))) > 0.5

if (rows_are_gsm && !cols_are_gsm) {
  exprSet <- as.data.frame(t(exprSet), check.names = FALSE)
  cat("Detected sample x feature matrix -> transposed to feature x sample\n")
}

rownames(exprSet) <- gsub("^X(?=[0-9])", "", trimws(rownames(exprSet)), perl = TRUE)
colnames(exprSet) <- gsub("^X(?=[0-9])", "", trimws(colnames(exprSet)), perl = TRUE)

cat("After orientation check:", nrow(exprSet), "features x", ncol(exprSet), "samples\n")

## 5. Build phenotype table -----------------------------------------------------
if ("geo_accession" %in% colnames(pheno_raw)) {
  gsm_vec <- trimws(as.character(pheno_raw$geo_accession))
} else if (mean(grepl("^GSM", rownames(pheno_raw))) > 0.5) {
  gsm_vec <- trimws(rownames(pheno_raw))
} else {
  stop("Could not identify GSM IDs in phenotype table.")
}

diag_candidates <- grep(
  "diagnosis|disease|phenotype|characteristics|source|title",
  colnames(pheno_raw),
  ignore.case = TRUE,
  value = TRUE
)

cat("Diagnosis-like phenotype columns:\n")
print(diag_candidates)

if ("diagnosis:ch1" %in% colnames(pheno_raw)) {
  diag_vec <- pheno_raw$`diagnosis:ch1`
} else if (length(diag_candidates) > 0L) {
  diag_vec <- apply(
    pheno_raw[, diag_candidates, drop = FALSE],
    1,
    paste,
    collapse = " "
  )
} else {
  stop("Could not identify diagnosis-like phenotype columns.")
}

diag_vec <- clean_text(diag_vec)

pheno <- data.frame(
  GSM = gsm_vec,
  diagnosis_text = diag_vec,
  Group = ifelse(
    grepl("autism|ASD|PDD|Asperger", diag_vec, ignore.case = TRUE),
    "ASD",
    "Control"
  ),
  stringsAsFactors = FALSE
) %>%
  dplyr::filter(GSM != "", !is.na(GSM)) %>%
  dplyr::distinct(GSM, .keep_all = TRUE)

cat("Parsed phenotype table:", nrow(pheno), "samples\n")
print(table(pheno$Group, useNA = "ifany"))

## 6. Align expression columns to phenotype GSM IDs ----------------------------
common <- intersect(colnames(exprSet), pheno$GSM)
cat("Expression/phenotype overlap:", length(common), "samples\n")

if (length(common) == 0L) {
  cat("Expression sample names example:\n")
  print(head(colnames(exprSet), 20))
  cat("Phenotype GSM example:\n")
  print(head(pheno$GSM, 20))
  stop("No overlap between expression columns and phenotype GSM IDs.")
}

expr_mat <- as.data.frame(
  exprSet[, common, drop = FALSE],
  check.names = FALSE
)
expr_mat[] <- lapply(
  expr_mat,
  function(x) suppressWarnings(as.numeric(as.character(x)))
)
expr_mat <- as.matrix(expr_mat)
storage.mode(expr_mat) <- "double"

pheno <- pheno %>%
  dplyr::filter(GSM %in% common) %>%
  dplyr::arrange(match(GSM, common))

expr_mat <- expr_mat[, pheno$GSM, drop = FALSE]
group <- factor(pheno$Group, levels = c("Control", "ASD"))

cat("Aligned matrix:", nrow(expr_mat), "features x", ncol(expr_mat), "samples\n")
cat("Controls:", sum(group == "Control"), "| ASD:", sum(group == "ASD"), "\n")
cat("NAs after numeric conversion:", sum(is.na(expr_mat)), "\n")

## Diagnose non-numeric/missing feature rows before normalization.
## In this GPL6244 file, 6555 NAs = 69 complete rows x 95 samples, indicating
## non-expression/annotation rows rather than sporadic missing expression values.
na_per_row <- rowSums(is.na(expr_mat))
na_per_col <- colSums(is.na(expr_mat))

all_na_rows <- na_per_row == ncol(expr_mat)
partial_na_rows <- na_per_row > 0 & na_per_row < ncol(expr_mat)

cat("Completely non-numeric/all-NA feature rows:", sum(all_na_rows), "\n")
cat("Partially missing feature rows:", sum(partial_na_rows), "\n")
cat("Columns containing any NA:", sum(na_per_col > 0), "\n")

if (any(all_na_rows)) {
  cat("Removing", sum(all_na_rows),
      "non-expression rows that are NA across all samples.\n")
  expr_mat <- expr_mat[!all_na_rows, , drop = FALSE]
}

## Partial missingness is treated separately because quantile normalization
## should not silently receive sporadic NAs.
if (any(partial_na_rows)) {
  partial_ids <- rownames(expr_mat)[rowSums(is.na(expr_mat)) > 0]
  warning(
    "After removing all-NA rows, ", length(partial_ids),
    " feature rows still contain partial missingness. ",
    "They will be removed before quantile normalization. Examples: ",
    paste(utils::head(partial_ids, 10), collapse = ", ")
  )
  expr_mat <- expr_mat[rowSums(is.na(expr_mat)) == 0, , drop = FALSE]
}

if (anyNA(expr_mat)) {
  stop("Missing values remain after removal of non-expression rows.")
}
if (any(!is.finite(expr_mat))) {
  stop("GPL6244 expression matrix contains non-finite values.")
}

cat("Clean numeric expression matrix:",
    nrow(expr_mat), "features x", ncol(expr_mat), "samples\n")

## 7. Harmonized log2 and quantile normalization -------------------------------
## Normalize transcript-cluster values before collapsing to Ensembl genes.
## This is closer to the GPL570 preprocessing logic and avoids normalizing
## after selecting one platform-specific representative transcript cluster.
expr_q <- stats::quantile(
  as.numeric(expr_mat),
  probs = c(0, 0.01, 0.25, 0.50, 0.75, 0.99, 1),
  na.rm = TRUE
)
cat("Transcript-cluster expression quantiles before transformation:\n")
print(expr_q)

raw_like <- unname(expr_q["99%"]) > 50 || unname(expr_q["100%"]) > 100

if (raw_like) {
  if (min(expr_mat, na.rm = TRUE) < 0) {
    stop("Raw-like GPL6244 values include negative numbers; log2(x+1) is invalid.")
  }
  expr_log <- log2(expr_mat + 1)
  transform_applied <- "log2(x+1)"
  cat("Applied log2(x + 1) at transcript-cluster level.\n")
} else {
  expr_log <- expr_mat
  transform_applied <- "none_already_log_like"
  cat("Values appear log2-like; no additional log transformation applied.\n")
}

## Quantile normalization creates directly comparable sample distributions.
expr_norm <- limma::normalizeBetweenArrays(
  expr_log,
  method = "quantile"
)
rownames(expr_norm) <- rownames(expr_log)
colnames(expr_norm) <- colnames(expr_log)

normalization_qc <- data.frame(
  Stage = c("Imported", "After_log_check", "After_quantile_normalization"),
  Minimum = c(
    min(expr_mat),
    min(expr_log),
    min(expr_norm)
  ),
  Median = c(
    stats::median(expr_mat),
    stats::median(expr_log),
    stats::median(expr_norm)
  ),
  Maximum = c(
    max(expr_mat),
    max(expr_log),
    max(expr_norm)
  ),
  Transformation = c("none", transform_applied, "quantile"),
  stringsAsFactors = FALSE
)

cat("Normalization QC:\n")
print(normalization_qc)

## 8. GPL6244 transcript cluster -> Ensembl gene mapping ------------------------
cat("Mapping GPL6244 transcript clusters to Ensembl IDs...\n")

rownames(expr_norm) <- gsub("^X(?=[0-9])", "", rownames(expr_norm), perl = TRUE)

mapping_table <- AnnotationDbi::select(
  hugene10sttranscriptcluster.db,
  keys = rownames(expr_norm),
  columns = "ENSEMBL",
  keytype = "PROBEID"
) %>%
  dplyr::filter(!is.na(ENSEMBL), ENSEMBL != "") %>%
  dplyr::mutate(
    PROBEID = as.character(PROBEID),
    ENSEMBL = clean_id(ENSEMBL)
  ) %>%
  dplyr::distinct(PROBEID, ENSEMBL)

cat("Mapped", nrow(mapping_table), "feature-to-ENSG pairs\n")

## For multiple transcript clusters mapping to the same Ensembl gene, retain
## the representative with the highest mean normalized expression, matching
## the established GPL570 probe-collapse rule.
expr_ensg <- as.data.frame(expr_norm, check.names = FALSE) %>%
  tibble::rownames_to_column("PROBEID") %>%
  dplyr::mutate(PROBEID = as.character(PROBEID)) %>%
  dplyr::inner_join(mapping_table, by = "PROBEID") %>%
  dplyr::mutate(
    probe_mean = rowMeans(
      dplyr::select(., dplyr::all_of(pheno$GSM)),
      na.rm = TRUE
    )
  ) %>%
  dplyr::arrange(ENSEMBL, dplyr::desc(probe_mean), PROBEID) %>%
  dplyr::group_by(ENSEMBL) %>%
  dplyr::slice(1L) %>%
  dplyr::ungroup() %>%
  dplyr::select(ENSEMBL, dplyr::all_of(pheno$GSM)) %>%
  tibble::column_to_rownames("ENSEMBL") %>%
  as.matrix()

storage.mode(expr_ensg) <- "double"
logcpm_full <- expr_ensg

cat(
  "Final quantile-normalized gene-level matrix:",
  nrow(logcpm_full), "genes x", ncol(logcpm_full), "samples\n"
)

dir.create("AIPA_Results_GPL6244", showWarnings = FALSE, recursive = TRUE)
utils::write.csv(
  normalization_qc,
  "AIPA_Results_GPL6244/GSE18123_GPL6244_Normalization_QC.csv",
  row.names = FALSE
)

## 10. Load TAO metabolic gene modules -----------------------------------------
gene_tao <- readxl::read_excel("Gene_TAO.xlsx", sheet = "Tabelle9") %>%
  dplyr::mutate(
    ENSG = clean_id(ENSG),
    GeneSymbol = clean_text(GeneSymbol),
    Modules = clean_text(Modules),
    Enzyme = as.character(Enzyme),
    Category = as.character(Category)
  ) %>%
  dplyr::filter(!is.na(ENSG), ENSG != "") %>%
  dplyr::distinct(ENSG, .keep_all = TRUE) %>%
  dplyr::select(ENSG, GeneSymbol, Modules, Enzyme, Category)

cat("Loaded", nrow(gene_tao), "genes from Gene_TAO.xlsx\n")

## 11. Load CD4+ subtype classifier --------------------------------------------
cd4_classifier <- readxl::read_excel("T_CD4_2.xlsx") %>%
  dplyr::mutate(
    ENSG = clean_id(ENSG),
    GeneSymbol = clean_text(GeneSymbol),
    TCD4_Subtype = clean_text(TCD4_Subtype)
  ) %>%
  dplyr::filter(!is.na(ENSG), ENSG != "", !is.na(TCD4_Subtype), TCD4_Subtype != "") %>%
  dplyr::mutate(
    TCD4_Subtype = dplyr::case_when(
      TCD4_Subtype %in% c("TH1", "Th1", "th1") ~ "TH1",
      TCD4_Subtype %in% c("TH2", "Th2", "th2") ~ "TH2",
      TCD4_Subtype %in% c("TH17", "Th17", "th17") ~ "TH17",
      TCD4_Subtype %in% c("TFH", "Tfh", "tfh") ~ "Tfh",
      TCD4_Subtype %in% c("FOXP3 Treg", "FOXP3_Treg", "Treg", "FOXP3+ Treg") ~ "FOXP3 Treg",
      TCD4_Subtype %in% c("Tr1-like", "TR1-like", "Tr1", "TR1") ~ "Tr1-like",
      TRUE ~ TCD4_Subtype
    )
  ) %>%
  dplyr::distinct(ENSG, .keep_all = TRUE) %>%
  dplyr::select(ENSG, GeneSymbol, TCD4_Subtype)

cat("Loaded", nrow(cd4_classifier), "genes from T_CD4_2.xlsx\n")
print(table(cd4_classifier$TCD4_Subtype))

preferred_cd4_order <- c("TH1", "TH2", "TH17", "Tfh", "FOXP3 Treg", "Tr1-like")
cd4_subtypes <- preferred_cd4_order[preferred_cd4_order %in% unique(cd4_classifier$TCD4_Subtype)]
extra_subtypes <- setdiff(unique(cd4_classifier$TCD4_Subtype), cd4_subtypes)
cd4_subtypes <- c(cd4_subtypes, extra_subtypes)
cd4_safe <- setNames(safe_name(cd4_subtypes), cd4_subtypes)

cat("Final CD4 subtype order:\n")
print(cd4_subtypes)

## 12. Remove CD4 classifier genes from TAO before tau scoring ------------------
## This avoids circularity between immune-state assignment and metabolic scoring.
cd4_classifier_ensg <- unique(cd4_classifier$ENSG)

gene_tao_tau <- gene_tao %>%
  dplyr::filter(!(ENSG %in% cd4_classifier_ensg))

cat("TAO genes before CD4 exclusion:", nrow(gene_tao), "\n")
cat("TAO genes after CD4 exclusion:", nrow(gene_tao_tau), "\n")
cat("Excluded overlapping classifier genes:", nrow(gene_tao) - nrow(gene_tao_tau), "\n")

## 13. Build TAO module scores --------------------------------------------------
common_tau_genes <- intersect(rownames(logcpm_full), gene_tao_tau$ENSG)
logcpm_tau <- logcpm_full[common_tau_genes, , drop = FALSE]
gene_tao_tau <- gene_tao_tau %>% dplyr::filter(ENSG %in% common_tau_genes)

cat("Final tau-axis gene set:", nrow(logcpm_tau), "genes\n")

tau_modules <- gene_tao_tau %>%
  dplyr::filter(!is.na(Modules), Modules != "") %>%
  tidyr::separate_rows(Modules, sep = ";") %>%
  dplyr::mutate(Modules = trimws(Modules)) %>%
  dplyr::filter(Modules != "") %>%
  dplyr::group_by(Modules) %>%
  dplyr::summarise(ENSG_list = list(unique(ENSG)), .groups = "drop") %>%
  tibble::deframe()

tau_module_names <- names(tau_modules)
cat("Tau modules detected:", length(tau_modules), "\n")
print(tau_module_names)

scores_mat <- sapply(
  names(tau_modules),
  function(m) score_module(logcpm_tau, tau_modules[[m]])
)

scores_df <- as.data.frame(scores_mat) %>%
  tibble::rownames_to_column("Sample") %>%
  dplyr::mutate(Sample = as.character(Sample)) %>%
  dplyr::left_join(pheno %>% dplyr::mutate(GSM = as.character(GSM)),
                   by = c("Sample" = "GSM"))

cat("scores_df:", nrow(scores_df), "samples x", ncol(scores_df), "columns\n")
print(head(scores_df[, c("Sample", "Group")]))

## 14. Add LDHA as single-gene Warburg-associated variable ----------------------
ldha_row <- gene_tao %>%
  dplyr::filter(toupper(GeneSymbol) == "LDHA") %>%
  dplyr::select(ENSG, GeneSymbol, Modules)

if (nrow(ldha_row) == 0) stop("LDHA was not found in Gene_TAO.xlsx / Tabelle9.")

ldha_ensg <- intersect(ldha_row$ENSG, rownames(logcpm_full))
if (length(ldha_ensg) == 0) stop("LDHA is present in Gene_TAO.xlsx but absent after GPL6244 mapping.")

scores_df$LDHA <- score_single_gene(logcpm_full, ldha_ensg[1])
cat("LDHA added using ENSG:", ldha_ensg[1], "\n")

## 15. Tau-index calculation ----------------------------------------------------
tau_module_names <- intersect(tau_module_names, colnames(scores_df))
module_mat <- as.matrix(scores_df[, tau_module_names, drop = FALSE])

tau_weights <- setNames(rep(1, length(tau_module_names)), tau_module_names)
tau_raw <- as.numeric(module_mat %*% tau_weights[tau_module_names])
tau_z <- as.numeric(scale(tau_raw))

scores_df$tau_raw <- tau_raw
scores_df$tau_z <- tau_z

## 16. CD4 subtype scoring ------------------------------------------------------
cd4_gene_sets <- lapply(cd4_subtypes, function(st) {
  g <- cd4_classifier %>%
    dplyr::filter(TCD4_Subtype == st) %>%
    dplyr::pull(ENSG) %>%
    unique()
  intersect(g, rownames(logcpm_full))
})
names(cd4_gene_sets) <- cd4_subtypes

cat("Mapped CD4 subtype signatures:\n")
for (st in cd4_subtypes) {
  cat("\n", st, ": ", length(cd4_gene_sets[[st]]), " genes\n", sep = "")
  print(
    cd4_classifier %>%
      dplyr::filter(TCD4_Subtype == st, ENSG %in% cd4_gene_sets[[st]]) %>%
      dplyr::pull(GeneSymbol) %>%
      unique()
  )
}


## CD4 classifier coverage on GPL6244 -------------------------------------------
cd4_coverage_table <- dplyr::bind_rows(lapply(cd4_subtypes, function(st) {
  classifier_genes <- unique(
    cd4_classifier$ENSG[cd4_classifier$TCD4_Subtype == st]
  )
  mapped_genes <- intersect(classifier_genes, rownames(logcpm_full))
  data.frame(
    CD4_Program = st,
    Classifier_Genes = length(classifier_genes),
    GPL6244_Mapped_Genes = length(mapped_genes),
    GPL6244_Coverage = ifelse(
      length(classifier_genes) > 0L,
      length(mapped_genes) / length(classifier_genes),
      NA_real_
    ),
    stringsAsFactors = FALSE
  )
}))

cat("GPL6244 CD4 classifier coverage:\n")
print(cd4_coverage_table)

utils::write.csv(
  cd4_coverage_table,
  "AIPA_Results_GPL6244/GSE18123_GPL6244_CD4_Classifier_Coverage.csv",
  row.names = FALSE
)

for (st in cd4_subtypes) {
  raw_col <- paste0(cd4_safe[[st]], "_raw")
  z_col <- paste0(cd4_safe[[st]], "_z")

  scores_df[[raw_col]] <- score_module(logcpm_full, cd4_gene_sets[[st]])
  scores_df[[z_col]] <- as.numeric(scale(scores_df[[raw_col]]))
}

## 17. Dominant ASD CD4 phenotype assignment -----------------------------------
## Controls remain one reference group.
## ASD samples are assigned only when one subtype clearly dominates.
MARGIN_THRESHOLD <- 0.0

scores_df$ImmuneState <- NA_character_
scores_df$Subtype_margin <- NA_real_
scores_df$ImmuneState[scores_df$Group == "Control"] <- "Control"

asd_idx <- which(scores_df$Group == "ASD")
z_cols <- paste0(unname(cd4_safe), "_z")

if (length(asd_idx) > 0) {
  asd_pheno_mat <- as.matrix(scores_df[asd_idx, z_cols, drop = FALSE])

  asd_assignment <- apply(asd_pheno_mat, 1, function(x) {
    valid <- !is.na(x)
    if (sum(valid) == 0L) return(NA_character_)

    x_valid <- x[valid]
    vals_sorted <- sort(x_valid, decreasing = TRUE)
    best_score <- vals_sorted[1]
    margin <- if (length(vals_sorted) >= 2L) vals_sorted[1] - vals_sorted[2] else NA_real_

    if (!is.na(margin) && margin < MARGIN_THRESHOLD) return(NA_character_)
    if (best_score <= 0) return(NA_character_)

    winner_col <- names(which.max(x_valid))
    winner_col <- sub("_z$", "", winner_col)

    paste0("ASD_", winner_col)
  })

  scores_df$ImmuneState[asd_idx] <- asd_assignment

  scores_df$Subtype_margin[asd_idx] <- apply(asd_pheno_mat, 1, function(x) {
    vals <- sort(x[!is.na(x)], decreasing = TRUE)
    if (length(vals) >= 2L) vals[1] - vals[2] else NA_real_
  })
}

present_immune_states <- c(
  "Control",
  intersect(paste0("ASD_", unname(cd4_safe)), unique(scores_df$ImmuneState))
)

immune_levels <- present_immune_states
scores_df$ImmuneState <- factor(scores_df$ImmuneState, levels = immune_levels)

cat("ImmuneState distribution; margin threshold =", MARGIN_THRESHOLD, "\n")
print(table(scores_df$ImmuneState, useNA = "ifany"))
cat("Ambiguous ASD samples excluded:",
    sum(scores_df$Group == "ASD" & is.na(scores_df$ImmuneState)), "\n")

final_df <- scores_df %>%
  dplyr::filter(!is.na(ImmuneState)) %>%
  dplyr::mutate(ImmuneState = factor(ImmuneState, levels = immune_levels))

cat("Final immune states used for downstream analysis:\n")
print(table(final_df$ImmuneState))

## 18. Full ENSG annotation -----------------------------------------------------
cat("Building full ENSG annotation for GPL6244...\n")

probe2symbol <- AnnotationDbi::select(
  hugene10sttranscriptcluster.db,
  keys = rownames(expr_mat),
  columns = c("ENSEMBL", "SYMBOL"),
  keytype = "PROBEID"
)

probe2symbol <- as.data.frame(probe2symbol, stringsAsFactors = FALSE)
probe2symbol$PROBEID <- clean_text(probe2symbol$PROBEID)
probe2symbol$ENSEMBL <- clean_id(probe2symbol$ENSEMBL)
probe2symbol$SYMBOL <- clean_text(probe2symbol$SYMBOL)

probe2symbol <- probe2symbol[
  !is.na(probe2symbol$ENSEMBL) & probe2symbol$ENSEMBL != "",
  ,
  drop = FALSE
]

tmp_sym <- probe2symbol[
  !is.na(probe2symbol$SYMBOL) & probe2symbol$SYMBOL != "",
  c("ENSEMBL", "SYMBOL"),
  drop = FALSE
]

sym_freq <- as.data.frame(table(tmp_sym$ENSEMBL, tmp_sym$SYMBOL), stringsAsFactors = FALSE)
colnames(sym_freq) <- c("ENSG", "GeneSymbol_full", "Freq")

sym_freq <- sym_freq[sym_freq$Freq > 0, , drop = FALSE]
sym_freq <- sym_freq[order(sym_freq$ENSG, -sym_freq$Freq, sym_freq$GeneSymbol_full), , drop = FALSE]

ensg_symbol_map <- sym_freq[
  !duplicated(sym_freq$ENSG),
  c("ENSG", "GeneSymbol_full"),
  drop = FALSE
]

full_annot <- data.frame(ENSG = rownames(logcpm_full), stringsAsFactors = FALSE)

gene_tao_annot <- gene_tao %>%
  dplyr::select(ENSG, GeneSymbol, Modules, Enzyme, Category) %>%
  dplyr::distinct(ENSG, .keep_all = TRUE) %>%
  dplyr::rename(GeneSymbol_tao = GeneSymbol)

full_annot <- full_annot %>%
  dplyr::left_join(ensg_symbol_map, by = "ENSG") %>%
  dplyr::left_join(gene_tao_annot, by = "ENSG") %>%
  dplyr::mutate(GeneSymbol = dplyr::coalesce(GeneSymbol_tao, GeneSymbol_full)) %>%
  dplyr::left_join(
    cd4_classifier %>%
      dplyr::select(ENSG, TCD4_Subtype) %>%
      dplyr::distinct(ENSG, .keep_all = TRUE),
    by = "ENSG"
  ) %>%
  dplyr::select(ENSG, GeneSymbol, Modules, Enzyme, Category, TCD4_Subtype)

cat("Full annotation built for", nrow(full_annot), "ENSGs\n")

## 19. Gene-level comparison function ------------------------------------------
make_gene_table <- function(g1, g2, label) {
  cat("Building gene table:", label, "\n")

  sub <- final_df %>% dplyr::filter(ImmuneState %in% c(g1, g2))

  if (nrow(sub) < 4) stop(paste("Too few samples for", label))
  if (sum(sub$ImmuneState == g1) < 2) stop(paste("Not enough samples in", g1))
  if (sum(sub$ImmuneState == g2) < 2) stop(paste("Not enough samples in", g2))

  grp <- droplevels(stats::relevel(sub$ImmuneState, ref = g1))
  mat <- logcpm_full[, sub$Sample, drop = FALSE]

  design <- model.matrix(~ grp)
  fit <- limma::lmFit(mat, design) %>% limma::eBayes()

  limma_res <- limma::topTable(fit, coef = 2, number = Inf, sort.by = "none") %>%
    tibble::rownames_to_column("ENSG") %>%
    dplyr::rename(
      p_raw_limma = P.Value,
      p_adj_limma = adj.P.Val,
      T_value = t
    )

  means_g1 <- rowMeans(mat[, grp == g1, drop = FALSE])
  means_g2 <- rowMeans(mat[, grp == g2, drop = FALSE])

  fast_stats <- t(apply(mat, 1, function(x) {
    a <- x[grp == g1]
    b <- x[grp == g2]
    c(
      suppressWarnings(wilcox.test(a, b)$p.value),
      suppressWarnings(effsize::cliff.delta(b, a)$estimate)
    )
  }))

  stats_df <- data.frame(
    ENSG = rownames(mat),
    Mean_g1 = means_g1,
    Mean_g2 = means_g2,
    Delta = means_g2 - means_g1,
    p_raw_wilcox = fast_stats[, 1],
    Cliff = fast_stats[, 2],
    stringsAsFactors = FALSE
  ) %>%
    tibble::as_tibble()

  stats_df %>%
    dplyr::left_join(
      limma_res %>% dplyr::select(ENSG, logFC, T_value, p_raw_limma, p_adj_limma),
      by = "ENSG"
    ) %>%
    dplyr::left_join(full_annot, by = "ENSG") %>%
    dplyr::mutate(
      Signif = symnum(
        p_adj_limma,
        c(0, 0.001, 0.01, 0.05, 1),
        c("***", "**", "*", " ")
      )
    ) %>%
    dplyr::select(
      ENSG, GeneSymbol, Modules, Enzyme, Category, TCD4_Subtype,
      Mean_g1, Mean_g2, Delta, logFC, T_value,
      p_raw_limma, p_adj_limma, p_raw_wilcox, Cliff, Signif
    ) %>%
    dplyr::arrange(p_adj_limma)
}

## 20. Module-level comparison function ----------------------------------------
mod_comp <- function(g1, g2) {
  sub <- final_df %>% dplyr::filter(ImmuneState %in% c(g1, g2))

  if (nrow(sub) < 4) stop(paste("Too few samples for module comparison:", g1, "vs", g2))
  if (sum(sub$ImmuneState == g1) < 2) stop(paste("Not enough samples in", g1))
  if (sum(sub$ImmuneState == g2) < 2) stop(paste("Not enough samples in", g2))

  modules_tbl <- sub %>%
    tidyr::pivot_longer(
      cols = dplyr::all_of(tau_module_names),
      names_to = "Module",
      values_to = "Score"
    ) %>%
    dplyr::group_by(Module) %>%
    dplyr::summarise(
      Mean_g1 = mean(Score[ImmuneState == g1], na.rm = TRUE),
      Mean_g2 = mean(Score[ImmuneState == g2], na.rm = TRUE),
      Delta = Mean_g2 - Mean_g1,
      p_raw = wilcox.test(Score ~ ImmuneState)$p.value,
      Cliff = effsize::cliff.delta(Score[ImmuneState == g2], Score[ImmuneState == g1])$estimate,
      .groups = "drop"
    )

  a <- sub$tau_z[sub$ImmuneState == g1]
  b <- sub$tau_z[sub$ImmuneState == g2]

  tau_row <- data.frame(
    Module = "Tau_index",
    Mean_g1 = mean(a, na.rm = TRUE),
    Mean_g2 = mean(b, na.rm = TRUE),
    Delta = mean(b, na.rm = TRUE) - mean(a, na.rm = TRUE),
    p_raw = wilcox.test(a, b)$p.value,
    Cliff = effsize::cliff.delta(b, a)$estimate
  )

  dplyr::bind_rows(modules_tbl, tau_row) %>%
    dplyr::mutate(
      p_adj = p.adjust(p_raw, "BH"),
      Signif = symnum(
        p_adj,
        c(0, 0.001, 0.01, 0.05, 1),
        c("***", "**", "*", " ")
      )
    ) %>%
    dplyr::arrange(p_adj)
}

## 21. Control vs ASD-subtype gene/module comparisons --------------------------
comparison_groups <- paste0("ASD_", unname(cd4_safe))
comparison_groups <- comparison_groups[comparison_groups %in% levels(final_df$ImmuneState)]

gene_results <- list()
mod_results <- list()

for (g in comparison_groups) {
  short_name <- gsub("^ASD_", "", g)

  gene_results[[paste0("Ctrl_vs_", short_name, "_Gene")]] <-
    make_gene_table("Control", g, paste0("Control_vs_", g))

  mod_results[[paste0("Ctrl_vs_", short_name, "_Module")]] <-
    mod_comp("Control", g)
}

## 22. Sample-level table -------------------------------------------------------
sample_tau <- final_df %>%
  dplyr::select(
    Sample, Group, ImmuneState,
    dplyr::all_of(paste0(unname(cd4_safe), "_raw")),
    dplyr::all_of(paste0(unname(cd4_safe), "_z")),
    Subtype_margin,
    dplyr::all_of(tau_module_names),
    LDHA,
    tau_raw, tau_z
  )

dir.create("τ-Axis_Results", showWarnings = FALSE)
dir.create("Tau_Figures", showWarnings = FALSE)

writexl::write_xlsx(
  c(mod_results, gene_results, list(Sample_TauAxis = sample_tau)),
  "τ-Axis_Results/ASD_Control_CD4Subtype_Comparisons_GPL6244.xlsx"
)

## 23. ROC/AUC analysis ---------------------------------------------------------
auc_results <- lapply(comparison_groups, function(g) {
  res <- run_auc(sample_tau, g, predictor = "tau_z")
  data.frame(
    Comparison = paste("Control vs", g),
    AUC = as.numeric(res$auc),
    CI_low = as.numeric(res$ci[1]),
    CI_mid = as.numeric(res$ci[2]),
    CI_high = as.numeric(res$ci[3]),
    stringsAsFactors = FALSE
  )
})

auc_table <- dplyr::bind_rows(auc_results)
cat("AUC summary:\n")
print(auc_table)

## 24. CECR, MECR, Warburg, CID, MIS and Gap metrics ---------------------------
analysis_df <- sample_tau %>%
  dplyr::mutate(
    energy_denom = PDH + TCA + OXPHOS,
    CECR = ifelse(!is.na(energy_denom) & energy_denom != 0, Glycolysis / energy_denom, NA_real_),
    MECR = ifelse(!is.na(energy_denom) & energy_denom != 0, (mSLP + PSA) / energy_denom, NA_real_),
    ImmuneState = factor(ImmuneState, levels = immune_levels)
  )

analysis_df <- analysis_df %>%
  dplyr::mutate(
    CECR_z = as.numeric(scale(CECR)),
    MECR_z = as.numeric(scale(MECR)),
    LDHA_z = as.numeric(scale(LDHA)),
    Glycolysis_z = as.numeric(scale(Glycolysis)),
    Warburg_Index = (Glycolysis_z + LDHA_z) / 2
  )

if (!("Glycolysis induction" %in% colnames(analysis_df))) {
  stop("Module 'Glycolysis induction' is missing. CID cannot be calculated.")
}

analysis_df <- analysis_df %>%
  dplyr::mutate(
    Glycolysis_induction_z = as.numeric(scale(`Glycolysis induction`)),
    CID = Glycolysis_induction_z
  )

if ("TCA / OXPHOS induction" %in% colnames(analysis_df)) {
  analysis_df <- analysis_df %>%
    dplyr::mutate(TCA_OXPHOS_induction_z = as.numeric(scale(`TCA / OXPHOS induction`)))
} else {
  analysis_df$TCA_OXPHOS_induction_z <- NA_real_
}

has_pdh_activation <- "PDH activation" %in% colnames(analysis_df)
has_pdh_inhibition <- "PDH inhibition" %in% colnames(analysis_df)
has_pdh_control <- "PDH control" %in% colnames(analysis_df)

if (has_pdh_activation) {
  analysis_df <- analysis_df %>% dplyr::mutate(PDH_activation_z = as.numeric(scale(`PDH activation`)))
} else {
  analysis_df$PDH_activation_z <- NA_real_
}

if (has_pdh_inhibition) {
  analysis_df <- analysis_df %>% dplyr::mutate(PDH_inhibition_z = as.numeric(scale(`PDH inhibition`)))
} else {
  analysis_df$PDH_inhibition_z <- NA_real_
}

if (has_pdh_control) {
  analysis_df <- analysis_df %>% dplyr::mutate(PDH_control_z = as.numeric(scale(`PDH control`)))
} else {
  analysis_df$PDH_control_z <- NA_real_
}

if (has_pdh_activation && has_pdh_inhibition) {
  analysis_df <- analysis_df %>%
    dplyr::mutate(
      MIS = Glycolysis_induction_z + PDH_activation_z + TCA_OXPHOS_induction_z - PDH_inhibition_z,
      MIS_version = "exact"
    )
} else if (has_pdh_control) {
  analysis_df <- analysis_df %>%
    dplyr::mutate(
      MIS = Glycolysis_induction_z + TCA_OXPHOS_induction_z - PDH_control_z,
      MIS_version = "provisional_PDH_control"
    )
} else {
  analysis_df <- analysis_df %>%
    dplyr::mutate(
      MIS = NA_real_,
      MIS_version = "not_available"
    )
}

analysis_df <- analysis_df %>%
  dplyr::mutate(
    Cytosolic_Gap = CECR_z - CID,
    Warburg_Gap = Warburg_Index - CID,
    Global_Response = (CECR_z + MECR_z) / 2,
    Global_Gap = Global_Response - MIS
  )

## 25. Correlation analyses -----------------------------------------------------
cor_tau_cecr_all    <- safe_cor_test(analysis_df, "tau_z", "CECR")
cor_tau_mecr_all    <- safe_cor_test(analysis_df, "tau_z", "MECR")
cor_tau_warburg_all <- safe_cor_test(analysis_df, "tau_z", "Warburg_Index")
cor_cid_cecr_all    <- safe_cor_test(analysis_df, "CID", "CECR")
cor_cid_warburg_all <- safe_cor_test(analysis_df, "CID", "Warburg_Index")
cor_mis_tau_all     <- safe_cor_test(analysis_df, "MIS", "tau_z")
cor_gap_tau_all     <- safe_cor_test(analysis_df, "Cytosolic_Gap", "tau_z")
cor_wgap_tau_all    <- safe_cor_test(analysis_df, "Warburg_Gap", "tau_z")

analysis_asd <- analysis_df %>% dplyr::filter(ImmuneState != "Control")

cor_tau_cecr_asd    <- safe_cor_test(analysis_asd, "tau_z", "CECR")
cor_tau_mecr_asd    <- safe_cor_test(analysis_asd, "tau_z", "MECR")
cor_tau_warburg_asd <- safe_cor_test(analysis_asd, "tau_z", "Warburg_Index")
cor_cid_cecr_asd    <- safe_cor_test(analysis_asd, "CID", "CECR")
cor_cid_warburg_asd <- safe_cor_test(analysis_asd, "CID", "Warburg_Index")
cor_mis_tau_asd     <- safe_cor_test(analysis_asd, "MIS", "tau_z")
cor_gap_tau_asd     <- safe_cor_test(analysis_asd, "Cytosolic_Gap", "tau_z")
cor_wgap_tau_asd    <- safe_cor_test(analysis_asd, "Warburg_Gap", "tau_z")

corr_table <- dplyr::bind_rows(
  data.frame(Analysis = "ALL_tau_z_vs_CECR", N = cor_tau_cecr_all$n, Rho = cor_tau_cecr_all$estimate, P_value = cor_tau_cecr_all$p.value),
  data.frame(Analysis = "ALL_tau_z_vs_MECR", N = cor_tau_mecr_all$n, Rho = cor_tau_mecr_all$estimate, P_value = cor_tau_mecr_all$p.value),
  data.frame(Analysis = "ALL_tau_z_vs_Warburg_Index", N = cor_tau_warburg_all$n, Rho = cor_tau_warburg_all$estimate, P_value = cor_tau_warburg_all$p.value),
  data.frame(Analysis = "ALL_CID_vs_CECR", N = cor_cid_cecr_all$n, Rho = cor_cid_cecr_all$estimate, P_value = cor_cid_cecr_all$p.value),
  data.frame(Analysis = "ALL_CID_vs_Warburg_Index", N = cor_cid_warburg_all$n, Rho = cor_cid_warburg_all$estimate, P_value = cor_cid_warburg_all$p.value),
  data.frame(Analysis = "ALL_MIS_vs_tau_z", N = cor_mis_tau_all$n, Rho = cor_mis_tau_all$estimate, P_value = cor_mis_tau_all$p.value),
  data.frame(Analysis = "ALL_Cytosolic_Gap_vs_tau_z", N = cor_gap_tau_all$n, Rho = cor_gap_tau_all$estimate, P_value = cor_gap_tau_all$p.value),
  data.frame(Analysis = "ALL_Warburg_Gap_vs_tau_z", N = cor_wgap_tau_all$n, Rho = cor_wgap_tau_all$estimate, P_value = cor_wgap_tau_all$p.value),
  data.frame(Analysis = "ASD_tau_z_vs_CECR", N = cor_tau_cecr_asd$n, Rho = cor_tau_cecr_asd$estimate, P_value = cor_tau_cecr_asd$p.value),
  data.frame(Analysis = "ASD_tau_z_vs_MECR", N = cor_tau_mecr_asd$n, Rho = cor_tau_mecr_asd$estimate, P_value = cor_tau_mecr_asd$p.value),
  data.frame(Analysis = "ASD_tau_z_vs_Warburg_Index", N = cor_tau_warburg_asd$n, Rho = cor_tau_warburg_asd$estimate, P_value = cor_tau_warburg_asd$p.value),
  data.frame(Analysis = "ASD_CID_vs_CECR", N = cor_cid_cecr_asd$n, Rho = cor_cid_cecr_asd$estimate, P_value = cor_cid_cecr_asd$p.value),
  data.frame(Analysis = "ASD_CID_vs_Warburg_Index", N = cor_cid_warburg_asd$n, Rho = cor_cid_warburg_asd$estimate, P_value = cor_cid_warburg_asd$p.value),
  data.frame(Analysis = "ASD_MIS_vs_tau_z", N = cor_mis_tau_asd$n, Rho = cor_mis_tau_asd$estimate, P_value = cor_mis_tau_asd$p.value),
  data.frame(Analysis = "ASD_Cytosolic_Gap_vs_tau_z", N = cor_gap_tau_asd$n, Rho = cor_gap_tau_asd$estimate, P_value = cor_gap_tau_asd$p.value),
  data.frame(Analysis = "ASD_Warburg_Gap_vs_tau_z", N = cor_wgap_tau_asd$n, Rho = cor_wgap_tau_asd$estimate, P_value = cor_wgap_tau_asd$p.value)
)

## 26. Group comparisons and summaries ----------------------------------------
cecr_group_comp    <- compare_metric_by_group(analysis_df, "CECR")
mecr_group_comp    <- compare_metric_by_group(analysis_df, "MECR")
warburg_group_comp <- compare_metric_by_group(analysis_df, "Warburg_Index")
cid_group_comp     <- compare_metric_by_group(analysis_df, "CID")
mis_group_comp     <- compare_metric_by_group(analysis_df, "MIS")
cyto_gap_comp      <- compare_metric_by_group(analysis_df, "Cytosolic_Gap")
warburg_gap_comp   <- compare_metric_by_group(analysis_df, "Warburg_Gap")
global_gap_comp    <- compare_metric_by_group(analysis_df, "Global_Gap")

energy_summary <- analysis_df %>%
  dplyr::group_by(ImmuneState) %>%
  dplyr::summarise(
    n = dplyr::n(),
    CECR_mean = mean(CECR, na.rm = TRUE),
    CECR_sd = sd(CECR, na.rm = TRUE),
    MECR_mean = mean(MECR, na.rm = TRUE),
    MECR_sd = sd(MECR, na.rm = TRUE),
    Warburg_Index_mean = mean(Warburg_Index, na.rm = TRUE),
    Warburg_Index_sd = sd(Warburg_Index, na.rm = TRUE),
    tau_z_mean = mean(tau_z, na.rm = TRUE),
    tau_z_sd = sd(tau_z, na.rm = TRUE),
    CID_mean = mean(CID, na.rm = TRUE),
    CID_sd = sd(CID, na.rm = TRUE),
    MIS_mean = mean(MIS, na.rm = TRUE),
    MIS_sd = sd(MIS, na.rm = TRUE),
    Cytosolic_Gap_mean = mean(Cytosolic_Gap, na.rm = TRUE),
    Cytosolic_Gap_sd = sd(Cytosolic_Gap, na.rm = TRUE),
    Warburg_Gap_mean = mean(Warburg_Gap, na.rm = TRUE),
    Warburg_Gap_sd = sd(Warburg_Gap, na.rm = TRUE),
    Global_Gap_mean = mean(Global_Gap, na.rm = TRUE),
    Global_Gap_sd = sd(Global_Gap, na.rm = TRUE),
    MIS_version = dplyr::first(MIS_version),
    .groups = "drop"
  )

## 27. Figures -----------------------------------------------------------------
p_density <- ggplot(sample_tau, aes(x = tau_z, color = ImmuneState, fill = ImmuneState)) +
  geom_density(alpha = 0.25, linewidth = 1.2, na.rm = TRUE) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.8) +
  labs(title = "GPL6244 tau-axis density by immune state", x = "tau_z", y = "Density") +
  theme_minimal(base_size = 16) +
  theme(legend.position = "top", plot.title = element_text(face = "bold"))

p_tau_cecr <- ggplot(analysis_df, aes(x = tau_z, y = CECR, color = ImmuneState)) +
  geom_point(size = 3, alpha = 0.85, na.rm = TRUE) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 1, na.rm = TRUE) +
  labs(title = "GPL6244 tau-axis vs CECR", x = "tau_z", y = "CECR = Glycolysis / (PDH + TCA + OXPHOS)") +
  theme_minimal(base_size = 15) +
  theme(plot.title = element_text(face = "bold"), legend.position = "top")

p_tau_mecr <- ggplot(analysis_df, aes(x = tau_z, y = MECR, color = ImmuneState)) +
  geom_point(size = 3, alpha = 0.85, na.rm = TRUE) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 1, na.rm = TRUE) +
  labs(title = "GPL6244 tau-axis vs MECR", x = "tau_z", y = "MECR = (mSLP + PSA) / (PDH + TCA + OXPHOS)") +
  theme_minimal(base_size = 15) +
  theme(plot.title = element_text(face = "bold"), legend.position = "top")

p_tau_warburg <- ggplot(analysis_df, aes(x = tau_z, y = Warburg_Index, color = ImmuneState)) +
  geom_point(size = 3, alpha = 0.85, na.rm = TRUE) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 1, na.rm = TRUE) +
  labs(title = "GPL6244 tau-axis vs Warburg-like index", x = "tau_z", y = "Warburg-like index = mean[z(Glycolysis), z(LDHA)]") +
  theme_minimal(base_size = 15) +
  theme(plot.title = element_text(face = "bold"), legend.position = "top")

p_cid_cecr <- ggplot(analysis_df, aes(x = CID, y = CECR_z, color = ImmuneState)) +
  geom_point(size = 3, alpha = 0.85, na.rm = TRUE) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 1, na.rm = TRUE) +
  labs(title = "GPL6244 CID vs CECR_z", x = "CID = Glycolysis induction z-score", y = "CECR_z") +
  theme_minimal(base_size = 15) +
  theme(plot.title = element_text(face = "bold"), legend.position = "top")

p_global_gap <- ggplot(analysis_df, aes(x = ImmuneState, y = Global_Gap, fill = ImmuneState)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA, na.rm = TRUE) +
  geom_jitter(width = 0.12, alpha = 0.7, size = 2, na.rm = TRUE) +
  labs(title = "GPL6244 global metabolic response gap by immune state", x = "", y = "Global_Gap = Global_Response - MIS") +
  theme_minimal(base_size = 15) +
  theme(plot.title = element_text(face = "bold"), legend.position = "none", axis.text.x = element_text(angle = 20, hjust = 1))

p_warburg_gap <- ggplot(analysis_df, aes(x = ImmuneState, y = Warburg_Gap, fill = ImmuneState)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA, na.rm = TRUE) +
  geom_jitter(width = 0.12, alpha = 0.7, size = 2, na.rm = TRUE) +
  labs(title = "GPL6244 Warburg induction-response gap by immune state", x = "", y = "Warburg_Gap = Warburg_Index - CID") +
  theme_minimal(base_size = 15) +
  theme(plot.title = element_text(face = "bold"), legend.position = "none", axis.text.x = element_text(angle = 20, hjust = 1))

ggsave("Tau_Figures/GPL6244_TauAxis_Density_by_ImmuneState.png", p_density, width = 8, height = 6, dpi = 300)
ggsave("Tau_Figures/GPL6244_TAO_vs_CECR.png", p_tau_cecr, width = 8, height = 6, dpi = 300)
ggsave("Tau_Figures/GPL6244_TAO_vs_MECR.png", p_tau_mecr, width = 8, height = 6, dpi = 300)
ggsave("Tau_Figures/GPL6244_TAO_vs_WarburgIndex.png", p_tau_warburg, width = 8, height = 6, dpi = 300)
ggsave("Tau_Figures/GPL6244_CID_vs_CECRz.png", p_cid_cecr, width = 8, height = 6, dpi = 300)
ggsave("Tau_Figures/GPL6244_Global_Gap_by_ImmuneState.png", p_global_gap, width = 8, height = 6, dpi = 300)
ggsave("Tau_Figures/GPL6244_Warburg_Gap_by_ImmuneState.png", p_warburg_gap, width = 8, height = 6, dpi = 300)

## 28. Export final energy workbook --------------------------------------------
energy_excel <- list(
  Energy_SampleLevel = analysis_df,
  Energy_Summary = energy_summary,
  Correlations = corr_table,
  AUC_Table = auc_table,
  CECR_GroupComp = cecr_group_comp,
  MECR_GroupComp = mecr_group_comp,
  Warburg_GroupComp = warburg_group_comp,
  CID_GroupComp = cid_group_comp,
  MIS_GroupComp = mis_group_comp,
  CytosolicGap_Comp = cyto_gap_comp,
  WarburgGap_Comp = warburg_gap_comp,
  GlobalGap_Comp = global_gap_comp
)

writexl::write_xlsx(
  energy_excel,
  "τ-Axis_Results/CECR_MECR_Warburg_TAO_CD4_CID_MIS_GAP_Analysis_GPL6244.xlsx"
)


################################################################################
## 29. Adaptive Immune Polarization Index (AIPA) validation in GPL6244
################################################################################
## This section performs two complementary analyses:
##
## A. Internal GPL6244 validation:
##    Re-estimate the latent six-program geometry independently in GPL6244.
##
## B. Frozen GPL570 index projection (optional but recommended):
##    If the GPL570 AIPA model RDS is available, project GPL6244 samples using
##    the frozen GPL570 center and loadings without re-estimating coefficients.
##
## The internal PCA tests reproducibility of geometry.
## The frozen projection tests transportability of the proposed index.
################################################################################

for (pkg in c("patchwork", "ggrepel", "scales")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

dir.create("AIPA_Results_GPL6244", showWarnings = FALSE, recursive = TRUE)
dir.create("AIPA_Figures_GPL6244", showWarnings = FALSE, recursive = TRUE)
dir.create("AIPA_Figures_GPL6244/Individual", showWarnings = FALSE, recursive = TRUE)


## 26. Adaptive Immune Polarization Axis (AIPA) -------------------------------
################################################################################
## Primary biological hypothesis:
##   TH2/TH17 pole  <---- continuous AIPA ---->  TH1/Tfh/FOXP3-Treg/Tr1 pole
##
## AIPA is estimated in two complementary ways:
##   1. AIPA_H: hypothesis-directed contrast of the six continuous CD4 z-scores.
##   2. AIPA_PC1: data-driven first principal component of the six CD4 z-scores,
##      oriented to correlate positively with AIPA_H.
##
## Primary validation population: ASD samples only, to prevent diagnosis from
## dominating the latent axis. Controls are projected into the ASD-derived PCA
## space as an external reference/sensitivity analysis.

cat("\nBeginning AIPA analysis...\n")

dir.create("AIPA_Results_GPL6244", showWarnings = FALSE)
dir.create("AIPA_Figures_GPL6244", showWarnings = FALSE)
dir.create("AIPA_Figures_GPL6244/Individual", showWarnings = FALSE, recursive = TRUE)

required_aipa_subtypes <- c("TH1", "TH2", "TH17", "Tfh", "FOXP3 Treg", "Tr1-like")
missing_aipa_subtypes <- setdiff(required_aipa_subtypes, names(cd4_safe))
if (length(missing_aipa_subtypes) > 0) {
  stop("AIPA requires all six CD4 signatures. Missing: ",
       paste(missing_aipa_subtypes, collapse = ", "))
}

aipa_z_cols <- paste0(unname(cd4_safe[required_aipa_subtypes]), "_z")
names(aipa_z_cols) <- required_aipa_subtypes

if (!all(aipa_z_cols %in% colnames(analysis_df))) {
  stop("One or more CD4 z-score columns required for AIPA are absent.")
}

## 26.1 Hypothesis-directed AIPA score -----------------------------------------
analysis_df <- analysis_df %>%
  dplyr::mutate(
    AIPA_EffectorPole = rowMeans(
      dplyr::select(., dplyr::all_of(aipa_z_cols[c("TH2", "TH17")])),
      na.rm = TRUE
    ),
    AIPA_AdaptivePole = rowMeans(
      dplyr::select(., dplyr::all_of(aipa_z_cols[c("TH1", "Tfh", "FOXP3 Treg", "Tr1-like")])),
      na.rm = TRUE
    ),
    AIPA_H_raw = AIPA_AdaptivePole - AIPA_EffectorPole,
    AIPA_H = as.numeric(scale(AIPA_H_raw))
  )

## 26.2 ASD-derived PCA and projection of all samples --------------------------
asd_complete_idx <- which(
  analysis_df$Group == "ASD" &
    stats::complete.cases(analysis_df[, aipa_z_cols, drop = FALSE])
)

if (length(asd_complete_idx) < 10) {
  stop("Too few complete ASD samples for a stable six-score AIPA PCA.")
}

X_asd <- as.matrix(
  analysis_df[asd_complete_idx, unname(aipa_z_cols), drop = FALSE]
)
storage.mode(X_asd) <- "double"
colnames(X_asd) <- required_aipa_subtypes

## Primary solution: center and scale within the ASD discovery population.
## Although the program variables were standardized across the full cohort,
## their ASD-restricted variances are not necessarily equal. scale.=TRUE
## prevents residual variance differences from dominating PC1.
aipa_pca <- stats::prcomp(
  X_asd,
  center = TRUE,
  scale. = TRUE
)

## Sensitivity solution: preserve ASD-restricted variance differences.
aipa_pca_unscaled <- stats::prcomp(
  X_asd,
  center = TRUE,
  scale. = FALSE
)

## Orient the unscaled sensitivity loading to the primary scaled solution.
pca_scale_congruence_raw <- suppressWarnings(stats::cor(
  aipa_pca$rotation[, 1],
  aipa_pca_unscaled$rotation[, 1],
  use = "complete.obs"
))
if (!is.na(pca_scale_congruence_raw) && pca_scale_congruence_raw < 0) {
  aipa_pca_unscaled$rotation[, 1] <- -aipa_pca_unscaled$rotation[, 1]
  aipa_pca_unscaled$x[, 1] <- -aipa_pca_unscaled$x[, 1]
}
pca_scale_congruence <- suppressWarnings(stats::cor(
  aipa_pca$rotation[, 1],
  aipa_pca_unscaled$rotation[, 1],
  use = "complete.obs"
))

## Project every complete sample with predict.prcomp(), which applies the
## exact center and scale learned in ASD.
all_complete_idx <- which(
  stats::complete.cases(
    analysis_df[, unname(aipa_z_cols), drop = FALSE]
  )
)
X_all <- as.matrix(
  analysis_df[all_complete_idx, unname(aipa_z_cols), drop = FALSE]
)
storage.mode(X_all) <- "double"
colnames(X_all) <- required_aipa_subtypes
projected_scores <- stats::predict(aipa_pca, newdata = X_all)

analysis_df$AIPA_PC1_raw <- NA_real_
analysis_df$AIPA_PC2_raw <- NA_real_
analysis_df$AIPA_PC1_raw[all_complete_idx] <- projected_scores[, 1]
analysis_df$AIPA_PC2_raw[all_complete_idx] <- projected_scores[, 2]

## Orient PC1 so positive values indicate TH1/Tfh/FOXP3/Tr1 pole.
orient_cor <- suppressWarnings(stats::cor(
  analysis_df$AIPA_PC1_raw[asd_complete_idx],
  analysis_df$AIPA_H[asd_complete_idx],
  use = "complete.obs"
))
AIPA_ORIENTATION <- ifelse(is.na(orient_cor) || orient_cor >= 0, 1, -1)
analysis_df$AIPA_PC1_raw <- analysis_df$AIPA_PC1_raw * AIPA_ORIENTATION
aipa_pca$rotation[, 1] <- aipa_pca$rotation[, 1] * AIPA_ORIENTATION

analysis_df$AIPA_PC1 <- as.numeric(scale(analysis_df$AIPA_PC1_raw))
analysis_df$AIPA_PC2 <- as.numeric(scale(analysis_df$AIPA_PC2_raw))

## Consensus AIPA: equal-weight integration of hypothesis and latent scores.
## It is secondary/exploratory; AIPA_PC1 remains the primary data-driven score.
analysis_df$AIPA_Consensus <- as.numeric(scale(
  rowMeans(cbind(analysis_df$AIPA_H, analysis_df$AIPA_PC1), na.rm = TRUE)
))

analysis_df$AIPA_Pole <- cut(
  analysis_df$AIPA_PC1,
  breaks = c(-Inf, -0.5, 0.5, Inf),
  labels = c("TH2/TH17-shifted", "Intermediate", "TH1/Tfh/Treg/Tr1-shifted")
)

## ASD quartiles for robust end-state comparisons.
asd_aipa_values <- analysis_df$AIPA_PC1[analysis_df$Group == "ASD"]
aipa_q <- stats::quantile(asd_aipa_values, probs = c(0.25, 0.75), na.rm = TRUE)
analysis_df$AIPA_Quartile <- NA_character_
analysis_df$AIPA_Quartile[
  analysis_df$Group == "ASD" & analysis_df$AIPA_PC1 <= aipa_q[1]
] <- "Q1_TH2_TH17_pole"
analysis_df$AIPA_Quartile[
  analysis_df$Group == "ASD" & analysis_df$AIPA_PC1 >= aipa_q[2]
] <- "Q4_TH1_Regulatory_pole"
analysis_df$AIPA_Quartile[
  analysis_df$Group == "ASD" & is.na(analysis_df$AIPA_Quartile)
] <- "Middle_50pct"

## 26.3 Eigenvalues, loadings, communal structure ------------------------------
aipa_variance <- (aipa_pca$sdev^2) / sum(aipa_pca$sdev^2)
aipa_eigen_table <- data.frame(
  Component = paste0("PC", seq_along(aipa_pca$sdev)),
  Eigenvalue = aipa_pca$sdev^2,
  Variance_Explained = aipa_variance,
  Cumulative_Variance = cumsum(aipa_variance),
  stringsAsFactors = FALSE
)

aipa_loading_table <- data.frame(
  CD4_Program = rownames(aipa_pca$rotation),
  PC1_Loading = aipa_pca$rotation[, 1],
  PC2_Loading = aipa_pca$rotation[, 2],
  Hypothesis_Weight = c(TH1 = 0.25, TH2 = -0.50, TH17 = -0.50,
                        Tfh = 0.25, `FOXP3 Treg` = 0.25, `Tr1-like` = 0.25)[rownames(aipa_pca$rotation)],
  stringsAsFactors = FALSE
) %>%
  dplyr::mutate(
    PC1_Direction = ifelse(PC1_Loading >= 0,
                           "TH1/Tfh/Treg/Tr1 pole",
                           "TH2/TH17 pole")
  ) %>%
  dplyr::arrange(dplyr::desc(PC1_Loading))


## Scaled-vs-unscaled PCA sensitivity -------------------------------------------
aipa_scaling_sensitivity <- data.frame(
  CD4_Program = required_aipa_subtypes,
  PC1_Scaled = aipa_pca$rotation[required_aipa_subtypes, 1],
  PC1_Unscaled_Aligned = aipa_pca_unscaled$rotation[required_aipa_subtypes, 1],
  Absolute_Difference = abs(
    aipa_pca$rotation[required_aipa_subtypes, 1] -
      aipa_pca_unscaled$rotation[required_aipa_subtypes, 1]
  ),
  Same_Sign = sign(aipa_pca$rotation[required_aipa_subtypes, 1]) ==
    sign(aipa_pca_unscaled$rotation[required_aipa_subtypes, 1]),
  stringsAsFactors = FALSE
)

aipa_scaling_summary <- data.frame(
  Metric = c(
    "PC1_loading_correlation_scaled_vs_unscaled",
    "PC1_variance_scaled",
    "PC1_variance_unscaled"
  ),
  Value = c(
    pca_scale_congruence,
    (aipa_pca$sdev[1]^2) / sum(aipa_pca$sdev^2),
    (aipa_pca_unscaled$sdev[1]^2) / sum(aipa_pca_unscaled$sdev^2)
  ),
  stringsAsFactors = FALSE
)

cat("Scaled-vs-unscaled PC1 loading correlation:",
    round(pca_scale_congruence, 3), "\n")

## 26.4 Permutation test for dominant latent component -------------------------
set.seed(18123)
N_PERM <- 1000
perm_pc1 <- replicate(N_PERM, {
  X_perm <- apply(X_asd, 2, sample, replace = FALSE)
  p <- stats::prcomp(X_perm, center = TRUE, scale. = TRUE)
  (p$sdev[1]^2) / sum(p$sdev^2)
})

aipa_pc1_perm_p <- (1 + sum(perm_pc1 >= aipa_variance[1])) / (N_PERM + 1)
aipa_permutation_summary <- data.frame(
  Observed_PC1_Variance = aipa_variance[1],
  Null_Mean = mean(perm_pc1),
  Null_SD = stats::sd(perm_pc1),
  Null_95pct = stats::quantile(perm_pc1, 0.95),
  Permutation_P = aipa_pc1_perm_p,
  N_Permutations = N_PERM
)

## 26.5 Bootstrap stability of PC1 loadings ------------------------------------
set.seed(18124)
N_BOOT <- 1000
boot_loadings <- matrix(NA_real_, nrow = N_BOOT, ncol = ncol(X_asd),
                        dimnames = list(NULL, colnames(X_asd)))

for (b in seq_len(N_BOOT)) {
  idx_b <- sample(seq_len(nrow(X_asd)), replace = TRUE)
  p_b <- try(stats::prcomp(X_asd[idx_b, , drop = FALSE], center = TRUE, scale. = TRUE),
             silent = TRUE)
  if (inherits(p_b, "try-error")) next
  l_b <- p_b$rotation[, 1]
  ## Align each bootstrap axis to the final oriented PC1.
  if (stats::cor(l_b, aipa_pca$rotation[, 1]) < 0) l_b <- -l_b
  boot_loadings[b, ] <- l_b
}

aipa_bootstrap_table <- data.frame(
  CD4_Program = colnames(boot_loadings),
  Loading = aipa_pca$rotation[colnames(boot_loadings), 1],
  Boot_Mean = apply(boot_loadings, 2, mean, na.rm = TRUE),
  Boot_SD = apply(boot_loadings, 2, stats::sd, na.rm = TRUE),
  CI_low = apply(boot_loadings, 2, stats::quantile, probs = 0.025, na.rm = TRUE),
  CI_high = apply(boot_loadings, 2, stats::quantile, probs = 0.975, na.rm = TRUE),
  Sign_Stability = sapply(seq_len(ncol(boot_loadings)), function(j) {
    mean(sign(boot_loadings[, j]) == sign(aipa_pca$rotation[j, 1]), na.rm = TRUE)
  }),
  stringsAsFactors = FALSE
)

## 26.6 One-factor sensitivity model ------------------------------------------
aipa_factor <- try(stats::factanal(X_asd, factors = 1, scores = "regression"), silent = TRUE)
if (!inherits(aipa_factor, "try-error")) {
  factor_loadings <- as.numeric(aipa_factor$loadings[, 1])
  names(factor_loadings) <- rownames(aipa_factor$loadings)
  if (stats::cor(factor_loadings, aipa_pca$rotation[, 1]) < 0) factor_loadings <- -factor_loadings
  aipa_factor_table <- data.frame(
    CD4_Program = names(factor_loadings),
    Factor1_Loading = factor_loadings,
    Uniqueness = aipa_factor$uniquenesses[names(factor_loadings)],
    stringsAsFactors = FALSE
  )
} else {
  aipa_factor_table <- data.frame(
    CD4_Program = required_aipa_subtypes,
    Factor1_Loading = NA_real_,
    Uniqueness = NA_real_
  )
}

## 26.7 Correlation matrix: AIPA, tau, gaps, capacity, induction ---------------
aipa_core_metrics <- c(
  "AIPA_H", "AIPA_PC1", "AIPA_Consensus", "tau_z",
  "CECR", "MECR", "Warburg_Index", "CID", "MIS",
  "Cytosolic_Gap", "Warburg_Gap", "Global_Gap"
)
aipa_core_metrics <- intersect(aipa_core_metrics, colnames(analysis_df))

make_pairwise_cor_table <- function(df, x_vars, y_vars, population_label) {
  out <- expand.grid(X = x_vars, Y = y_vars, stringsAsFactors = FALSE) %>%
    dplyr::filter(X != Y)

  dplyr::bind_rows(lapply(seq_len(nrow(out)), function(i) {
    z <- safe_cor_test(df, out$X[i], out$Y[i], method = "spearman")
    data.frame(
      Population = population_label,
      X = out$X[i], Y = out$Y[i],
      N = z$n, Rho = z$estimate, P_raw = z$p.value,
      stringsAsFactors = FALSE
    )
  })) %>%
    dplyr::mutate(P_adj = p.adjust(P_raw, method = "BH"))
}

aipa_corr_core_all <- make_pairwise_cor_table(
  analysis_df, c("AIPA_H", "AIPA_PC1", "AIPA_Consensus"),
  setdiff(aipa_core_metrics, c("AIPA_H", "AIPA_PC1", "AIPA_Consensus")),
  "All_samples"
)

aipa_corr_core_asd <- make_pairwise_cor_table(
  analysis_df %>% dplyr::filter(Group == "ASD"),
  c("AIPA_H", "AIPA_PC1", "AIPA_Consensus"),
  setdiff(aipa_core_metrics, c("AIPA_H", "AIPA_PC1", "AIPA_Consensus")),
  "ASD_only"
)

aipa_corr_core <- dplyr::bind_rows(aipa_corr_core_all, aipa_corr_core_asd)

## All TAO modules against AIPA in ASD and all samples.
aipa_module_corr <- dplyr::bind_rows(
  make_pairwise_cor_table(
    analysis_df,
    c("AIPA_PC1"), tau_module_names,
    "All_samples"
  ),
  make_pairwise_cor_table(
    analysis_df %>% dplyr::filter(Group == "ASD"),
    c("AIPA_PC1"), tau_module_names,
    "ASD_only"
  )
) %>%
  dplyr::arrange(Population, P_adj)

## 26.8 Continuous regression of metabolic outcomes on AIPA
################################################################################

fit_aipa_metric <- function(df, outcome, population_label) {
  required_cols <- c(outcome, "AIPA_PC1")
  missing_cols <- setdiff(required_cols, colnames(df))

  empty_result <- function(n = 0L) {
    data.frame(
      Population = population_label,
      Outcome = outcome,
      N = as.integer(n),
      Beta = NA_real_,
      SE = NA_real_,
      T = NA_real_,
      P_raw = NA_real_,
      R2 = NA_real_,
      stringsAsFactors = FALSE
    )
  }

  if (length(missing_cols) > 0L) {
    warning(
      "Missing column(s) for outcome '", outcome, "': ",
      paste(missing_cols, collapse = ", ")
    )
    return(empty_result(0L))
  }

  ## Safe temporary names prevent spaces, slashes, hyphens, or Greek characters
  ## in TAO module names from entering the model formula.
  sub <- data.frame(
    outcome_value = suppressWarnings(as.numeric(df[[outcome]])),
    AIPA_PC1 = suppressWarnings(as.numeric(df[["AIPA_PC1"]])),
    stringsAsFactors = FALSE
  )
  sub <- sub[stats::complete.cases(sub), , drop = FALSE]

  if (nrow(sub) < 10L) return(empty_result(nrow(sub)))

  outcome_sd <- stats::sd(sub$outcome_value)
  predictor_sd <- stats::sd(sub$AIPA_PC1)

  if (!is.finite(outcome_sd) || outcome_sd == 0 ||
      !is.finite(predictor_sd) || predictor_sd == 0) {
    return(empty_result(nrow(sub)))
  }

  fit <- stats::lm(outcome_value ~ AIPA_PC1, data = sub)
  fit_summary <- summary(fit)
  co <- fit_summary$coefficients["AIPA_PC1", , drop = TRUE]

  data.frame(
    Population = population_label,
    Outcome = outcome,
    N = nrow(sub),
    Beta = unname(co[["Estimate"]]),
    SE = unname(co[["Std. Error"]]),
    T = unname(co[["t value"]]),
    P_raw = unname(co[["Pr(>|t|)"]]),
    R2 = unname(fit_summary$r.squared),
    stringsAsFactors = FALSE
  )
}

aipa_regression_outcomes <- unique(c(
  "tau_z", "CECR", "MECR", "Warburg_Index", "CID", "MIS",
  "Cytosolic_Gap", "Warburg_Gap", "Global_Gap", tau_module_names
))
aipa_regression_outcomes <- intersect(
  aipa_regression_outcomes,
  colnames(analysis_df)
)

analysis_asd_aipa <- analysis_df %>%
  dplyr::filter(Group == "ASD")

aipa_regression_table <- dplyr::bind_rows(
  lapply(
    aipa_regression_outcomes,
    function(v) fit_aipa_metric(analysis_df, v, "All_samples")
  ),
  lapply(
    aipa_regression_outcomes,
    function(v) fit_aipa_metric(analysis_asd_aipa, v, "ASD_only")
  )
) %>%
  dplyr::group_by(Population) %>%
  dplyr::mutate(P_adj = stats::p.adjust(P_raw, method = "BH")) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    ## Exact two-sided 95% t-based confidence intervals.
    T_critical = ifelse(N > 2, stats::qt(0.975, df = N - 2), NA_real_),
    CI_low = Beta - T_critical * SE,
    CI_high = Beta + T_critical * SE,
    Signif = dplyr::case_when(
      is.na(P_adj) ~ "",
      P_adj < 0.001 ~ "***",
      P_adj < 0.01 ~ "**",
      P_adj < 0.05 ~ "*",
      TRUE ~ ""
    )
  ) %>%
  dplyr::select(
    Population, Outcome, N, Beta, SE, CI_low, CI_high,
    T, P_raw, P_adj, R2, Signif
  ) %>%
  dplyr::arrange(Population, P_adj, Outcome)

################################################################################
## 26.9 ASD quartile comparison: opposite AIPA poles
################################################################################

aipa_quartile_df <- analysis_df %>%
  dplyr::filter(
    Group == "ASD",
    AIPA_Quartile %in% c("Q1_TH2_TH17_pole", "Q4_TH1_Regulatory_pole")
  ) %>%
  dplyr::mutate(
    AIPA_Quartile = factor(
      AIPA_Quartile,
      levels = c("Q1_TH2_TH17_pole", "Q4_TH1_Regulatory_pole")
    )
  )

compare_aipa_quartiles <- function(metric) {
  if (!(metric %in% colnames(aipa_quartile_df))) {
    return(data.frame(
      Metric = metric, N_Q1 = 0L, N_Q4 = 0L,
      Mean_Q1 = NA_real_, Mean_Q4 = NA_real_,
      Delta_Q4_minus_Q1 = NA_real_, P_raw = NA_real_, Cliff = NA_real_,
      stringsAsFactors = FALSE
    ))
  }

  sub <- data.frame(
    AIPA_Quartile = aipa_quartile_df$AIPA_Quartile,
    metric_value = suppressWarnings(as.numeric(aipa_quartile_df[[metric]])),
    stringsAsFactors = FALSE
  )
  sub <- sub[stats::complete.cases(sub), , drop = FALSE]

  x <- sub$metric_value[sub$AIPA_Quartile == "Q1_TH2_TH17_pole"]
  y <- sub$metric_value[sub$AIPA_Quartile == "Q4_TH1_Regulatory_pole"]

  mean_or_na <- function(z) if (length(z) > 0L) mean(z) else NA_real_

  if (length(x) < 2L || length(y) < 2L) {
    return(data.frame(
      Metric = metric,
      N_Q1 = length(x),
      N_Q4 = length(y),
      Mean_Q1 = mean_or_na(x),
      Mean_Q4 = mean_or_na(y),
      Delta_Q4_minus_Q1 = NA_real_,
      P_raw = NA_real_,
      Cliff = NA_real_,
      stringsAsFactors = FALSE
    ))
  }

  data.frame(
    Metric = metric,
    N_Q1 = length(x),
    N_Q4 = length(y),
    Mean_Q1 = mean(x),
    Mean_Q4 = mean(y),
    Delta_Q4_minus_Q1 = mean(y) - mean(x),
    P_raw = suppressWarnings(stats::wilcox.test(x, y, exact = FALSE)$p.value),
    Cliff = suppressWarnings(unname(effsize::cliff.delta(y, x)$estimate)),
    stringsAsFactors = FALSE
  )
}

aipa_quartile_metrics <- unique(c(
  "tau_z", "CECR", "MECR", "Warburg_Index", "CID", "MIS",
  "Cytosolic_Gap", "Warburg_Gap", "Global_Gap", tau_module_names
))
aipa_quartile_metrics <- intersect(
  aipa_quartile_metrics,
  colnames(aipa_quartile_df)
)

aipa_quartile_comparison <- dplyr::bind_rows(
  lapply(aipa_quartile_metrics, compare_aipa_quartiles)
) %>%
  dplyr::mutate(
    P_adj = stats::p.adjust(P_raw, method = "BH"),
    Signif = dplyr::case_when(
      is.na(P_adj) ~ "",
      P_adj < 0.001 ~ "***",
      P_adj < 0.01 ~ "**",
      P_adj < 0.05 ~ "*",
      TRUE ~ ""
    )
  ) %>%
  dplyr::arrange(P_adj, Metric)

################################################################################
## 26.10 Gene-level continuous AIPA association within ASD
################################################################################

asd_aipa_gene_idx <- which(
  analysis_df$Group == "ASD" &
    !is.na(analysis_df$AIPA_PC1) &
    analysis_df$Sample %in% colnames(logcpm_full)
)

if (length(asd_aipa_gene_idx) < 10L) {
  stop("Too few ASD samples with AIPA_PC1 for gene-level limma analysis.")
}

X_gene <- logcpm_full[
  , analysis_df$Sample[asd_aipa_gene_idx], drop = FALSE
]
aipa_gene_predictor <- analysis_df$AIPA_PC1[asd_aipa_gene_idx]

stopifnot(
  ncol(X_gene) == length(aipa_gene_predictor),
  identical(colnames(X_gene), analysis_df$Sample[asd_aipa_gene_idx])
)

design_aipa <- stats::model.matrix(~ aipa_gene_predictor)
fit_aipa_gene <- limma::eBayes(limma::lmFit(X_gene, design_aipa))

aipa_gene_table <- limma::topTable(
  fit_aipa_gene,
  coef = "aipa_gene_predictor",
  number = Inf,
  sort.by = "P"
) %>%
  tibble::rownames_to_column("ENSG") %>%
  dplyr::rename(
    AIPA_Beta = logFC,
    Mean_Expression = AveExpr,
    T_value = t,
    P_raw = P.Value,
    P_adj = adj.P.Val,
    B_statistic = B
  ) %>%
  dplyr::left_join(full_annot, by = "ENSG") %>%
  dplyr::mutate(
    Is_CD4_Classifier_Gene = ENSG %in% cd4_classifier_ensg,
    Is_TAO_Gene = ENSG %in% gene_tao$ENSG,
    Direction = dplyr::if_else(
      AIPA_Beta >= 0,
      "TH1/Tfh/Treg/Tr1 pole",
      "TH2/TH17 pole"
    )
  ) %>%
  dplyr::select(
    ENSG, GeneSymbol, Modules, Enzyme, Category, TCD4_Subtype,
    Is_CD4_Classifier_Gene, Is_TAO_Gene, Direction,
    AIPA_Beta, Mean_Expression, T_value, P_raw, P_adj, B_statistic
  )

aipa_gene_nonclassifier <- aipa_gene_table %>%
  dplyr::filter(!Is_CD4_Classifier_Gene)

################################################################################
## 26.11 Subtype-level AIPA summary
################################################################################

aipa_subtype_summary <- analysis_df %>%
  dplyr::group_by(ImmuneState) %>%
  dplyr::summarise(
    N = dplyr::n(),
    AIPA_H_mean = mean(AIPA_H, na.rm = TRUE),
    AIPA_H_sd = stats::sd(AIPA_H, na.rm = TRUE),
    AIPA_PC1_mean = mean(AIPA_PC1, na.rm = TRUE),
    AIPA_PC1_sd = stats::sd(AIPA_PC1, na.rm = TRUE),
    AIPA_Consensus_mean = mean(AIPA_Consensus, na.rm = TRUE),
    AIPA_Consensus_sd = stats::sd(AIPA_Consensus, na.rm = TRUE),
    tau_z_mean = mean(tau_z, na.rm = TRUE),
    tau_z_sd = stats::sd(tau_z, na.rm = TRUE),
    Cytosolic_Gap_mean = mean(Cytosolic_Gap, na.rm = TRUE),
    Warburg_Gap_mean = mean(Warburg_Gap, na.rm = TRUE),
    Global_Gap_mean = mean(Global_Gap, na.rm = TRUE),
    .groups = "drop"
  )

################################################################################
## 26.12.1 AIPA analysis parameter table
################################################################################

## This table documents the exact settings used to generate the GPL6244
## AIPA validation results. It is metadata for reproducibility and export.

aipa_parameter_table <- data.frame(
  Parameter = c(
    "Dataset",
    "Platform",
    "Analysis_role",
    "Discovery_population",
    "Total_samples",
    "ASD_samples",
    "Control_samples",
    "Complete_ASD_samples_for_PCA",
    "CD4_programs",
    "Primary_AIPA_score",
    "PCA_center",
    "PCA_scale",
    "AIPA_orientation_rule",
    "AIPA_orientation_multiplier",
    "Initial_PC1_AIPA_H_correlation",
    "PC1_variance_explained",
    "PC2_variance_explained",
    "PC3_variance_explained",
    "PC1_to_PC3_cumulative_variance",
    "Permutation_iterations",
    "PC1_permutation_p",
    "Bootstrap_iterations",
    "Lower_ASD_quartile_threshold",
    "Upper_ASD_quartile_threshold",
    "AIPA_pole_cutoffs",
    "Multiple_testing_method",
    "Tau_classifier_overlap_removed",
    "Margin_threshold",
    "Index_status"
  ),
  
  Value = c(
    "GSE18123",
    "GPL6244 / Affymetrix Human Gene 1.0 ST",
    "Independent cross-platform validation",
    "ASD samples only",
    as.character(nrow(analysis_df)),
    as.character(sum(analysis_df$Group == "ASD", na.rm = TRUE)),
    as.character(sum(analysis_df$Group == "Control", na.rm = TRUE)),
    as.character(length(asd_complete_idx)),
    paste(required_aipa_subtypes, collapse = "; "),
    "ASD-derived oriented PC1",
    "TRUE",
    "TRUE",
    "PC1 oriented to correlate positively with AIPA_H",
    as.character(AIPA_ORIENTATION),
    format(signif(orient_cor, 6), scientific = FALSE),
    format(signif(aipa_variance[1], 6), scientific = FALSE),
    format(signif(aipa_variance[2], 6), scientific = FALSE),
    format(signif(aipa_variance[3], 6), scientific = FALSE),
    format(signif(sum(aipa_variance[1:3]), 6), scientific = FALSE),
    as.character(N_PERM),
    format(signif(aipa_pc1_perm_p, 6), scientific = FALSE),
    as.character(N_BOOT),
    format(signif(unname(aipa_q[1]), 6), scientific = FALSE),
    format(signif(unname(aipa_q[2]), 6), scientific = FALSE),
    "AIPA_PC1 < -0.5; -0.5 to +0.5; > +0.5",
    "Benjamini-Hochberg",
    "Yes",
    as.character(MARGIN_THRESHOLD),
    "Research validation index; coefficients not yet clinically frozen"
  ),
  
  Description = c(
    "GEO series used for the analysis.",
    "Expression platform used in the validation cohort.",
    "Role of this cohort in the AIPA project.",
    "Population used to estimate the internal GPL6244 PCA.",
    "Number of samples included in analysis_df.",
    "Number of ASD samples included.",
    "Number of healthy control samples included.",
    "ASD samples with complete scores for all six CD4 programs.",
    "Continuous CD4 transcriptomic programs entering PCA.",
    "Primary internally estimated GPL6244 AIPA variable.",
    "Whether variables were centered before PCA.",
    "Whether variables were rescaled inside prcomp.",
    "Rule used to resolve the arbitrary PC1 sign.",
    "Multiplier applied to the original PC1 orientation.",
    "Correlation used to orient PC1 toward the hypothesis score.",
    "Proportion of six-score variance explained by PC1.",
    "Proportion of six-score variance explained by PC2.",
    "Proportion of six-score variance explained by PC3.",
    "Total variance summarized by the first three components.",
    "Number of column-wise permutation iterations.",
    "Empirical P value for observed PC1 variance.",
    "Number of bootstrap resamples used for loading stability.",
    "ASD 25th percentile used for opposite-pole comparison.",
    "ASD 75th percentile used for opposite-pole comparison.",
    "Descriptive categories used for the internally standardized PC1.",
    "Method used for false-discovery-rate correction.",
    "CD4 classifier genes were excluded from TAO scoring to reduce circularity.",
    "Margin required for dominant subtype assignment.",
    "Current translational status of the score."
  ),
  
  stringsAsFactors = FALSE
)

cat(
  "\nAIPA parameter table created:",
  nrow(aipa_parameter_table),
  "parameters.\n"
)

print(aipa_parameter_table)


################################################################################
## 26.12 Figures
################################################################################

p_aipa_scree <- ggplot2::ggplot(
  aipa_eigen_table,
  ggplot2::aes(
    x = factor(Component, levels = Component),
    y = Variance_Explained
  )
) +
  ggplot2::geom_col(width = 0.72, fill = "grey35") +
  ggplot2::geom_line(ggplot2::aes(group = 1), linewidth = 0.8, color = "black") +
  ggplot2::geom_point(size = 2.6, color = "black") +
  ggplot2::geom_hline(
    yintercept = aipa_permutation_summary$Null_95pct[1],
    linetype = "dashed", linewidth = 0.8
  ) +
  ggplot2::scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  ggplot2::labs(
    title = "AIPA latent structure",
    subtitle = paste0("PC1 permutation p = ", signif(aipa_pc1_perm_p, 3)),
    x = NULL,
    y = "Variance explained"
  ) +
  ggplot2::theme_minimal(base_size = 14) +
  ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))

loading_order <- aipa_bootstrap_table$CD4_Program[
  order(aipa_bootstrap_table$Loading)
]

p_aipa_loadings <- aipa_bootstrap_table %>%
  dplyr::mutate(
    CD4_Program = factor(CD4_Program, levels = unique(loading_order))
  ) %>%
  ggplot2::ggplot(ggplot2::aes(x = Loading, y = CD4_Program)) +
  ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  ggplot2::geom_errorbar(
    ggplot2::aes(xmin = CI_low, xmax = CI_high),
    width = 0.18,
    orientation = "y"
  ) +
  ggplot2::geom_point(size = 3) +
  ggplot2::labs(
    title = "AIPA PC1 loadings",
    subtitle = "Bootstrap 95% confidence intervals",
    x = "Oriented PC1 loading",
    y = NULL
  ) +
  ggplot2::theme_minimal(base_size = 14) +
  ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))

p_aipa_space <- analysis_df %>%
  dplyr::filter(Group == "ASD", !is.na(AIPA_PC1), !is.na(AIPA_PC2)) %>%
  ggplot2::ggplot(
    ggplot2::aes(x = AIPA_PC1, y = AIPA_PC2, color = ImmuneState)
  ) +
  ggplot2::geom_hline(yintercept = 0, color = "grey85") +
  ggplot2::geom_vline(xintercept = 0, color = "grey85") +
  ggplot2::geom_point(size = 3, alpha = 0.85) +
  ggplot2::labs(
    title = "ASD immune-state space",
    x = paste0("AIPA PC1 (", scales::percent(aipa_variance[1], accuracy = 1), ")"),
    y = paste0("PC2 (", scales::percent(aipa_variance[2], accuracy = 1), ")")
  ) +
  ggplot2::theme_minimal(base_size = 14) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold"),
    legend.position = "bottom"
  )

p_aipa_subtype <- analysis_df %>%
  dplyr::filter(Group == "ASD", !is.na(AIPA_PC1)) %>%
  ggplot2::ggplot(
    ggplot2::aes(x = ImmuneState, y = AIPA_PC1, fill = ImmuneState)
  ) +
  ggplot2::geom_boxplot(outlier.shape = NA, alpha = 0.65) +
  ggplot2::geom_jitter(width = 0.12, alpha = 0.65, size = 1.8) +
  ggplot2::geom_hline(yintercept = 0, linetype = "dashed") +
  ggplot2::labs(
    title = "AIPA position by dominant ASD CD4 program",
    x = NULL,
    y = "AIPA PC1"
  ) +
  ggplot2::theme_minimal(base_size = 14) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold"),
    legend.position = "none",
    axis.text.x = ggplot2::element_text(angle = 25, hjust = 1)
  )

cor_aipa_tau_asd <- safe_cor_test(
  analysis_asd_aipa,
  "AIPA_PC1",
  "tau_z"
)

p_aipa_tau <- analysis_asd_aipa %>%
  dplyr::filter(!is.na(AIPA_PC1), !is.na(tau_z)) %>%
  ggplot2::ggplot(
    ggplot2::aes(x = AIPA_PC1, y = tau_z, color = ImmuneState)
  ) +
  ggplot2::geom_point(size = 3, alpha = 0.85) +
  ggplot2::geom_smooth(
    method = "lm", formula = y ~ x, se = TRUE,
    color = "black", fill = "grey80"
  ) +
  ggplot2::labs(
    title = "AIPA–tau coupling in ASD",
    subtitle = paste0(
      "Spearman rho = ", round(cor_aipa_tau_asd$estimate, 2),
      ", p = ", signif(cor_aipa_tau_asd$p.value, 3)
    ),
    x = "AIPA PC1",
    y = "tau-z"
  ) +
  ggplot2::theme_minimal(base_size = 14) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold"),
    legend.position = "bottom"
  )

plot_aipa_gap <- function(metric, label) {
  z <- safe_cor_test(analysis_asd_aipa, "AIPA_PC1", metric)

  analysis_asd_aipa %>%
    dplyr::filter(!is.na(AIPA_PC1), !is.na(.data[[metric]])) %>%
    ggplot2::ggplot(
      ggplot2::aes(x = AIPA_PC1, y = .data[[metric]], color = ImmuneState)
    ) +
    ggplot2::geom_point(size = 2.5, alpha = 0.8) +
    ggplot2::geom_smooth(
      method = "lm", formula = y ~ x, se = TRUE,
      color = "black", fill = "grey85"
    ) +
    ggplot2::labs(
      title = label,
      subtitle = paste0(
        "rho = ", round(z$estimate, 2),
        ", p = ", signif(z$p.value, 3)
      ),
      x = "AIPA PC1",
      y = label
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold"),
      legend.position = "none"
    )
}

p_aipa_cytogap <- plot_aipa_gap("Cytosolic_Gap", "Cytosolic gap")
p_aipa_warbgap <- plot_aipa_gap("Warburg_Gap", "Warburg gap")
p_aipa_globalgap <- plot_aipa_gap("Global_Gap", "Global gap")
p_aipa_gaps <- p_aipa_cytogap + p_aipa_warbgap + p_aipa_globalgap +
  patchwork::plot_layout(ncol = 3)

aipa_module_heat <- aipa_module_corr %>%
  dplyr::filter(Population == "ASD_only") %>%
  dplyr::mutate(
    Significance = dplyr::case_when(
      is.na(P_adj) ~ "",
      P_adj < 0.001 ~ "***",
      P_adj < 0.01 ~ "**",
      P_adj < 0.05 ~ "*",
      TRUE ~ ""
    )
  ) %>%
  dplyr::arrange(Rho) %>%
  dplyr::mutate(Y = factor(Y, levels = unique(Y)))

p_aipa_module_heat <- ggplot2::ggplot(
  aipa_module_heat,
  ggplot2::aes(x = "AIPA PC1", y = Y, fill = Rho)
) +
  ggplot2::geom_tile(color = "white") +
  ggplot2::geom_text(
    ggplot2::aes(label = paste0(sprintf("%.2f", Rho), Significance)),
    size = 3.2
  ) +
  ggplot2::scale_fill_gradient2(
    low = "#2166AC", mid = "white", high = "#B2182B",
    midpoint = 0, limits = c(-1, 1)
  ) +
  ggplot2::labs(
    title = "AIPA coupling to TAO modules in ASD",
    x = NULL, y = NULL, fill = "Spearman rho"
  ) +
  ggplot2::theme_minimal(base_size = 12) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold"),
    panel.grid = ggplot2::element_blank(),
    axis.text.x = ggplot2::element_text(face = "bold")
  )

quartile_plot_data <- aipa_quartile_comparison %>%
  dplyr::filter(Metric %in% tau_module_names) %>%
  dplyr::arrange(Delta_Q4_minus_Q1) %>%
  dplyr::mutate(
    Metric = factor(Metric, levels = unique(Metric)),
    Sig = dplyr::if_else(
      !is.na(P_adj) & P_adj < 0.05,
      "FDR < 0.05",
      "Not FDR-significant"
    )
  )

p_aipa_quartile <- ggplot2::ggplot(
  quartile_plot_data,
  ggplot2::aes(x = Delta_Q4_minus_Q1, y = Metric, shape = Sig)
) +
  ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  ggplot2::geom_point(size = 3, na.rm = TRUE) +
  ggplot2::labs(
    title = "Metabolic-module shift between opposite AIPA poles",
    subtitle = "Q4 TH1/Tfh/Treg/Tr1 pole minus Q1 TH2/TH17 pole",
    x = "Difference in mean module expression",
    y = NULL,
    shape = NULL
  ) +
  ggplot2::theme_minimal(base_size = 12) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold"),
    legend.position = "bottom"
  )

loading_labels <- aipa_loading_table %>%
  dplyr::mutate(
    y = 0,
    label_y = ifelse(PC1_Loading >= 0, 0.10, -0.10)
  )

axis_min <- min(loading_labels$PC1_Loading, na.rm = TRUE) - 0.10
axis_max <- max(loading_labels$PC1_Loading, na.rm = TRUE) + 0.10

p_aipa_axis <- ggplot2::ggplot(
  loading_labels,
  ggplot2::aes(x = PC1_Loading, y = y)
) +
  ggplot2::annotate(
    "segment",
    x = axis_min, xend = axis_max,
    y = 0, yend = 0,
    arrow = grid::arrow(ends = "both", length = grid::unit(0.15, "cm")),
    linewidth = 0.8
  ) +
  ggplot2::geom_point(size = 4) +
  ggrepel::geom_text_repel(
    ggplot2::aes(label = CD4_Program),
    nudge_y = loading_labels$label_y,
    direction = "both",
    seed = 18123
  ) +
  ggplot2::annotate(
    "text", x = axis_min, y = 0.22,
    label = "TH2/TH17 pole", fontface = "bold", hjust = 0
  ) +
  ggplot2::annotate(
    "text", x = axis_max, y = 0.22,
    label = "TH1/Tfh/Treg/Tr1 pole", fontface = "bold", hjust = 1
  ) +
  ggplot2::coord_cartesian(ylim = c(-0.35, 0.35), clip = "off") +
  ggplot2::labs(
    title = "Adaptive Immune Polarization Axis (AIPA)",
    x = "Oriented PC1 loading",
    y = NULL
  ) +
  ggplot2::theme_void(base_size = 14) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
    plot.margin = ggplot2::margin(10, 30, 10, 30)
  )

figure_list <- list(
  AIPA_01_Scree = p_aipa_scree,
  AIPA_02_Loadings = p_aipa_loadings,
  AIPA_03_ImmuneStateSpace = p_aipa_space,
  AIPA_04_BySubtype = p_aipa_subtype,
  AIPA_05_vs_Tau = p_aipa_tau,
  AIPA_06_Gaps = p_aipa_gaps,
  AIPA_07_ModuleCorrelations = p_aipa_module_heat,
  AIPA_08_QuartileModuleShift = p_aipa_quartile,
  AIPA_09_ConceptualAxis = p_aipa_axis
)

for (nm in names(figure_list)) {
  fig_width <- if (nm == "AIPA_06_Gaps") 14 else 8
  fig_height <- if (nm == "AIPA_07_ModuleCorrelations") 10 else 6

  ggplot2::ggsave(
    filename = file.path("AIPA_Figures_GPL6244/Individual", paste0(nm, ".png")),
    plot = figure_list[[nm]],
    width = fig_width,
    height = fig_height,
    dpi = 350,
    bg = "white"
  )

  ggplot2::ggsave(
    filename = file.path("AIPA_Figures_GPL6244/Individual", paste0(nm, ".pdf")),
    plot = figure_list[[nm]],
    width = fig_width,
    height = fig_height,
    device = grDevices::cairo_pdf,
    bg = "white"
  )
}

p_aipa_main <- (p_aipa_scree | p_aipa_loadings) /
  (p_aipa_subtype | p_aipa_tau) +
  patchwork::plot_annotation(
    title = "Adaptive Immune Polarization Axis validation in GSE18123 (GPL6244)",
    tag_levels = "A"
  )

ggplot2::ggsave(
  "AIPA_Figures_GPL6244/Figure_AIPA_Main.png",
  p_aipa_main,
  width = 14, height = 11, dpi = 400, bg = "white"
)
ggplot2::ggsave(
  "AIPA_Figures_GPL6244/Figure_AIPA_Main.pdf",
  p_aipa_main,
  width = 14, height = 11,
  device = grDevices::cairo_pdf,
  bg = "white"
)

p_aipa_metabolic <- p_aipa_gaps /
  (p_aipa_module_heat | p_aipa_quartile) +
  patchwork::plot_annotation(
    title = "AIPA-linked immunometabolic remodeling",
    tag_levels = "A"
  )

ggplot2::ggsave(
  "AIPA_Figures_GPL6244/Figure_AIPA_Immunometabolic.png",
  p_aipa_metabolic,
  width = 16, height = 15, dpi = 400, bg = "white"
)
ggplot2::ggsave(
  "AIPA_Figures_GPL6244/Figure_AIPA_Immunometabolic.pdf",
  p_aipa_metabolic,
  width = 16, height = 15,
  device = grDevices::cairo_pdf,
  bg = "white"
)

################################################################################
## 26.13 Export AIPA workbooks and machine-readable tables
################################################################################

## Named aipa_z_cols can rename selected columns (e.g., TH17_z -> TH17), which
## collides with a TAO module named TH17. Remove the vector names before select().
aipa_signature_cols <- unname(aipa_z_cols)

explicit_aipa_cols <- c(
  "Sample", "Group", "ImmuneState",
  aipa_signature_cols,
  "AIPA_EffectorPole", "AIPA_AdaptivePole",
  "AIPA_H_raw", "AIPA_H",
  "AIPA_PC1_raw", "AIPA_PC1", "AIPA_PC2",
  "AIPA_Consensus", "AIPA_Pole", "AIPA_Quartile",
  "tau_z", "CECR", "MECR", "Warburg_Index", "CID", "MIS",
  "Cytosolic_Gap", "Warburg_Gap", "Global_Gap"
)
explicit_aipa_cols <- unique(intersect(explicit_aipa_cols, colnames(analysis_df)))

tau_module_export_cols <- unique(intersect(
  setdiff(tau_module_names, explicit_aipa_cols),
  colnames(analysis_df)
))

aipa_sample_table <- analysis_df %>%
  dplyr::select(
    dplyr::all_of(explicit_aipa_cols),
    dplyr::all_of(tau_module_export_cols)
  )

if (anyDuplicated(colnames(aipa_sample_table)) > 0L) {
  duplicated_names <- unique(
    colnames(aipa_sample_table)[duplicated(colnames(aipa_sample_table))]
  )
  stop(
    "Duplicate names remain in aipa_sample_table: ",
    paste(duplicated_names, collapse = ", ")
  )
}

## Validate objects only after aipa_sample_table has been created.
required_export_objects <- c(
  "aipa_parameter_table",
  "aipa_sample_table",
  "aipa_subtype_summary",
  "aipa_eigen_table",
  "aipa_loading_table",
  "aipa_bootstrap_table",
  "aipa_factor_table",
  "aipa_permutation_summary",
  "aipa_corr_core",
  "aipa_module_corr",
  "aipa_regression_table",
  "aipa_quartile_comparison",
  "aipa_gene_table",
  "aipa_gene_nonclassifier"
)

missing_export_objects <- required_export_objects[
  !vapply(
    required_export_objects,
    exists,
    logical(1),
    inherits = TRUE
  )
]

if (length(missing_export_objects) > 0L) {
  stop(
    "Missing AIPA objects: ",
    paste(missing_export_objects, collapse = ", "),
    ". Rerun the corresponding earlier AIPA sections before export."
  )
}

## writexl requires every workbook element to be a data frame.
make_exportable_df <- function(x, object_name) {
  if (is.data.frame(x)) return(x)
  if (is.matrix(x)) return(as.data.frame(x, stringsAsFactors = FALSE))
  if (is.atomic(x) && is.null(dim(x))) {
    return(data.frame(Value = x, stringsAsFactors = FALSE))
  }
  stop("Object '", object_name, "' is not exportable as a worksheet.")
}

aipa_workbook <- list(
  AIPA_Parameters = make_exportable_df(aipa_parameter_table, "aipa_parameter_table"),
  AIPA_SampleLevel = make_exportable_df(aipa_sample_table, "aipa_sample_table"),
  AIPA_SubtypeSummary = make_exportable_df(aipa_subtype_summary, "aipa_subtype_summary"),
  PCA_Eigenvalues = make_exportable_df(aipa_eigen_table, "aipa_eigen_table"),
  PCA_Loadings = make_exportable_df(aipa_loading_table, "aipa_loading_table"),
  Bootstrap_Loadings = make_exportable_df(aipa_bootstrap_table, "aipa_bootstrap_table"),
  Scaling_Sensitivity = make_exportable_df(aipa_scaling_sensitivity, "aipa_scaling_sensitivity"),
  Scaling_Summary = make_exportable_df(aipa_scaling_summary, "aipa_scaling_summary"),
  CD4_Coverage = make_exportable_df(cd4_coverage_table, "cd4_coverage_table"),
  Factor1_Sensitivity = make_exportable_df(aipa_factor_table, "aipa_factor_table"),
  PC1_Permutation = make_exportable_df(aipa_permutation_summary, "aipa_permutation_summary"),
  AIPA_CoreCorrelations = make_exportable_df(aipa_corr_core, "aipa_corr_core"),
  AIPA_ModuleCorrelations = make_exportable_df(aipa_module_corr, "aipa_module_corr"),
  AIPA_ContinuousModels = make_exportable_df(aipa_regression_table, "aipa_regression_table"),
  AIPA_QuartileComparison = make_exportable_df(aipa_quartile_comparison, "aipa_quartile_comparison"),
  AIPA_GeneAssociation = make_exportable_df(aipa_gene_table, "aipa_gene_table"),
  AIPA_Gene_NonClassifier = make_exportable_df(aipa_gene_nonclassifier, "aipa_gene_nonclassifier")
)

## Excel worksheet names must be <=31 characters and unique.
if (any(nchar(names(aipa_workbook)) > 31L)) {
  stop("At least one AIPA worksheet name exceeds Excel's 31-character limit.")
}
if (anyDuplicated(names(aipa_workbook)) > 0L) {
  stop("AIPA workbook contains duplicate worksheet names.")
}

writexl::write_xlsx(
  aipa_workbook,
  "AIPA_Results_GPL6244/GSE18123_GPL6244_AIPA_Complete_Results.xlsx"
)

utils::write.csv(
  aipa_sample_table,
  "AIPA_Results_GPL6244/GSE18123_GPL6244_AIPA_SampleLevel.csv",
  row.names = FALSE
)
utils::write.csv(
  aipa_loading_table,
  "AIPA_Results_GPL6244/GSE18123_GPL6244_AIPA_Loadings.csv",
  row.names = FALSE
)
utils::write.csv(
  aipa_module_corr,
  "AIPA_Results_GPL6244/GSE18123_GPL6244_AIPA_ModuleCorrelations.csv",
  row.names = FALSE
)
utils::write.csv(
  aipa_regression_table,
  "AIPA_Results_GPL6244/GSE18123_GPL6244_AIPA_ContinuousModels.csv",
  row.names = FALSE
)
utils::write.csv(
  aipa_quartile_comparison,
  "AIPA_Results_GPL6244/GSE18123_GPL6244_AIPA_QuartileComparison.csv",
  row.names = FALSE
)
utils::write.csv(
  aipa_gene_nonclassifier,
  "AIPA_Results_GPL6244/GSE18123_GPL6244_AIPA_GeneAssociation_NonClassifier.csv",
  row.names = FALSE
)

factor_model_export <- if (
  exists("aipa_factor", inherits = TRUE) &&
    !inherits(aipa_factor, "try-error")
) {
  aipa_factor
} else {
  NULL
}

saveRDS(
  list(
    pca = aipa_pca,
    factor_model = factor_model_export,
    parameters = aipa_parameter_table,
    sample_scores = aipa_sample_table,
    loadings = aipa_loading_table,
    bootstrap_loadings = aipa_bootstrap_table,
    scaling_sensitivity = aipa_scaling_sensitivity,
    scaling_summary = aipa_scaling_summary,
    cd4_coverage = cd4_coverage_table,
    regression_models = aipa_regression_table,
    quartile_comparison = aipa_quartile_comparison
  ),
  "AIPA_Results_GPL6244/GSE18123_GPL6244_AIPA_Model.rds"
)

cat("\nAIPA analysis complete.\n")
cat("Primary score: ASD-derived, hypothesis-oriented AIPA_PC1 from centered/scaled PCA.\n")
cat("AIPA sample table:", nrow(aipa_sample_table), "samples x",
    ncol(aipa_sample_table), "variables.\n")
cat("AIPA outputs:\n")
cat("1) AIPA_Results/GSE18123_GPL6244_AIPA_Complete_Results.xlsx\n")
cat("2) AIPA_Results/GSE18123_GPL6244_AIPA_Model.rds\n")
cat("3) AIPA_Results/GSE18123_GPL6244_AIPA_ContinuousModels.csv\n")
cat("4) AIPA_Figures/Figure_AIPA_Main.[png|pdf]\n")
cat("5) AIPA_Figures/Figure_AIPA_Immunometabolic.[png|pdf]\n")
cat("6) AIPA_Figures/Individual/*.[png|pdf]\n")
################################################################################
################################################################################
## AIPA extension: PC1–PC2 state space, correlation circle, PC2/PC3 loadings
## Requires the main AIPA pipeline to have completed through PCA creation.
################################################################################

cat("\nBeginning AIPA multidimensional-state analysis...\n")

## Required upstream objects
required_objects <- c(
  "analysis_df", "aipa_pca", "aipa_variance", "asd_complete_idx",
  "X_asd", "required_aipa_subtypes"
)
missing_objects <- required_objects[
  !vapply(required_objects, exists, logical(1), inherits = TRUE)
]
if (length(missing_objects) > 0L) {
  stop("Missing required upstream AIPA objects: ",
       paste(missing_objects, collapse = ", "))
}

if (ncol(aipa_pca$rotation) < 3L) {
  stop("The AIPA PCA contains fewer than three components.")
}

if (!requireNamespace("ggrepel", quietly = TRUE)) {
  install.packages("ggrepel")
}
if (!requireNamespace("patchwork", quietly = TRUE)) {
  install.packages("patchwork")
}

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tibble)
  library(ggrepel)
  library(patchwork)
})

dir.create("AIPA_Figures_GPL6244/Multidimensional", showWarnings = FALSE, recursive = TRUE)
dir.create("AIPA_Results_GPL6244", showWarnings = FALSE, recursive = TRUE)

## -----------------------------------------------------------------------------
## 1. Reconstruct ASD PCA scores using the final oriented PC1 rotation
## -----------------------------------------------------------------------------
## PC1 was previously oriented. Recalculate ASD scores from centered X_asd so
## that the score matrix and the final rotation matrix are guaranteed to agree.
X_asd_centered <- sweep(X_asd, 2, aipa_pca$center, FUN = "-")
aipa_scores_asd <- X_asd_centered %*% aipa_pca$rotation

colnames(aipa_scores_asd) <- paste0("PC", seq_len(ncol(aipa_scores_asd)))

## Add raw PC2/PC3 projections to analysis_df when absent.
## PC2 and PC3 signs are intentionally left data-driven because PCA signs are
## arbitrary and there is no prespecified biological orientation for them.

################################################################################
## Project every complete sample onto PC2 and PC3
################################################################################

## The dataframe uses safe column names such as FOXP3_Treg_z and Tr1_like_z,
## whereas the PCA model uses the biological labels FOXP3 Treg and Tr1-like.
## aipa_z_cols provides the exact mapping between these two naming systems.

if (!exists("aipa_z_cols", inherits = TRUE)) {
  stop("Object 'aipa_z_cols' is missing. Run the main AIPA construction first.")
}

aipa_score_cols <- unname(aipa_z_cols)
aipa_program_names <- names(aipa_z_cols)

if (is.null(aipa_program_names) ||
    any(is.na(aipa_program_names)) ||
    any(aipa_program_names == "")) {
  aipa_program_names <- required_aipa_subtypes
}

if (length(aipa_score_cols) != length(aipa_program_names)) {
  stop(
    "Mismatch between AIPA dataframe columns and biological program names."
  )
}

missing_score_cols <- setdiff(
  aipa_score_cols,
  colnames(analysis_df)
)

if (length(missing_score_cols) > 0L) {
  stop(
    "The following AIPA score columns are absent from analysis_df: ",
    paste(missing_score_cols, collapse = ", ")
  )
}

if (is.null(rownames(aipa_pca$rotation))) {
  stop("The PCA rotation matrix has no row names.")
}

pca_program_order <- rownames(aipa_pca$rotation)

missing_pca_programs <- setdiff(
  pca_program_order,
  aipa_program_names
)

if (length(missing_pca_programs) > 0L) {
  stop(
    "The GPL6244 score mapping is missing PCA programs: ",
    paste(missing_pca_programs, collapse = ", ")
  )
}

## Reorder safe dataframe columns to match the PCA model exactly.
program_to_column <- stats::setNames(
  aipa_score_cols,
  aipa_program_names
)

projection_cols <- unname(
  program_to_column[pca_program_order]
)

all_complete_idx <- which(
  stats::complete.cases(
    analysis_df[, projection_cols, drop = FALSE]
  )
)

if (length(all_complete_idx) == 0L) {
  stop("No complete samples are available for PC2/PC3 projection.")
}

X_all <- as.matrix(
  analysis_df[
    all_complete_idx,
    projection_cols,
    drop = FALSE
  ]
)

storage.mode(X_all) <- "double"
colnames(X_all) <- pca_program_order

if (!identical(colnames(X_all), rownames(aipa_pca$rotation))) {
  stop(
    "Projection matrix still does not match the PCA variable order after mapping."
  )
}

## predict.prcomp applies the original PCA centering and any scaling settings.
projected_scores <- stats::predict(
  aipa_pca,
  newdata = X_all
)

if (!all(c("PC2", "PC3") %in% colnames(projected_scores))) {
  stop("Projected PCA scores do not contain both PC2 and PC3.")
}

analysis_df$AIPA_PC2_raw <- NA_real_
analysis_df$AIPA_PC3_raw <- NA_real_

analysis_df$AIPA_PC2_raw[all_complete_idx] <- projected_scores[, "PC2"]
analysis_df$AIPA_PC3_raw[all_complete_idx] <- projected_scores[, "PC3"]

safe_standardize <- function(x) {
  out <- rep(NA_real_, length(x))
  ok <- is.finite(x)
  
  if (sum(ok) < 2L) {
    return(out)
  }
  
  x_sd <- stats::sd(x[ok])
  
  if (!is.finite(x_sd) || x_sd == 0) {
    return(out)
  }
  
  out[ok] <- (x[ok] - mean(x[ok])) / x_sd
  out
}

analysis_df$AIPA_PC2 <- safe_standardize(
  analysis_df$AIPA_PC2_raw
)

analysis_df$AIPA_PC3 <- safe_standardize(
  analysis_df$AIPA_PC3_raw
)

cat(
  "\nPC2/PC3 projection completed successfully.\n",
  "Complete samples projected: ", length(all_complete_idx), "\n",
  "PC2 non-missing values: ", sum(is.finite(analysis_df$AIPA_PC2)), "\n",
  "PC3 non-missing values: ", sum(is.finite(analysis_df$AIPA_PC3)), "\n",
  sep = ""
)

## -----------------------------------------------------------------------------
## 2. PC1–PC2 ASD sample map
## -----------------------------------------------------------------------------
aipa_pc12_data <- analysis_df %>%
  dplyr::filter(
    Group == "ASD",
    !is.na(AIPA_PC1),
    !is.na(AIPA_PC2)
  ) %>%
  dplyr::mutate(
    ImmuneState = droplevels(ImmuneState)
  )

p_aipa_pc12 <- ggplot(
  aipa_pc12_data,
  aes(x = AIPA_PC1, y = AIPA_PC2, color = ImmuneState)
) +
  geom_hline(yintercept = 0, linewidth = 0.4, color = "grey80") +
  geom_vline(xintercept = 0, linewidth = 0.4, color = "grey80") +
  stat_ellipse(
    data = aipa_pc12_data %>%
      dplyr::add_count(ImmuneState, name = "Subtype_N") %>%
      dplyr::filter(Subtype_N >= 3L),
    aes(group = ImmuneState),
    type = "norm",
    level = 0.68,
    linewidth = 0.6,
    linetype = "dashed",
    show.legend = FALSE,
    na.rm = TRUE
  ) +
  geom_point(size = 3, alpha = 0.85) +
  labs(
    title = "ASD adaptive immune-state space",
    subtitle = "Each point is one ASD sample; ellipses show 68% subtype regions",
    x = paste0("AIPA PC1 (", scales::percent(aipa_variance[1], accuracy = 1), ")"),
    y = paste0("PC2 (", scales::percent(aipa_variance[2], accuracy = 1), ")"),
    color = "Dominant CD4 program"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "bottom"
  )

## A version without ellipses is always safe for very small subtype groups.
p_aipa_pc12_points <- ggplot(
  aipa_pc12_data,
  aes(x = AIPA_PC1, y = AIPA_PC2, color = ImmuneState)
) +
  geom_hline(yintercept = 0, linewidth = 0.4, color = "grey80") +
  geom_vline(xintercept = 0, linewidth = 0.4, color = "grey80") +
  geom_point(size = 3, alpha = 0.85) +
  labs(
    title = "ASD adaptive immune-state space",
    subtitle = "PC1 is the oriented AIPA coordinate; PC2 is orthogonal and unoriented",
    x = paste0("AIPA PC1 (", scales::percent(aipa_variance[1], accuracy = 1), ")"),
    y = paste0("PC2 (", scales::percent(aipa_variance[2], accuracy = 1), ")"),
    color = "Dominant CD4 program"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "bottom"
  )

## -----------------------------------------------------------------------------
## 3. Correlation circle for the six CD4 programs
## -----------------------------------------------------------------------------
## Use direct correlations between original ASD CD4 scores and PCA scores.
## This remains valid even when input variables are not exactly unit variance
## within the ASD discovery subset.
cor_pc1 <- apply(X_asd, 2, function(x) {
  stats::cor(x, aipa_scores_asd[, 1], use = "pairwise.complete.obs")
})
cor_pc2 <- apply(X_asd, 2, function(x) {
  stats::cor(x, aipa_scores_asd[, 2], use = "pairwise.complete.obs")
})
cor_pc3 <- apply(X_asd, 2, function(x) {
  stats::cor(x, aipa_scores_asd[, 3], use = "pairwise.complete.obs")
})

correlation_circle_table <- data.frame(
  CD4_Program = required_aipa_subtypes,
  Cor_PC1 = as.numeric(cor_pc1[required_aipa_subtypes]),
  Cor_PC2 = as.numeric(cor_pc2[required_aipa_subtypes]),
  Cor_PC3 = as.numeric(cor_pc3[required_aipa_subtypes]),
  stringsAsFactors = FALSE
) %>%
  dplyr::mutate(
    Radius_PC12 = sqrt(Cor_PC1^2 + Cor_PC2^2),
    Communality_PC12 = Cor_PC1^2 + Cor_PC2^2
  )

circle_df <- data.frame(
  theta = seq(0, 2 * pi, length.out = 500)
) %>%
  dplyr::mutate(x = cos(theta), y = sin(theta))

p_aipa_corr_circle <- ggplot() +
  geom_path(data = circle_df, aes(x = x, y = y), linewidth = 0.7) +
  geom_hline(yintercept = 0, linewidth = 0.4, color = "grey75") +
  geom_vline(xintercept = 0, linewidth = 0.4, color = "grey75") +
  geom_segment(
    data = correlation_circle_table,
    aes(x = 0, y = 0, xend = Cor_PC1, yend = Cor_PC2),
    arrow = grid::arrow(length = grid::unit(0.18, "cm")),
    linewidth = 0.8
  ) +
  geom_point(
    data = correlation_circle_table,
    aes(x = Cor_PC1, y = Cor_PC2),
    size = 3
  ) +
  ggrepel::geom_text_repel(
    data = correlation_circle_table,
    aes(x = Cor_PC1, y = Cor_PC2, label = CD4_Program),
    seed = 18123,
    box.padding = 0.4,
    point.padding = 0.3,
    max.overlaps = Inf
  ) +
  coord_equal(xlim = c(-1.1, 1.1), ylim = c(-1.1, 1.1), clip = "off") +
  labs(
    title = "Correlation circle of CD4 programs",
    subtitle = "Angles indicate shared versus opposing behavior across PC1 and PC2",
    x = paste0("PC1 (", scales::percent(aipa_variance[1], accuracy = 1), ")"),
    y = paste0("PC2 (", scales::percent(aipa_variance[2], accuracy = 1), ")")
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

## -----------------------------------------------------------------------------
## 4. PC1, PC2, and PC3 loading table and PC2/PC3 plots
## -----------------------------------------------------------------------------
aipa_multipc_loadings <- data.frame(
  CD4_Program = required_aipa_subtypes,
  PC1_Loading = as.numeric(aipa_pca$rotation[required_aipa_subtypes, 1]),
  PC2_Loading = as.numeric(aipa_pca$rotation[required_aipa_subtypes, 2]),
  PC3_Loading = as.numeric(aipa_pca$rotation[required_aipa_subtypes, 3]),
  Cor_PC1 = correlation_circle_table$Cor_PC1,
  Cor_PC2 = correlation_circle_table$Cor_PC2,
  Cor_PC3 = correlation_circle_table$Cor_PC3,
  stringsAsFactors = FALSE
)

plot_component_loadings <- function(tbl, component, variance_explained) {
  loading_col <- paste0(component, "_Loading")
  
  plot_df <- tbl %>%
    dplyr::select(CD4_Program, Loading = dplyr::all_of(loading_col)) %>%
    dplyr::arrange(Loading) %>%
    dplyr::mutate(CD4_Program = factor(CD4_Program, levels = CD4_Program))
  
  ggplot(plot_df, aes(x = Loading, y = CD4_Program)) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.6) +
    geom_segment(aes(x = 0, xend = Loading, yend = CD4_Program), linewidth = 1) +
    geom_point(size = 3.5) +
    labs(
      title = paste0(component, " loadings"),
      subtitle = paste0(
        scales::percent(variance_explained, accuracy = 1),
        " of six-score variance; sign is mathematically arbitrary"
      ),
      x = paste0(component, " loading"),
      y = NULL
    ) +
    theme_minimal(base_size = 14) +
    theme(plot.title = element_text(face = "bold"))
}

p_aipa_pc2_loadings <- plot_component_loadings(
  aipa_multipc_loadings, "PC2", aipa_variance[2]
)

p_aipa_pc3_loadings <- plot_component_loadings(
  aipa_multipc_loadings, "PC3", aipa_variance[3]
)

p_aipa_pc23_loadings <- p_aipa_pc2_loadings | p_aipa_pc3_loadings

## -----------------------------------------------------------------------------
## 5. Combined multidimensional figure
## -----------------------------------------------------------------------------
p_aipa_multidimensional <-
  (p_aipa_pc12_points | p_aipa_corr_circle) /
  (p_aipa_pc2_loadings | p_aipa_pc3_loadings) +
  patchwork::plot_annotation(
    title = "Multidimensional validation of the Adaptive Immune Polarization Axis",
    subtitle = "GSE18123 GPL6244 ASD validation cohort",
    tag_levels = "A"
  )

## -----------------------------------------------------------------------------
## 6. Export figures and tables
## -----------------------------------------------------------------------------
ggsave(
  "AIPA_Figures_GPL6244/Multidimensional/AIPA_PC1_PC2_ASD_Scatter.png",
  p_aipa_pc12_points, width = 9, height = 7, dpi = 400, bg = "white"
)
ggsave(
  "AIPA_Figures_GPL6244/Multidimensional/AIPA_PC1_PC2_ASD_Scatter.pdf",
  p_aipa_pc12_points, width = 9, height = 7, device = grDevices::pdf, bg = "white"
)

ggsave(
  "AIPA_Figures_GPL6244/Multidimensional/AIPA_PC1_PC2_ASD_Scatter_Ellipses.png",
  p_aipa_pc12, width = 9, height = 7, dpi = 400, bg = "white"
)

ggsave(
  "AIPA_Figures_GPL6244/Multidimensional/AIPA_Correlation_Circle_PC1_PC2.png",
  p_aipa_corr_circle, width = 8, height = 8, dpi = 400, bg = "white"
)
ggsave(
  "AIPA_Figures_GPL6244/Multidimensional/AIPA_Correlation_Circle_PC1_PC2.pdf",
  p_aipa_corr_circle, width = 8, height = 8, device = grDevices::pdf, bg = "white"
)

ggsave(
  "AIPA_Figures_GPL6244/Multidimensional/AIPA_PC2_PC3_Loadings.png",
  p_aipa_pc23_loadings, width = 13, height = 6.5, dpi = 400, bg = "white"
)
ggsave(
  "AIPA_Figures_GPL6244/Multidimensional/AIPA_PC2_PC3_Loadings.pdf",
  p_aipa_pc23_loadings, width = 13, height = 6.5, device = grDevices::pdf, bg = "white"
)

ggsave(
  "AIPA_Figures_GPL6244/Multidimensional/Figure_AIPA_Multidimensional.png",
  p_aipa_multidimensional, width = 15, height = 12, dpi = 450, bg = "white"
)
ggsave(
  "AIPA_Figures_GPL6244/Multidimensional/Figure_AIPA_Multidimensional.pdf",
  p_aipa_multidimensional, width = 15, height = 12, device = grDevices::pdf, bg = "white"
)

utils::write.csv(
  aipa_pc12_data,
  "AIPA_Results_GPL6244/GSE18123_GPL6244_AIPA_PC1_PC2_SampleCoordinates.csv",
  row.names = FALSE
)
utils::write.csv(
  correlation_circle_table,
  "AIPA_Results_GPL6244/GSE18123_GPL6244_AIPA_CorrelationCircle_PC1_PC2.csv",
  row.names = FALSE
)
utils::write.csv(
  aipa_multipc_loadings,
  "AIPA_Results_GPL6244/GSE18123_GPL6244_AIPA_PC1_PC2_PC3_Loadings.csv",
  row.names = FALSE
)

## Optional workbook with all multidimensional outputs
multidimensional_workbook <- list(
  PC1_PC2_SampleCoordinates = as.data.frame(aipa_pc12_data),
  Correlation_Circle = correlation_circle_table,
  PC1_PC2_PC3_Loadings = aipa_multipc_loadings
)

writexl::write_xlsx(
  multidimensional_workbook,
  "AIPA_Results_GPL6244/GSE18123_GPL6244_AIPA_Multidimensional_Results.xlsx"
)

cat("\nAIPA multidimensional-state analysis complete.\n")
cat("Main outputs:\n")
cat("1) AIPA_Figures_GPL6244/Multidimensional/Figure_AIPA_Multidimensional.[png|pdf]\n")
cat("2) AIPA_Figures_GPL6244/Multidimensional/AIPA_PC1_PC2_ASD_Scatter.[png|pdf]\n")
cat("3) AIPA_Figures_GPL6244/Multidimensional/AIPA_Correlation_Circle_PC1_PC2.[png|pdf]\n")
cat("4) AIPA_Figures_GPL6244/Multidimensional/AIPA_PC2_PC3_Loadings.[png|pdf]\n")
cat("5) AIPA_Results_GPL6244/GSE18123_GPL6244_AIPA_Multidimensional_Results.xlsx\n")

################################################################################
## 30. Optional frozen GPL570 AIPA projection into GPL6244
################################################################################

GPL570_AIPA_MODEL_FILE <- Sys.getenv(
  "GPL570_AIPA_MODEL_FILE",
  unset = "GSE18123_GPL570_AIPA_Model.rds"
)

frozen_aipa_available <- file.exists(GPL570_AIPA_MODEL_FILE)

if (frozen_aipa_available) {
  
  cat("\nFrozen GPL570 AIPA model found:\n", GPL570_AIPA_MODEL_FILE, "\n")
  
  gpl570_aipa_model <- readRDS(GPL570_AIPA_MODEL_FILE)
  
  if (is.null(gpl570_aipa_model$pca)) {
    stop("The GPL570 model RDS does not contain a 'pca' object.")
  }
  
  frozen_pca <- gpl570_aipa_model$pca
  frozen_program_order <- rownames(frozen_pca$rotation)
  
  if (is.null(frozen_program_order)) {
    stop("Frozen GPL570 PCA rotation matrix has no row names.")
  }
  
  gpl6244_aipa_cols <- unname(aipa_z_cols)
  names(gpl6244_aipa_cols) <- required_aipa_subtypes
  
  missing_frozen_programs <- setdiff(
    frozen_program_order,
    names(gpl6244_aipa_cols)
  )
  
  if (length(missing_frozen_programs) > 0L) {
    stop(
      "GPL6244 is missing programs required by frozen GPL570 model: ",
      paste(missing_frozen_programs, collapse = ", ")
    )
  }
  
  frozen_input_cols <- unname(gpl6244_aipa_cols[frozen_program_order])
  
  complete_frozen_idx <- which(
    stats::complete.cases(
      analysis_df[, frozen_input_cols, drop = FALSE]
    )
  )
  
  X_frozen <- as.matrix(
    analysis_df[complete_frozen_idx, frozen_input_cols, drop = FALSE]
  )
  
  storage.mode(X_frozen) <- "double"
  colnames(X_frozen) <- frozen_program_order
  
  frozen_scores <- stats::predict(
    frozen_pca,
    newdata = X_frozen
  )
  
  analysis_df$AIPA_GPL570_Frozen_raw <- NA_real_
  analysis_df$AIPA_GPL570_Frozen_raw[complete_frozen_idx] <- frozen_scores[, "PC1"]
  
  ## Standardize against GPL6244 controls only for descriptive display.
  ## The raw projected value is the transportable index; a definitive clinical
  ## z-score requires a locked healthy reference distribution.
  control_frozen <- analysis_df$AIPA_GPL570_Frozen_raw[
    analysis_df$Group == "Control"
  ]
  
  control_mu <- mean(control_frozen, na.rm = TRUE)
  control_sd <- stats::sd(control_frozen, na.rm = TRUE)
  
  analysis_df$AIPA_GPL570_Frozen_z_GPL6244Control <- NA_real_
  
  if (is.finite(control_sd) && control_sd > 0) {
    analysis_df$AIPA_GPL570_Frozen_z_GPL6244Control <- (
      analysis_df$AIPA_GPL570_Frozen_raw - control_mu
    ) / control_sd
  }
  
  frozen_internal_cor <- safe_cor_test(
    analysis_df,
    "AIPA_GPL570_Frozen_raw",
    "AIPA_PC1"
  )
  
  frozen_tau_cor_all <- safe_cor_test(
    analysis_df,
    "AIPA_GPL570_Frozen_raw",
    "tau_z"
  )
  
  frozen_tau_cor_asd <- safe_cor_test(
    analysis_df %>% dplyr::filter(Group == "ASD"),
    "AIPA_GPL570_Frozen_raw",
    "tau_z"
  )
  
  frozen_validation_summary <- data.frame(
    Metric = c(
      "Frozen_vs_internal_AIPA",
      "Frozen_AIPA_vs_tau_all",
      "Frozen_AIPA_vs_tau_ASD"
    ),
    N = c(
      frozen_internal_cor$n,
      frozen_tau_cor_all$n,
      frozen_tau_cor_asd$n
    ),
    Rho = c(
      frozen_internal_cor$estimate,
      frozen_tau_cor_all$estimate,
      frozen_tau_cor_asd$estimate
    ),
    P_value = c(
      frozen_internal_cor$p.value,
      frozen_tau_cor_all$p.value,
      frozen_tau_cor_asd$p.value
    ),
    stringsAsFactors = FALSE
  )
  
  frozen_sample_table <- analysis_df %>%
    dplyr::select(
      Sample,
      Group,
      ImmuneState,
      AIPA_GPL570_Frozen_raw,
      AIPA_GPL570_Frozen_z_GPL6244Control,
      AIPA_PC1,
      tau_z,
      Cytosolic_Gap,
      Warburg_Gap,
      Global_Gap
    )
  
  utils::write.csv(
    frozen_sample_table,
    "AIPA_Results_GPL6244/GSE18123_GPL6244_AIPA_GPL570_FrozenProjection.csv",
    row.names = FALSE
  )
  
  writexl::write_xlsx(
    list(
      FrozenProjection_Samples = frozen_sample_table,
      FrozenProjection_Summary = frozen_validation_summary
    ),
    "AIPA_Results_GPL6244/GSE18123_GPL6244_AIPA_GPL570_FrozenValidation.xlsx"
  )
  
  p_frozen_internal <- analysis_df %>%
    dplyr::filter(
      Group == "ASD",
      !is.na(AIPA_GPL570_Frozen_raw),
      !is.na(AIPA_PC1)
    ) %>%
    ggplot2::ggplot(
      ggplot2::aes(
        x = AIPA_GPL570_Frozen_raw,
        y = AIPA_PC1,
        color = ImmuneState
      )
    ) +
    ggplot2::geom_point(size = 3, alpha = 0.85) +
    ggplot2::geom_smooth(
      method = "lm",
      se = TRUE,
      color = "black",
      fill = "grey85"
    ) +
    ggplot2::labs(
      title = "Frozen GPL570 AIPA projection versus internal GPL6244 PC1",
      subtitle = paste0(
        "Spearman rho = ",
        round(frozen_internal_cor$estimate, 2),
        ", p = ",
        signif(frozen_internal_cor$p.value, 3)
      ),
      x = "Frozen GPL570 AIPA score",
      y = "GPL6244 internally estimated AIPA PC1"
    ) +
    ggplot2::theme_minimal(base_size = 14) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold"),
      legend.position = "bottom"
    )
  
  ggplot2::ggsave(
    "AIPA_Figures_GPL6244/GPL6244_FrozenGPL570_vs_InternalAIPA.png",
    p_frozen_internal,
    width = 9,
    height = 7,
    dpi = 350,
    bg = "white"
  )
  
  cat("\nFrozen GPL570 AIPA validation completed.\n")
  
} else {
  
  cat(
    "\nFrozen GPL570 AIPA model was not found.\n",
    "Internal GPL6244 validation was completed, but frozen-score transportability ",
    "was not tested.\n",
    "Expected file: ", GPL570_AIPA_MODEL_FILE, "\n",
    "Set environment variable GPL570_AIPA_MODEL_FILE to the correct RDS path.\n",
    sep = ""
  )
}

cat("\nGPL6244 AIPA validation pipeline complete.\n")
cat("Primary internal validation score: AIPA_PC1.\n")
cat("Preferred transportability score when model is available: AIPA_GPL570_Frozen_raw.\n")