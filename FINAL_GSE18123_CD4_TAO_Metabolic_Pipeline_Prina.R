################################################################################
## GSE18123 CD4+ T-cell immunometabolic analysis pipeline
##
## Dataset: GSE18123, Affymetrix Human Genome U133 Plus 2.0 Array / GPL570
##
## Purpose:
##   1. Load GEO-deposited PLIER-summarized microarray expression data.
##   2. Apply log2 transformation and quantile normalization.
##   3. Collapse Affymetrix probes to Ensembl gene identifiers.
##   4. Score TAO metabolic modules and CD4+ T-cell subtype signatures.
##   5. Assign dominant ASD CD4+ immune phenotype using a conservative
##      margin-based rule.
##   6. Calculate CECR, MECR, Warburg-like index, CID, MIS, and Gap metrics.
##   7. Perform immune-state comparisons, correlations, ROC/AUC, and export
##      tables/figures for manuscript use.
##
## Methodological note:
##   The input matrix is GEO-deposited PLIER-summarized microarray intensity data, not RNA-seq
##   count data. Therefore edgeR TMM/logCPM normalization is not used. The correct
##   workflow is log2 transformation followed by quantile normalization.
##
## Analysis support:
##   Pipeline reviewed and refined with assistance from Prina / ChatGPT.
################################################################################

## 0. Setup ---------------------------------------------------------------------
rm(list = ls())
options(stringsAsFactors = FALSE)

#setwd("~/Desktop/GSE18123_GLP570second_version")
setwd("~/Desktop/TAO/Cofactors")
## 1. Libraries -----------------------------------------------------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(readxl)
  library(AnnotationDbi)
  library(hgu133plus2.db)
  library(limma)
  library(effsize)
  library(pROC)
  library(writexl)
  library(ggplot2)
})

if (!requireNamespace("preprocessCore", quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install("preprocessCore", ask = FALSE)
}
suppressPackageStartupMessages(library(preprocessCore))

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

  ct <- cor.test(sub[[xcol]], sub[[ycol]], method = method, exact = FALSE)
  list(estimate = unname(ct$estimate), p.value = ct$p.value, n = nrow(sub))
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

    x1 <- sub_df %>% dplyr::filter(ImmuneState == g1) %>% dplyr::pull(dplyr::all_of(metric_col))
    x2 <- sub_df %>% dplyr::filter(ImmuneState == g2) %>% dplyr::pull(dplyr::all_of(metric_col))

    n1 <- length(x1)
    n2 <- length(x2)

    if (n1 < 2 || n2 < 2) {
      return(data.frame(
        Metric = metric_col, Group1 = g1, Group2 = g2,
        N_g1 = n1, N_g2 = n2,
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
      p_raw = suppressWarnings(wilcox.test(x1, x2)$p.value),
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
        is.na(p_adj)   ~ "",
        p_adj < 0.001  ~ "***",
        p_adj < 0.01   ~ "**",
        p_adj < 0.05   ~ "*",
        TRUE           ~ ""
      )
    ) %>%
    dplyr::arrange(p_adj)
}

## 3. Load expression and phenotype files --------------------------------------
exprSet <- read.csv(
  "GSE18123_expression_transposed.csv",
  row.names = 1,
  check.names = FALSE
)

pheno_raw <- read.csv(
  "pheno.csv",
  row.names = 1,
  check.names = FALSE
)

## Build diagnosis vector
if ("diagnosis:ch1" %in% colnames(pheno_raw)) {
  diag_vec <- pheno_raw$`diagnosis:ch1`
} else {
  diag_candidates <- grep(
    "diagnosis|disease|phenotype|characteristics|source|title",
    colnames(pheno_raw),
    ignore.case = TRUE,
    value = TRUE
  )
  
  if (length(diag_candidates) == 0) {
    stop("Could not find diagnosis column in pheno_raw.")
  }
  
  diag_vec <- apply(
    pheno_raw[, diag_candidates, drop = FALSE],
    1,
    paste,
    collapse = " "
  )
}

diag_vec <- clean_text(diag_vec)

pheno <- data.frame(
  GSM = trimws(as.character(pheno_raw$geo_accession)),
  diagnosis_text = diag_vec,
  Group = ifelse(
    grepl("autism|ASD|PDD|Asperger", diag_vec, ignore.case = TRUE),
    "ASD",
    "Control"
  ),
  stringsAsFactors = FALSE
) %>%
  dplyr::filter(GSM != "", !is.na(GSM))

cat("Phenotype table:", nrow(pheno), "samples\n")
print(table(pheno$Group))

## 4. Expression orientation and sample alignment -------------------------------
## Required orientation: Affymetrix probes as rows, GSM samples as columns.
if (!any(grepl("^GSM", colnames(exprSet))) && any(grepl("^GSM", rownames(exprSet)))) {
  exprSet <- as.data.frame(t(exprSet))
}

colnames(exprSet) <- trimws(colnames(exprSet))

if (!all(grepl("^GSM", colnames(exprSet)))) {
  stop("Expression column names do not appear to be GSM IDs. Check CSV layout before continuing.")
}

common <- intersect(colnames(exprSet), pheno$GSM)

cat("Expression/phenotype overlap:", length(common), "samples\n")

if (length(common) == 0) {
  stop("No overlap between expression columns and phenotype GSM IDs.")
}

expr_mat_raw <- as.matrix(exprSet[, common, drop = FALSE])

pheno <- pheno %>%
  dplyr::filter(GSM %in% common) %>%
  dplyr::arrange(match(GSM, common))

expr_mat_raw <- expr_mat_raw[, pheno$GSM, drop = FALSE]

stopifnot(identical(colnames(expr_mat_raw), pheno$GSM))

group <- factor(pheno$Group, levels = c("Control", "ASD"))

cat("Aligned expression matrix:", nrow(expr_mat_raw), "probes x", ncol(expr_mat_raw), "samples\n")
cat("Controls:", sum(group == "Control"), "| ASD:", sum(group == "ASD"), "\n")

## 5. MAS5 log2 transformation and quantile normalization -----------------------
## MAS5 intensities are linear microarray signal values. They are converted to
## log2 scale and then quantile-normalized across samples.
expr_mat_raw <- as.data.frame(expr_mat_raw, check.names = FALSE)
expr_mat_raw[] <- lapply(expr_mat_raw, function(x) as.numeric(as.character(x)))
expr_mat_raw <- as.matrix(expr_mat_raw)
rownames(expr_mat_raw) <- rownames(exprSet)

cat("NAs after numeric conversion:", sum(is.na(expr_mat_raw)), "\n")

if (any(expr_mat_raw <= 0, na.rm = TRUE)) {
  warning("Non-positive expression values detected; adding offset of 1 before log2 transformation.")
  expr_mat_raw <- expr_mat_raw + 1
}

expr_log2 <- log2(expr_mat_raw)

expr_qn <- preprocessCore::normalize.quantiles(expr_log2)
dimnames(expr_qn) <- dimnames(expr_log2)

cat("After log2 + quantile normalization:", nrow(expr_qn), "probes x", ncol(expr_qn), "samples\n")
cat("Median range after quantile normalization:", range(apply(expr_qn, 2, median)), "\n")

expr_mat <- expr_qn

## 6. Probe-to-Ensembl mapping and probe collapse -------------------------------
## If multiple probes map to the same Ensembl gene, retain the probe with the
## highest mean expression across samples.
rownames(expr_mat) <- gsub("^X", "", rownames(expr_mat))

## Force mapping table to plain data.frame / character columns
mapping_table <- AnnotationDbi::select(
  hgu133plus2.db,
  keys    = rownames(expr_mat),
  columns = "ENSEMBL",
  keytype = "PROBEID"
)

mapping_table <- as.data.frame(mapping_table, stringsAsFactors = FALSE)

mapping_table <- mapping_table %>%
  dplyr::mutate(
    PROBEID = as.character(PROBEID),
    ENSEMBL = as.character(ENSEMBL)
  ) %>%
  dplyr::filter(!is.na(ENSEMBL), ENSEMBL != "") %>%
  dplyr::distinct(PROBEID, ENSEMBL)

sample_cols <- colnames(expr_mat)

expr_df <- as.data.frame(expr_mat, check.names = FALSE)
expr_df[] <- lapply(expr_df, function(x) as.numeric(as.character(x)))

expr_ensg <- expr_df %>%
  tibble::rownames_to_column("PROBEID") %>%
  dplyr::mutate(PROBEID = as.character(PROBEID)) %>%
  dplyr::inner_join(mapping_table, by = "PROBEID") %>%
  dplyr::mutate(
    probe_mean = rowMeans(
      dplyr::select(., dplyr::all_of(sample_cols)),
      na.rm = TRUE
    )
  ) %>%
  dplyr::arrange(ENSEMBL, dplyr::desc(probe_mean)) %>%
  dplyr::group_by(ENSEMBL) %>%
  dplyr::summarise(
    dplyr::across(dplyr::all_of(sample_cols), ~ dplyr::first(.x)),
    .groups = "drop"
  ) %>%
  tibble::column_to_rownames("ENSEMBL") %>%
  as.matrix()

cat("Final ENSG matrix:", nrow(expr_ensg), "genes x", ncol(expr_ensg), "samples\n")

## Final normalized GPL570 expression matrix
logcpm_full <- expr_ensg

#save(logcpm_full,
#     file = "τ-Axis_Results/logcpm_gpl570.RData")

cat("Final expression matrix assigned to logcpm_full:",
    nrow(logcpm_full), "genes x",
    ncol(logcpm_full), "samples\n")

## 7. Load TAO metabolic gene modules ------------------------------------------
gene_tao <- readxl::read_excel("Gene_TAO.xlsx", sheet = "Tabelle9") %>%
  dplyr::mutate(
    ENSG       = clean_id(ENSG),
    GeneSymbol = clean_text(GeneSymbol),
    Modules    = clean_text(Modules),
    Enzyme     = as.character(Enzyme),
    Category   = as.character(Category)
  ) %>%
  dplyr::filter(!is.na(ENSG), ENSG != "") %>%
  dplyr::distinct(ENSG, .keep_all = TRUE) %>%
  dplyr::select(ENSG, GeneSymbol, Modules, Enzyme, Category)

cat("Loaded", nrow(gene_tao), "genes from Gene_TAO.xlsx\n")

## 8. Load CD4+ subtype classifier ---------------------------------------------
cd4_classifier <- readxl::read_excel("T_CD4_2.xlsx") %>%
  dplyr::mutate(
    ENSG         = clean_id(ENSG),
    GeneSymbol   = clean_text(GeneSymbol),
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
cat("CD4 subtype distribution in classifier:\n")
print(table(cd4_classifier$TCD4_Subtype))

preferred_cd4_order <- c("TH1", "TH2", "TH17", "Tfh", "FOXP3 Treg", "Tr1-like")
cd4_subtypes <- preferred_cd4_order[preferred_cd4_order %in% unique(cd4_classifier$TCD4_Subtype)]
extra_subtypes <- setdiff(unique(cd4_classifier$TCD4_Subtype), cd4_subtypes)
cd4_subtypes <- c(cd4_subtypes, extra_subtypes)
cd4_safe <- setNames(safe_name(cd4_subtypes), cd4_subtypes)

cat("Final CD4 subtype order:\n")
print(cd4_subtypes)

## 9. Remove CD4 classifier genes from TAO before tau scoring -------------------
## This avoids circularity between immune subtype assignment and metabolic scoring.
cd4_classifier_ensg <- unique(cd4_classifier$ENSG)

gene_tao_tau <- gene_tao %>%
  dplyr::filter(!(ENSG %in% cd4_classifier_ensg))

cat("TAO genes before CD4 exclusion:", nrow(gene_tao), "\n")
cat("TAO genes after CD4 exclusion:", nrow(gene_tao_tau), "\n")
cat("Excluded overlapping classifier genes:", nrow(gene_tao) - nrow(gene_tao_tau), "\n")

## 10. Build TAO module scores --------------------------------------------------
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

## 11. Add LDHA as single-gene Warburg-associated variable ----------------------
ldha_row <- gene_tao %>%
  dplyr::filter(toupper(GeneSymbol) == "LDHA") %>%
  dplyr::select(ENSG, GeneSymbol, Modules)

if (nrow(ldha_row) == 0) stop("LDHA was not found in Gene_TAO.xlsx / Tabelle9.")

ldha_ensg <- intersect(ldha_row$ENSG, rownames(logcpm_full))
if (length(ldha_ensg) == 0) stop("LDHA is present in Gene_TAO.xlsx but absent after mapping.")

scores_df$LDHA <- score_single_gene(logcpm_full, ldha_ensg[1])
cat("LDHA added using ENSG:", ldha_ensg[1], "\n")

## 12. Tau-index calculation ----------------------------------------------------
tau_module_names <- intersect(tau_module_names, colnames(scores_df))
module_mat <- as.matrix(scores_df[, tau_module_names, drop = FALSE])

tau_weights <- setNames(rep(1, length(tau_module_names)), tau_module_names)
tau_raw <- as.numeric(module_mat %*% tau_weights[tau_module_names])
tau_z <- as.numeric(scale(tau_raw))

scores_df$tau_raw <- tau_raw
scores_df$tau_z <- tau_z

## 13. CD4 subtype scoring ------------------------------------------------------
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

for (st in cd4_subtypes) {
  raw_col <- paste0(cd4_safe[[st]], "_raw")
  z_col <- paste0(cd4_safe[[st]], "_z")

  scores_df[[raw_col]] <- score_module(logcpm_full, cd4_gene_sets[[st]])
  scores_df[[z_col]] <- as.numeric(scale(scores_df[[raw_col]]))
}

## 14. Dominant ASD CD4 phenotype assignment -----------------------------------
## Controls remain one reference category.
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

cat("\nImmuneState distribution; margin threshold =", MARGIN_THRESHOLD, "\n")
print(table(scores_df$ImmuneState, useNA = "ifany"))
cat("Ambiguous ASD samples excluded:",
    sum(scores_df$Group == "ASD" & is.na(scores_df$ImmuneState)), "\n")

final_df <- scores_df %>%
  dplyr::filter(!is.na(ImmuneState)) %>%
  dplyr::mutate(ImmuneState = factor(ImmuneState, levels = immune_levels))

cat("\nFinal immune states used for downstream analysis:\n")
print(table(final_df$ImmuneState))

## 15. Full ENSG annotation -----------------------------------------------------
cat("Building full ENSG annotation...\n")

probe2symbol <- AnnotationDbi::select(
  hgu133plus2.db,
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

## 16. Gene-level comparison function ------------------------------------------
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

## 17. Module-level comparison function ----------------------------------------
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

## 18. Control vs ASD-subtype gene/module comparisons --------------------------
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

## 19. Sample-level table -------------------------------------------------------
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
  "τ-Axis_Results/ASD_Control_CD4Subtype_Comparisons.xlsx"
)

## 20. ROC/AUC analysis ---------------------------------------------------------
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

## 21. CECR, MECR, Warburg, CID, MIS and Gap metrics ---------------------------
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

## 22. Correlation analyses -----------------------------------------------------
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

## 23. Group comparisons and summaries ----------------------------------------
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

## 24. Figures -----------------------------------------------------------------
p_density <- ggplot(sample_tau, aes(x = tau_z, color = ImmuneState, fill = ImmuneState)) +
  geom_density(alpha = 0.25, linewidth = 1.2, na.rm = TRUE) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.8) +
  labs(
    title = "Tau-axis density by immune state",
    x = "tau_z",
    y = "Density"
  ) +
  theme_minimal(base_size = 16) +
  theme(legend.position = "top", plot.title = element_text(face = "bold"))

p_tau_cecr <- ggplot(analysis_df, aes(x = tau_z, y = CECR, color = ImmuneState)) +
  geom_point(size = 3, alpha = 0.85, na.rm = TRUE) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 1, na.rm = TRUE) +
  labs(
    title = "Tau-axis vs CECR",
    x = "tau_z",
    y = "CECR = Glycolysis / (PDH + TCA + OXPHOS)"
  ) +
  theme_minimal(base_size = 15) +
  theme(plot.title = element_text(face = "bold"), legend.position = "top")

p_tau_mecr <- ggplot(analysis_df, aes(x = tau_z, y = MECR, color = ImmuneState)) +
  geom_point(size = 3, alpha = 0.85, na.rm = TRUE) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 1, na.rm = TRUE) +
  labs(
    title = "Tau-axis vs MECR",
    x = "tau_z",
    y = "MECR = (mSLP + PSA) / (PDH + TCA + OXPHOS)"
  ) +
  theme_minimal(base_size = 15) +
  theme(plot.title = element_text(face = "bold"), legend.position = "top")

p_tau_warburg <- ggplot(analysis_df, aes(x = tau_z, y = Warburg_Index, color = ImmuneState)) +
  geom_point(size = 3, alpha = 0.85, na.rm = TRUE) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 1, na.rm = TRUE) +
  labs(
    title = "Tau-axis vs Warburg-like index",
    x = "tau_z",
    y = "Warburg-like index = mean[z(Glycolysis), z(LDHA)]"
  ) +
  theme_minimal(base_size = 15) +
  theme(plot.title = element_text(face = "bold"), legend.position = "top")

p_cid_cecr <- ggplot(analysis_df, aes(x = CID, y = CECR_z, color = ImmuneState)) +
  geom_point(size = 3, alpha = 0.85, na.rm = TRUE) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 1, na.rm = TRUE) +
  labs(
    title = "CID vs CECR_z",
    x = "CID = Glycolysis induction z-score",
    y = "CECR_z"
  ) +
  theme_minimal(base_size = 15) +
  theme(plot.title = element_text(face = "bold"), legend.position = "top")

p_global_gap <- ggplot(analysis_df, aes(x = ImmuneState, y = Global_Gap, fill = ImmuneState)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA, na.rm = TRUE) +
  geom_jitter(width = 0.12, alpha = 0.7, size = 2, na.rm = TRUE) +
  labs(
    title = "Global metabolic response gap by immune state",
    x = "",
    y = "Global_Gap = Global_Response - MIS"
  ) +
  theme_minimal(base_size = 15) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "none",
    axis.text.x = element_text(angle = 20, hjust = 1)
  )

p_warburg_gap <- ggplot(analysis_df, aes(x = ImmuneState, y = Warburg_Gap, fill = ImmuneState)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA, na.rm = TRUE) +
  geom_jitter(width = 0.12, alpha = 0.7, size = 2, na.rm = TRUE) +
  labs(
    title = "Warburg induction-response gap by immune state",
    x = "",
    y = "Warburg_Gap = Warburg_Index - CID"
  ) +
  theme_minimal(base_size = 15) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "none",
    axis.text.x = element_text(angle = 20, hjust = 1)
  )

ggsave("Tau_Figures/TauAxis_Density_by_ImmuneState.png", p_density, width = 8, height = 6, dpi = 300)
ggsave("Tau_Figures/TAO_vs_CECR.png", p_tau_cecr, width = 8, height = 6, dpi = 300)
ggsave("Tau_Figures/TAO_vs_MECR.png", p_tau_mecr, width = 8, height = 6, dpi = 300)
ggsave("Tau_Figures/TAO_vs_WarburgIndex.png", p_tau_warburg, width = 8, height = 6, dpi = 300)
ggsave("Tau_Figures/CID_vs_CECRz.png", p_cid_cecr, width = 8, height = 6, dpi = 300)
ggsave("Tau_Figures/Global_Gap_by_ImmuneState.png", p_global_gap, width = 8, height = 6, dpi = 300)
ggsave("Tau_Figures/Warburg_Gap_by_ImmuneState.png", p_warburg_gap, width = 8, height = 6, dpi = 300)

## 25. Export final energy workbook --------------------------------------------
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
  "τ-Axis_Results/CECR_MECR_Warburg_TAO_CD4_CID_MIS_GAP_Analysis.xlsx"
)

cat("\nDONE.\n")
cat("Main outputs:\n")
cat("1) τ-Axis_Results/ASD_Control_CD4Subtype_Comparisons.xlsx\n")
cat("2) τ-Axis_Results/CECR_MECR_Warburg_TAO_CD4_CID_MIS_GAP_Analysis.xlsx\n")
cat("3) Tau_Figures/*.png\n")
