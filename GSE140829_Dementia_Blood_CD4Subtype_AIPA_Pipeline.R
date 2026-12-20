################################################################################
## GSE140829 Whole-Blood Dementia -- CD4+ DOMINANT-SUBTYPE exploratory variant
##
## Dataset: GSE140829, Illumina HumanHT-12 V4.0 expression beadchip / GPL15988
##          Nachun et al. 2019 -- peripheral whole blood, Control vs MCI vs AD
##
## Purpose:
##   This is a companion/exploratory variant of
##   GSE140829_Dementia_Blood_TAO_Pipeline.R. That script deliberately treated
##   ImmuneState as diagnosis alone (Control/MCI/AD) because the dementia blood
##   signal is reported as innate-immune (monocyte/neutrophil), not a T-cell
##   phenotype, and used the CD4 panel only as one composite covariate.
##
##   This script instead applies the GSE18123-ASD-style per-sample DOMINANT
##   CD4 SUBTYPE classification (margin-based, on top of the MCI/AD diagnosis)
##   to test directly whether a particular CD4 polarization co-occurs with
##   disease status or stage, even on an innate-dominated background. Every
##   step upstream of subtype assignment (parsing, normalization, nuID
##   mapping, TAO module scoring, tau-index) is identical to the main script.
##
## Caution:
##   Splitting ~134 MCI and ~204 AD samples across up to 6 CD4 subtypes will
##   produce some small cells (and some samples get excluded outright as
##   "ambiguous" -- no subtype clearly dominant). Group-size counts are
##   printed before any comparison is attempted, and any Control-vs-subtype
##   comparison with too few samples is skipped (with a message) rather than
##   halting the script, since GSE18123 had this rarely happen but a 3-way
##   diagnosis split makes small cells more likely here.
##
## Analysis support:
##   Adapted from FINAL_GSE18123_CD4_TAO_Metabolic_Pipeline_Prina.R and
##   GSE140829_Dementia_Blood_TAO_Pipeline.R with assistance from Prina / Claude.
################################################################################

## 0. Setup ---------------------------------------------------------------------
rm(list = ls())
options(stringsAsFactors = FALSE)

setwd("~/Desktop/TAO/Dementia_Blood")

## 1. Libraries -----------------------------------------------------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(readxl)
  library(data.table)
  library(AnnotationDbi)
  library(limma)
  library(effsize)
  library(pROC)
  library(writexl)
  library(ggplot2)
})

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")

if (!requireNamespace("preprocessCore", quietly = TRUE)) {
  BiocManager::install("preprocessCore", ask = FALSE)
}
suppressPackageStartupMessages(library(preprocessCore))

if (!requireNamespace("lumiHumanAll.db", quietly = TRUE)) {
  BiocManager::install("lumiHumanAll.db", ask = FALSE)
}
suppressPackageStartupMessages(library(lumiHumanAll.db))

## 2. Helper functions ------------------------------------------------------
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

run_auc <- function(data, case_group, predictor = "tau_z", ref_group = "Control") {
  sub <- data %>%
    dplyr::filter(ImmuneState %in% c(ref_group, case_group)) %>%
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

## 3. Parse GSE140829 series matrix directly ------------------------------------
series_file <- "GSE140829_series_matrix.txt"

if (!file.exists(series_file)) {
  stop("Could not find ", series_file, " in ", getwd(),
       ". Place the series matrix in the working directory before running.")
}

header_lines <- readLines(series_file, n = 65)

get_tagged_field <- function(lines, tag) {
  r <- grep(paste0("^", tag, "\t"), lines, value = TRUE)
  if (length(r) == 0) return(character(0))
  vals <- strsplit(r[1], "\t")[[1]][-1]
  gsub('^"|"$', "", vals)
}

get_char_field <- function(lines, key_prefix) {
  rows <- grep("^!Sample_characteristics_ch1", lines, value = TRUE)
  hit <- NULL
  for (r in rows) {
    vals <- strsplit(r, "\t")[[1]][-1]
    vals <- gsub('^"|"$', "", vals)
    if (any(grepl(paste0("^", key_prefix, ":"), vals))) {
      hit <- vals
      break
    }
  }
  if (is.null(hit)) return(character(0))
  trimws(sub(paste0("^", key_prefix, ":\\s*"), "", hit))
}

gsm_ids     <- get_tagged_field(header_lines, "!Sample_geo_accession")
diagnosis   <- get_char_field(header_lines, "diagnosis")
sex_vec     <- get_char_field(header_lines, "Sex")
age_vec     <- get_char_field(header_lines, "age_at_draw")
conn_vec    <- get_char_field(header_lines, "connectivity_zscore")
batch_vec   <- get_char_field(header_lines, "batch")
apoe_vec    <- get_char_field(header_lines, "apoe_status")

stopifnot(length(gsm_ids) == length(diagnosis))

pheno_raw <- data.frame(
  GSM            = trimws(gsm_ids),
  diagnosis_text = clean_text(diagnosis),
  Sex            = clean_text(sex_vec),
  Age            = suppressWarnings(as.numeric(age_vec)),
  ConnectivityZ  = suppressWarnings(as.numeric(conn_vec)),
  Batch          = clean_text(batch_vec),
  APOE           = clean_text(apoe_vec),
  stringsAsFactors = FALSE
) %>%
  dplyr::filter(GSM != "", !is.na(GSM))

pheno <- pheno_raw %>%
  dplyr::mutate(
    Group = dplyr::case_when(
      grepl("^AD$",      diagnosis_text, ignore.case = TRUE) ~ "AD",
      grepl("^MCI$",     diagnosis_text, ignore.case = TRUE) ~ "MCI",
      grepl("control",   diagnosis_text, ignore.case = TRUE) ~ "Control",
      TRUE ~ NA_character_
    )
  ) %>%
  dplyr::filter(!is.na(Group))

cat("Phenotype table:", nrow(pheno), "samples\n")
print(table(pheno$Group))

n_data_rows <- suppressWarnings(as.integer(get_tagged_field(header_lines, "!Sample_data_row_count")[1]))
if (is.na(n_data_rows)) n_data_rows <- Inf

cat("Reading expression matrix from", series_file, "(large file; may take a minute)...\n")
expr_dt <- data.table::fread(
  series_file,
  skip         = 65,
  nrows        = n_data_rows,
  header       = TRUE,
  quote        = "\"",
  sep          = "\t",
  showProgress = TRUE
)

probe_ids <- as.character(expr_dt[[1]])
exprSet <- as.matrix(expr_dt[, -1, with = FALSE])
rownames(exprSet) <- probe_ids
colnames(exprSet) <- gsub('^"|"$', "", colnames(exprSet))
storage.mode(exprSet) <- "numeric"

cat("Raw expression matrix:", nrow(exprSet), "probes x", ncol(exprSet), "samples\n")

## 4. Expression orientation and sample alignment -------------------------------
if (!any(grepl("^GSM", colnames(exprSet))) && any(grepl("^GSM", rownames(exprSet)))) {
  exprSet <- t(exprSet)
}

if (!all(grepl("^GSM", colnames(exprSet)))) {
  stop("Expression column names do not appear to be GSM IDs. Check series matrix parsing.")
}

common <- intersect(colnames(exprSet), pheno$GSM)
cat("Expression/phenotype overlap:", length(common), "samples\n")
if (length(common) == 0) stop("No overlap between expression columns and phenotype GSM IDs.")

expr_mat_raw <- exprSet[, common, drop = FALSE]

pheno <- pheno %>%
  dplyr::filter(GSM %in% common) %>%
  dplyr::arrange(match(GSM, common))

expr_mat_raw <- expr_mat_raw[, pheno$GSM, drop = FALSE]
stopifnot(identical(colnames(expr_mat_raw), pheno$GSM))

group <- factor(pheno$Group, levels = c("Control", "MCI", "AD"))

cat("Aligned expression matrix:", nrow(expr_mat_raw), "probes x", ncol(expr_mat_raw), "samples\n")
cat("Controls:", sum(group == "Control"),
    "| MCI:", sum(group == "MCI"),
    "| AD:", sum(group == "AD"), "\n")

## 5. Quantile normalization -----------------------------------------------------
cat("NAs in expression matrix:", sum(is.na(expr_mat_raw)), "\n")
cat("Value range before normalization:", paste(round(range(expr_mat_raw, na.rm = TRUE), 2), collapse = " - "), "\n")

expr_qn <- preprocessCore::normalize.quantiles(expr_mat_raw)
dimnames(expr_qn) <- dimnames(expr_mat_raw)
expr_mat <- expr_qn

cat("After quantile normalization:", nrow(expr_mat), "probes x", ncol(expr_mat), "samples\n")

## 6. Probe (nuID) to Ensembl mapping and probe collapse ------------------------
mapping_table <- AnnotationDbi::select(
  lumiHumanAll.db,
  keys    = rownames(expr_mat),
  columns = "ENSEMBL",
  keytype = "PROBEID"
)

mapping_table <- as.data.frame(mapping_table, stringsAsFactors = FALSE) %>%
  dplyr::mutate(
    PROBEID = as.character(PROBEID),
    ENSEMBL = as.character(ENSEMBL)
  ) %>%
  dplyr::filter(!is.na(ENSEMBL), ENSEMBL != "") %>%
  dplyr::distinct(PROBEID, ENSEMBL)

cat("nuIDs mapped to an ENSEMBL gene:", length(unique(mapping_table$PROBEID)),
    "of", nrow(expr_mat), "probes\n")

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

logcpm_full <- expr_ensg

## 7. Load TAO metabolic gene modules --------------------------------------------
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

## 8. Load CD4+ subtype classifier -----------------------------------------------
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
cd4_classifier_ensg <- unique(cd4_classifier$ENSG)

gene_tao_tau <- gene_tao %>%
  dplyr::filter(!(ENSG %in% cd4_classifier_ensg))

cat("TAO genes before CD4 exclusion:", nrow(gene_tao), "\n")
cat("TAO genes after CD4 exclusion:", nrow(gene_tao_tau), "\n")
cat("Excluded overlapping classifier genes:", nrow(gene_tao) - nrow(gene_tao_tau), "\n")

## 10. Build TAO module scores ---------------------------------------------------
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

## 11. Add LDHA as single-gene Warburg-associated variable ----------------------
ldha_row <- gene_tao %>%
  dplyr::filter(toupper(GeneSymbol) == "LDHA") %>%
  dplyr::select(ENSG, GeneSymbol, Modules)

if (nrow(ldha_row) == 0) stop("LDHA was not found in Gene_TAO.xlsx / Tabelle9.")

ldha_ensg <- intersect(ldha_row$ENSG, rownames(logcpm_full))
if (length(ldha_ensg) == 0) stop("LDHA is present in Gene_TAO.xlsx but absent after mapping.")

scores_df$LDHA <- score_single_gene(logcpm_full, ldha_ensg[1])
cat("LDHA added using ENSG:", ldha_ensg[1], "\n")

## 12. Tau-index calculation ------------------------------------------------------
tau_module_names <- intersect(tau_module_names, colnames(scores_df))
module_mat <- as.matrix(scores_df[, tau_module_names, drop = FALSE])

tau_weights <- setNames(rep(1, length(tau_module_names)), tau_module_names)
tau_raw <- as.numeric(module_mat %*% tau_weights[tau_module_names])
tau_z <- as.numeric(scale(tau_raw))

scores_df$tau_raw <- tau_raw
scores_df$tau_z <- tau_z

## 13. CD4 subtype scoring --------------------------------------------------------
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
}

for (st in cd4_subtypes) {
  raw_col <- paste0(cd4_safe[[st]], "_raw")
  z_col <- paste0(cd4_safe[[st]], "_z")

  scores_df[[raw_col]] <- score_module(logcpm_full, cd4_gene_sets[[st]])
  scores_df[[z_col]] <- as.numeric(scale(scores_df[[raw_col]]))
}

## 14. Dominant CD4 phenotype assignment, within MCI and within AD --------------
## Controls remain a single reference category (not subtyped), same convention
## as the GSE18123 ASD pipeline. MCI and AD samples are each assigned a
## dominant subtype only when one subtype clearly stands out (margin rule),
## producing labels like "MCI_TH1", "AD_TH17", etc.
MARGIN_THRESHOLD <- 0.0

scores_df$ImmuneState <- NA_character_
scores_df$Subtype_margin <- NA_real_
scores_df$ImmuneState[scores_df$Group == "Control"] <- "Control"

disease_idx <- which(scores_df$Group %in% c("MCI", "AD"))
z_cols <- paste0(unname(cd4_safe), "_z")

if (length(disease_idx) > 0) {
  disease_pheno_mat <- as.matrix(scores_df[disease_idx, z_cols, drop = FALSE])

  disease_assignment <- apply(disease_pheno_mat, 1, function(x) {
    valid <- !is.na(x)
    if (sum(valid) == 0L) return(NA_character_)

    x_valid <- x[valid]
    vals_sorted <- sort(x_valid, decreasing = TRUE)
    best_score <- vals_sorted[1]

    margin <- if (length(vals_sorted) >= 2L) vals_sorted[1] - vals_sorted[2] else NA_real_

    if (!is.na(margin) && margin < MARGIN_THRESHOLD) return(NA_character_)
    if (best_score <= 0) return(NA_character_)

    winner_col <- names(which.max(x_valid))
    sub("_z$", "", winner_col)
  })

  scores_df$ImmuneState[disease_idx] <- paste0(
    scores_df$Group[disease_idx], "_", disease_assignment
  )
  ## paste0 with NA on the right yields "MCI_NA" / "AD_NA" -- convert those
  ## back to NA (ambiguous / ungated samples, excluded downstream).
  scores_df$ImmuneState[disease_idx][is.na(disease_assignment)] <- NA_character_

  scores_df$Subtype_margin[disease_idx] <- apply(disease_pheno_mat, 1, function(x) {
    vals <- sort(x[!is.na(x)], decreasing = TRUE)
    if (length(vals) >= 2L) vals[1] - vals[2] else NA_real_
  })
}

present_immune_states <- c(
  "Control",
  intersect(paste0("MCI_", unname(cd4_safe)), unique(scores_df$ImmuneState)),
  intersect(paste0("AD_", unname(cd4_safe)), unique(scores_df$ImmuneState))
)

immune_levels <- present_immune_states
scores_df$ImmuneState <- factor(scores_df$ImmuneState, levels = immune_levels)

cat("\nImmuneState distribution (dominant CD4 subtype within MCI / AD); margin threshold =", MARGIN_THRESHOLD, "\n")
print(table(scores_df$ImmuneState, useNA = "ifany"))
cat("Ambiguous MCI samples excluded:",
    sum(scores_df$Group == "MCI" & is.na(scores_df$ImmuneState)), "\n")
cat("Ambiguous AD samples excluded:",
    sum(scores_df$Group == "AD" & is.na(scores_df$ImmuneState)), "\n")

final_df <- scores_df %>%
  dplyr::filter(!is.na(ImmuneState)) %>%
  dplyr::mutate(ImmuneState = factor(ImmuneState, levels = immune_levels))

cat("\nFinal immune states used for downstream analysis:\n")
print(table(final_df$ImmuneState))

## 14b. Subtype-distribution contingency: does dominant CD4 phenotype differ
## between MCI and AD (i.e. does one subtype become more/less common as
## disease progresses)? Exploratory only -- interpret cautiously given cell
## sizes reported above.
subtype_only <- final_df %>%
  dplyr::filter(Group %in% c("MCI", "AD")) %>%
  dplyr::mutate(Subtype = sub("^(MCI|AD)_", "", as.character(ImmuneState)))

subtype_contingency <- table(subtype_only$Group, subtype_only$Subtype)
cat("\nMCI vs AD dominant-subtype contingency table:\n")
print(subtype_contingency)

subtype_chisq <- tryCatch({
  if (all(dim(subtype_contingency) >= 2) && all(subtype_contingency >= 0)) {
    if (any(subtype_contingency < 5)) {
      ft <- fisher.test(subtype_contingency, simulate.p.value = TRUE, B = 10000)
      data.frame(Test = "Fisher (simulated p, small cells present)", Statistic = NA_real_, P_value = ft$p.value)
    } else {
      ct <- chisq.test(subtype_contingency)
      data.frame(Test = "Chi-squared", Statistic = unname(ct$statistic), P_value = ct$p.value)
    }
  } else {
    data.frame(Test = "Not computable (insufficient subtype diversity)", Statistic = NA_real_, P_value = NA_real_)
  }
}, error = function(e) data.frame(Test = paste("Error:", conditionMessage(e)), Statistic = NA_real_, P_value = NA_real_))

cat("MCI vs AD dominant-subtype distribution test:\n")
print(subtype_chisq)

subtype_contingency_df <- as.data.frame.matrix(subtype_contingency) %>%
  tibble::rownames_to_column("Diagnosis")

## 15. Full ENSG annotation --------------------------------------------------------
cat("Building full ENSG annotation...\n")

probe2symbol <- AnnotationDbi::select(
  lumiHumanAll.db,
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

## 16. Gene-level comparison function (skips too-small groups gracefully) -------
MIN_GROUP_N <- 5

make_gene_table <- function(g1, g2, label) {
  sub <- final_df %>% dplyr::filter(ImmuneState %in% c(g1, g2))
  n1 <- sum(sub$ImmuneState == g1)
  n2 <- sum(sub$ImmuneState == g2)

  if (n1 < MIN_GROUP_N || n2 < MIN_GROUP_N) {
    cat("Skipping gene table", label, "-- N too small (", g1, "=", n1, ",", g2, "=", n2, ")\n")
    return(NULL)
  }

  cat("Building gene table:", label, "(", g1, "=", n1, ",", g2, "=", n2, ")\n")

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

## 17. Module-level comparison function (also skips too-small groups) -----------
mod_comp <- function(g1, g2) {
  sub <- final_df %>% dplyr::filter(ImmuneState %in% c(g1, g2))
  n1 <- sum(sub$ImmuneState == g1)
  n2 <- sum(sub$ImmuneState == g2)

  if (n1 < MIN_GROUP_N || n2 < MIN_GROUP_N) {
    cat("Skipping module comparison", g1, "vs", g2, "-- N too small\n")
    return(NULL)
  }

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

## 18. Control vs <Disease>_<Subtype> gene/module comparisons -------------------
comparison_groups <- c(
  paste0("MCI_", unname(cd4_safe)),
  paste0("AD_", unname(cd4_safe))
)
comparison_groups <- comparison_groups[comparison_groups %in% levels(final_df$ImmuneState)]

gene_results <- list()
mod_results <- list()

for (g in comparison_groups) {
  gt <- make_gene_table("Control", g, paste0("Control_vs_", g))
  if (!is.null(gt)) gene_results[[paste0("Ctrl_vs_", g, "_Gene")]] <- gt

  mt <- mod_comp("Control", g)
  if (!is.null(mt)) mod_results[[paste0("Ctrl_vs_", g, "_Module")]] <- mt
}

## Same-subtype MCI vs AD contrasts (disease-progression within a phenotype),
## where both cells are present with adequate N.
shared_subtypes <- intersect(
  sub("^MCI_", "", comparison_groups[grepl("^MCI_", comparison_groups)]),
  sub("^AD_", "", comparison_groups[grepl("^AD_", comparison_groups)])
)
for (st in shared_subtypes) {
  g1 <- paste0("MCI_", st)
  g2 <- paste0("AD_", st)
  gt <- make_gene_table(g1, g2, paste0(g1, "_vs_", g2))
  if (!is.null(gt)) gene_results[[paste0(g1, "_vs_", g2, "_Gene")]] <- gt

  mt <- mod_comp(g1, g2)
  if (!is.null(mt)) mod_results[[paste0(g1, "_vs_", g2, "_Module")]] <- mt
}

## 19. Sample-level table ------------------------------------------------------------
sample_tau <- final_df %>%
  dplyr::select(
    Sample, Group, ImmuneState,
    Sex, Age, Batch, APOE, ConnectivityZ,
    dplyr::all_of(paste0(unname(cd4_safe), "_raw")),
    dplyr::all_of(paste0(unname(cd4_safe), "_z")),
    Subtype_margin,
    dplyr::all_of(tau_module_names),
    LDHA,
    tau_raw, tau_z
  )

dir.create("\u03c4-Axis_Results", showWarnings = FALSE)
dir.create("Tau_Figures", showWarnings = FALSE)

writexl::write_xlsx(
  c(
    mod_results,
    gene_results,
    list(
      Sample_TauAxis = sample_tau,
      MCIvsAD_SubtypeTable = subtype_contingency_df,
      MCIvsAD_SubtypeTest = subtype_chisq
    )
  ),
  "\u03c4-Axis_Results/Dementia_Blood_CD4Subtype_Comparisons.xlsx"
)

## 20. ROC/AUC analysis ---------------------------------------------------------------
auc_results <- lapply(comparison_groups, function(g) {
  n_g <- sum(sample_tau$ImmuneState == g)
  if (n_g < MIN_GROUP_N) return(NULL)
  res <- run_auc(sample_tau, g, predictor = "tau_z", ref_group = "Control")
  data.frame(
    Comparison = paste("Control vs", g),
    N = n_g,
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

## 21. CECR, MECR, Warburg, CID, MIS and Gap metrics -----------------------------------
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

## 22. Group comparisons and summaries --------------------------------------------------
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
    MECR_mean = mean(MECR, na.rm = TRUE),
    Warburg_Index_mean = mean(Warburg_Index, na.rm = TRUE),
    tau_z_mean = mean(tau_z, na.rm = TRUE),
    tau_z_sd = sd(tau_z, na.rm = TRUE),
    CID_mean = mean(CID, na.rm = TRUE),
    MIS_mean = mean(MIS, na.rm = TRUE),
    Cytosolic_Gap_mean = mean(Cytosolic_Gap, na.rm = TRUE),
    Warburg_Gap_mean = mean(Warburg_Gap, na.rm = TRUE),
    Global_Gap_mean = mean(Global_Gap, na.rm = TRUE),
    Age_mean = mean(Age, na.rm = TRUE),
    Pct_Female = mean(Sex == "Female", na.rm = TRUE) * 100,
    MIS_version = dplyr::first(MIS_version),
    .groups = "drop"
  )

## 23. Figures --------------------------------------------------------------------------
p_density <- ggplot(sample_tau, aes(x = tau_z, color = ImmuneState, fill = ImmuneState)) +
  geom_density(alpha = 0.2, linewidth = 0.9, na.rm = TRUE) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.8) +
  labs(
    title = "Tau-axis density by dominant CD4 phenotype (Control / MCI_x / AD_x)",
    x = "tau_z", y = "Density"
  ) +
  theme_minimal(base_size = 14) +
  theme(legend.position = "right", plot.title = element_text(face = "bold"))

p_global_gap <- ggplot(analysis_df, aes(x = ImmuneState, y = Global_Gap, fill = Group)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA, na.rm = TRUE) +
  geom_jitter(width = 0.12, alpha = 0.5, size = 1.5, na.rm = TRUE) +
  labs(
    title = "Global metabolic response gap by dominant CD4 phenotype",
    x = "", y = "Global_Gap = Global_Response - MIS"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

p_subtype_counts <- ggplot(subtype_only, aes(x = Subtype, fill = Group)) +
  geom_bar(position = "dodge") +
  labs(
    title = "Dominant CD4 subtype counts, MCI vs AD",
    x = "", y = "N samples"
  ) +
  theme_minimal(base_size = 13) +
  theme(plot.title = element_text(face = "bold"), axis.text.x = element_text(angle = 30, hjust = 1))

ggsave("Tau_Figures/CD4Subtype_TauAxis_Density.png", p_density, width = 9, height = 6, dpi = 300)
ggsave("Tau_Figures/CD4Subtype_Global_Gap.png", p_global_gap, width = 10, height = 6, dpi = 300)
ggsave("Tau_Figures/CD4Subtype_MCIvsAD_Counts.png", p_subtype_counts, width = 8, height = 6, dpi = 300)

## 24. Export final energy workbook -----------------------------------------------------
energy_excel <- list(
  Energy_SampleLevel = analysis_df,
  Energy_Summary = energy_summary,
  AUC_Table = auc_table,
  CECR_GroupComp = cecr_group_comp,
  MECR_GroupComp = mecr_group_comp,
  Warburg_GroupComp = warburg_group_comp,
  CID_GroupComp = cid_group_comp,
  MIS_GroupComp = mis_group_comp,
  CytosolicGap_Comp = cyto_gap_comp,
  WarburgGap_Comp = warburg_gap_comp,
  GlobalGap_Comp = global_gap_comp,
  MCIvsAD_SubtypeTable = subtype_contingency_df,
  MCIvsAD_SubtypeTest = subtype_chisq
)

writexl::write_xlsx(
  energy_excel,
  "\u03c4-Axis_Results/CD4Subtype_CECR_MECR_Warburg_TAO_GAP_Analysis.xlsx"
)

cat("\nDONE.\n")
cat("Main outputs:\n")
cat("1) \u03c4-Axis_Results/Dementia_Blood_CD4Subtype_Comparisons.xlsx\n")
cat("2) \u03c4-Axis_Results/CD4Subtype_CECR_MECR_Warburg_TAO_GAP_Analysis.xlsx\n")
cat("3) Tau_Figures/CD4Subtype_*.png\n")
cat("\nReminder: check the group-size printouts above (step 14) before over-\n")
cat("interpreting any single subtype cell -- small cells were skipped in the\n")
cat("gene/module comparisons but still appear in Energy_SampleLevel/Summary.\n")

################################################################################
## AIPA extension adapted for GSE140829 dementia whole-blood pipeline
##
## Discovery population:
##   MCI + AD samples with complete six-program CD4 scores.
## Controls:
##   Healthy controls are projected into the disease-derived PCA space.
## Validation:
##   AIPA is tested against diagnosis/stage, tau, metabolic gaps, TAO modules,
##   age, sex, APOE and connectivity where available.
################################################################################

for (pkg in c("patchwork", "ggrepel", "scales")) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}

cat("\nBeginning dementia AIPA analysis...\n")

dir.create("Dementia_AIPA_Results", showWarnings = FALSE, recursive = TRUE)
dir.create("Dementia_AIPA_Figures", showWarnings = FALSE, recursive = TRUE)
dir.create("Dementia_AIPA_Figures/Individual", showWarnings = FALSE, recursive = TRUE)

required_aipa_subtypes <- c("TH1", "TH2", "TH17", "Tfh", "FOXP3 Treg", "Tr1-like")
missing_aipa_subtypes <- setdiff(required_aipa_subtypes, names(cd4_safe))
if (length(missing_aipa_subtypes) > 0L) {
  stop("AIPA requires all six CD4 signatures. Missing: ",
       paste(missing_aipa_subtypes, collapse = ", "))
}

aipa_z_cols <- paste0(unname(cd4_safe[required_aipa_subtypes]), "_z")
names(aipa_z_cols) <- required_aipa_subtypes
if (!all(aipa_z_cols %in% colnames(analysis_df))) {
  stop("One or more CD4 z-score columns required for AIPA are absent.")
}

analysis_df <- analysis_df %>%
  dplyr::mutate(
    AIPA_DominantProgram = dplyr::case_when(
      Group == "Control" ~ "Control",
      grepl("_TH1$", as.character(ImmuneState)) ~ "TH1",
      grepl("_TH2$", as.character(ImmuneState)) ~ "TH2",
      grepl("_TH17$", as.character(ImmuneState)) ~ "TH17",
      grepl("_Tfh$", as.character(ImmuneState)) ~ "Tfh",
      grepl("_FOXP3_Treg$", as.character(ImmuneState)) ~ "FOXP3 Treg",
      grepl("_Tr1_like$", as.character(ImmuneState)) ~ "Tr1-like",
      TRUE ~ NA_character_
    ),
    AIPA_DominantProgram = factor(
      AIPA_DominantProgram,
      levels = c("Control", required_aipa_subtypes)
    )
  )

cat("\nAIPA dominant-program distribution:\n")
print(table(analysis_df$Group, analysis_df$AIPA_DominantProgram, useNA = "ifany"))

## 25.1 Hypothesis-directed AIPA -----------------------------------------------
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

## 25.2 Disease-derived PCA; controls projected externally --------------------
disease_complete_idx <- which(
  analysis_df$Group %in% c("MCI", "AD") &
    stats::complete.cases(analysis_df[, aipa_z_cols, drop = FALSE])
)
if (length(disease_complete_idx) < 10L) {
  stop("Too few complete MCI/AD samples for a stable six-score AIPA PCA.")
}

X_disease <- as.matrix(analysis_df[disease_complete_idx, aipa_z_cols, drop = FALSE])
colnames(X_disease) <- required_aipa_subtypes

aipa_pca <- stats::prcomp(X_disease, center = TRUE, scale. = FALSE)
all_complete_idx <- which(stats::complete.cases(analysis_df[, aipa_z_cols, drop = FALSE]))
X_all <- as.matrix(analysis_df[all_complete_idx, aipa_z_cols, drop = FALSE])
colnames(X_all) <- required_aipa_subtypes
X_all_centered <- sweep(X_all, 2, aipa_pca$center, FUN = "-")
projected_scores <- X_all_centered %*% aipa_pca$rotation

analysis_df$AIPA_PC1_raw <- NA_real_
analysis_df$AIPA_PC2_raw <- NA_real_
analysis_df$AIPA_PC1_raw[all_complete_idx] <- projected_scores[, 1]
analysis_df$AIPA_PC2_raw[all_complete_idx] <- projected_scores[, 2]

orient_cor <- suppressWarnings(stats::cor(
  analysis_df$AIPA_PC1_raw[disease_complete_idx],
  analysis_df$AIPA_H[disease_complete_idx],
  use = "complete.obs"
))
AIPA_ORIENTATION <- ifelse(is.na(orient_cor) || orient_cor >= 0, 1, -1)
analysis_df$AIPA_PC1_raw <- analysis_df$AIPA_PC1_raw * AIPA_ORIENTATION
aipa_pca$rotation[, 1] <- aipa_pca$rotation[, 1] * AIPA_ORIENTATION

analysis_df$AIPA_PC1 <- as.numeric(scale(analysis_df$AIPA_PC1_raw))
analysis_df$AIPA_PC2 <- as.numeric(scale(analysis_df$AIPA_PC2_raw))
analysis_df$AIPA_Consensus <- as.numeric(scale(
  rowMeans(cbind(analysis_df$AIPA_H, analysis_df$AIPA_PC1), na.rm = TRUE)
))
analysis_df$AIPA_Pole <- cut(
  analysis_df$AIPA_PC1,
  breaks = c(-Inf, -0.5, 0.5, Inf),
  labels = c("TH2/TH17-shifted", "Intermediate", "TH1/Tfh/Treg/Tr1-shifted")
)

## Disease-only quartiles avoid control-driven thresholds.
disease_aipa_values <- analysis_df$AIPA_PC1[analysis_df$Group %in% c("MCI", "AD")]
aipa_q <- stats::quantile(disease_aipa_values, probs = c(0.25, 0.75), na.rm = TRUE)
analysis_df$AIPA_Quartile <- NA_character_
analysis_df$AIPA_Quartile[
  analysis_df$Group %in% c("MCI", "AD") & analysis_df$AIPA_PC1 <= aipa_q[1]
] <- "Q1_TH2_TH17_pole"
analysis_df$AIPA_Quartile[
  analysis_df$Group %in% c("MCI", "AD") & analysis_df$AIPA_PC1 >= aipa_q[2]
] <- "Q4_TH1_Regulatory_pole"
analysis_df$AIPA_Quartile[
  analysis_df$Group %in% c("MCI", "AD") & is.na(analysis_df$AIPA_Quartile)
] <- "Middle_50pct"

## 25.3 PCA structure and stability --------------------------------------------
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
  Hypothesis_Weight = c(
    TH1 = 0.25, TH2 = -0.50, TH17 = -0.50,
    Tfh = 0.25, `FOXP3 Treg` = 0.25, `Tr1-like` = 0.25
  )[rownames(aipa_pca$rotation)],
  stringsAsFactors = FALSE
) %>%
  dplyr::mutate(
    PC1_Direction = ifelse(PC1_Loading >= 0,
                           "TH1/Tfh/Treg/Tr1 pole", "TH2/TH17 pole")
  ) %>%
  dplyr::arrange(dplyr::desc(PC1_Loading))

set.seed(18123)
N_PERM <- 1000L
perm_pc1 <- replicate(N_PERM, {
  X_perm <- apply(X_disease, 2, sample, replace = FALSE)
  p <- stats::prcomp(X_perm, center = TRUE, scale. = FALSE)
  (p$sdev[1]^2) / sum(p$sdev^2)
})
aipa_pc1_perm_p <- (1 + sum(perm_pc1 >= aipa_variance[1])) / (N_PERM + 1)
aipa_permutation_summary <- data.frame(
  Observed_PC1_Variance = aipa_variance[1],
  Null_Mean = mean(perm_pc1),
  Null_SD = stats::sd(perm_pc1),
  Null_95pct = unname(stats::quantile(perm_pc1, 0.95)),
  Permutation_P = aipa_pc1_perm_p,
  N_Permutations = N_PERM
)

set.seed(18124)
N_BOOT <- 1000L
boot_loadings <- matrix(
  NA_real_, nrow = N_BOOT, ncol = ncol(X_disease),
  dimnames = list(NULL, colnames(X_disease))
)
for (b in seq_len(N_BOOT)) {
  idx_b <- sample(seq_len(nrow(X_disease)), replace = TRUE)
  p_b <- try(stats::prcomp(X_disease[idx_b, , drop = FALSE], center = TRUE, scale. = FALSE), silent = TRUE)
  if (inherits(p_b, "try-error")) next
  l_b <- p_b$rotation[, 1]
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

## 25.4 Correlations and continuous metabolic models ---------------------------
make_pairwise_cor_table <- function(df, x_vars, y_vars, population_label) {
  pairs <- expand.grid(X = x_vars, Y = y_vars, stringsAsFactors = FALSE) %>%
    dplyr::filter(X != Y)
  dplyr::bind_rows(lapply(seq_len(nrow(pairs)), function(i) {
    z <- safe_cor_test(df, pairs$X[i], pairs$Y[i], method = "spearman")
    data.frame(
      Population = population_label, X = pairs$X[i], Y = pairs$Y[i],
      N = z$n, Rho = z$estimate, P_raw = z$p.value,
      stringsAsFactors = FALSE
    )
  })) %>%
    dplyr::mutate(P_adj = p.adjust(P_raw, method = "BH"))
}

aipa_core_metrics <- intersect(c(
  "tau_z", "CECR", "MECR", "Warburg_Index", "CID", "MIS",
  "Cytosolic_Gap", "Warburg_Gap", "Global_Gap", "Age", "ConnectivityZ"
), colnames(analysis_df))

aipa_corr_core <- dplyr::bind_rows(
  make_pairwise_cor_table(
    analysis_df, c("AIPA_H", "AIPA_PC1", "AIPA_Consensus"),
    aipa_core_metrics, "All_samples"
  ),
  make_pairwise_cor_table(
    analysis_df %>% dplyr::filter(Group %in% c("MCI", "AD")),
    c("AIPA_H", "AIPA_PC1", "AIPA_Consensus"),
    aipa_core_metrics, "MCI_AD_only"
  ),
  make_pairwise_cor_table(
    analysis_df %>% dplyr::filter(Group == "MCI"),
    c("AIPA_PC1"), aipa_core_metrics, "MCI_only"
  ),
  make_pairwise_cor_table(
    analysis_df %>% dplyr::filter(Group == "AD"),
    c("AIPA_PC1"), aipa_core_metrics, "AD_only"
  )
)

aipa_module_corr <- dplyr::bind_rows(
  make_pairwise_cor_table(analysis_df, "AIPA_PC1", tau_module_names, "All_samples"),
  make_pairwise_cor_table(
    analysis_df %>% dplyr::filter(Group %in% c("MCI", "AD")),
    "AIPA_PC1", tau_module_names, "MCI_AD_only"
  )
) %>% dplyr::arrange(Population, P_adj)

fit_aipa_metric <- function(df, outcome, population_label) {
  needed <- c(outcome, "AIPA_PC1")
  if (!all(needed %in% colnames(df))) return(NULL)
  sub <- data.frame(
    outcome_value = suppressWarnings(as.numeric(df[[outcome]])),
    AIPA_PC1 = suppressWarnings(as.numeric(df$AIPA_PC1))
  ) %>% dplyr::filter(stats::complete.cases(.))
  if (nrow(sub) < 10L || stats::sd(sub$outcome_value) == 0 || stats::sd(sub$AIPA_PC1) == 0) {
    return(data.frame(Population = population_label, Outcome = outcome, N = nrow(sub),
                      Beta = NA_real_, SE = NA_real_, T = NA_real_, P_raw = NA_real_, R2 = NA_real_))
  }
  fit <- stats::lm(outcome_value ~ AIPA_PC1, data = sub)
  co <- summary(fit)$coefficients["AIPA_PC1", ]
  data.frame(
    Population = population_label, Outcome = outcome, N = nrow(sub),
    Beta = unname(co["Estimate"]), SE = unname(co["Std. Error"]),
    T = unname(co["t value"]), P_raw = unname(co["Pr(>|t|)"]),
    R2 = summary(fit)$r.squared
  )
}

aipa_regression_outcomes <- intersect(unique(c(
  "tau_z", "CECR", "MECR", "Warburg_Index", "CID", "MIS",
  "Cytosolic_Gap", "Warburg_Gap", "Global_Gap", tau_module_names
)), colnames(analysis_df))

aipa_regression_table <- dplyr::bind_rows(
  lapply(aipa_regression_outcomes, function(v) fit_aipa_metric(analysis_df, v, "All_samples")),
  lapply(aipa_regression_outcomes, function(v) fit_aipa_metric(
    analysis_df %>% dplyr::filter(Group %in% c("MCI", "AD")), v, "MCI_AD_only"))
) %>%
  dplyr::group_by(Population) %>%
  dplyr::mutate(P_adj = p.adjust(P_raw, method = "BH")) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(Population, P_adj)

## 25.5 Diagnosis-stage association and adjusted models ------------------------
dementia_aipa <- analysis_df %>%
  dplyr::mutate(
    Diagnosis_Ordinal = dplyr::case_when(
      Group == "Control" ~ 0,
      Group == "MCI" ~ 1,
      Group == "AD" ~ 2,
      TRUE ~ NA_real_
    ),
    Sex_binary = dplyr::case_when(
      grepl("female|^f$", as.character(Sex), ignore.case = TRUE) ~ 1,
      grepl("male|^m$", as.character(Sex), ignore.case = TRUE) ~ 0,
      TRUE ~ NA_real_
    ),
    APOE4_carrier = dplyr::case_when(
      grepl("e4|ε4|4", as.character(APOE), ignore.case = TRUE) ~ 1,
      !is.na(APOE) & APOE != "" ~ 0,
      TRUE ~ NA_real_
    )
  )

cor_aipa_stage <- safe_cor_test(dementia_aipa, "AIPA_PC1", "Diagnosis_Ordinal")
cor_aipa_connectivity <- safe_cor_test(dementia_aipa, "AIPA_PC1", "ConnectivityZ")

aipa_stage_summary <- dementia_aipa %>%
  dplyr::group_by(Group) %>%
  dplyr::summarise(
    N = sum(!is.na(AIPA_PC1)),
    AIPA_mean = mean(AIPA_PC1, na.rm = TRUE),
    AIPA_sd = stats::sd(AIPA_PC1, na.rm = TRUE),
    AIPA_median = stats::median(AIPA_PC1, na.rm = TRUE),
    AIPA_IQR = stats::IQR(AIPA_PC1, na.rm = TRUE),
    .groups = "drop"
  )

aipa_clinical_correlations <- data.frame(
  Analysis = c("AIPA_PC1_vs_diagnosis_ordinal", "AIPA_PC1_vs_connectivity_z"),
  N = c(cor_aipa_stage$n, cor_aipa_connectivity$n),
  Rho = c(cor_aipa_stage$estimate, cor_aipa_connectivity$estimate),
  P_value = c(cor_aipa_stage$p.value, cor_aipa_connectivity$p.value)
)

extract_model_term <- function(fit, term, model_name) {
  if (is.null(fit) || !(term %in% rownames(summary(fit)$coefficients))) return(NULL)
  co <- summary(fit)$coefficients[term, ]
  data.frame(
    Model = model_name, Term = term, N = stats::nobs(fit),
    Beta = unname(co["Estimate"]), SE = unname(co["Std. Error"]),
    Statistic = unname(co[3]), P_value = unname(co[4]),
    stringsAsFactors = FALSE
  )
}

## Ordinal stage is exploratory and treated as a numeric progression score.
stage_model_data <- dementia_aipa %>%
  dplyr::filter(stats::complete.cases(AIPA_PC1, Diagnosis_Ordinal, Age, Sex_binary))
stage_model <- if (nrow(stage_model_data) >= 30L) {
  stats::lm(Diagnosis_Ordinal ~ AIPA_PC1 + Age + Sex_binary, data = stage_model_data)
} else NULL

## AD vs MCI logistic model tests progression among diseased subjects.
ad_mci_data <- dementia_aipa %>%
  dplyr::filter(Group %in% c("MCI", "AD")) %>%
  dplyr::mutate(AD_binary = ifelse(Group == "AD", 1, 0)) %>%
  dplyr::filter(stats::complete.cases(AD_binary, AIPA_PC1, Age, Sex_binary))
ad_mci_model <- if (nrow(ad_mci_data) >= 30L && length(unique(ad_mci_data$AD_binary)) == 2L) {
  stats::glm(AD_binary ~ AIPA_PC1 + Age + Sex_binary, data = ad_mci_data, family = stats::binomial())
} else NULL

aipa_stage_models <- dplyr::bind_rows(
  extract_model_term(stage_model, "AIPA_PC1", "Ordinal_stage_adjusted_age_sex"),
  extract_model_term(ad_mci_model, "AIPA_PC1", "AD_vs_MCI_adjusted_age_sex")
)
if (nrow(aipa_stage_models) > 0L) {
  aipa_stage_models <- aipa_stage_models %>%
    dplyr::mutate(
      OR = ifelse(grepl("AD_vs_MCI", Model), exp(Beta), NA_real_),
      OR_CI_low = ifelse(grepl("AD_vs_MCI", Model), exp(Beta - 1.96 * SE), NA_real_),
      OR_CI_high = ifelse(grepl("AD_vs_MCI", Model), exp(Beta + 1.96 * SE), NA_real_)
    )
} else {
  aipa_stage_models <- data.frame(
    Model = character(), Term = character(), N = integer(), Beta = numeric(),
    SE = numeric(), Statistic = numeric(), P_value = numeric(),
    OR = numeric(), OR_CI_low = numeric(), OR_CI_high = numeric()
  )
}

## Diagnosis x AIPA interaction for metabolic outcomes.
fit_interaction <- function(outcome) {
  sub <- dementia_aipa %>%
    dplyr::filter(Group %in% c("MCI", "AD")) %>%
    dplyr::mutate(Group = droplevels(factor(Group, levels = c("MCI", "AD")))) %>%
    dplyr::select(Group, AIPA_PC1, Age, Sex_binary, dplyr::all_of(outcome)) %>%
    dplyr::filter(stats::complete.cases(.))
  if (nrow(sub) < 30L || length(unique(sub$Group)) < 2L) return(NULL)
  names(sub)[names(sub) == outcome] <- "Outcome"
  fit <- stats::lm(Outcome ~ AIPA_PC1 * Group + Age + Sex_binary, data = sub)
  term <- grep("AIPA_PC1:Group", rownames(summary(fit)$coefficients), value = TRUE)
  if (length(term) != 1L) return(NULL)
  co <- summary(fit)$coefficients[term, ]
  data.frame(
    Outcome = outcome, N = stats::nobs(fit), Interaction_term = term,
    Beta = co["Estimate"], SE = co["Std. Error"],
    T = co["t value"], P_raw = co["Pr(>|t|)"]
  )
}

aipa_interaction_outcomes <- intersect(c(
  "tau_z", "CECR", "MECR", "Warburg_Index", "CID", "MIS",
  "Cytosolic_Gap", "Warburg_Gap", "Global_Gap"
), colnames(dementia_aipa))
aipa_diagnosis_interactions <- dplyr::bind_rows(lapply(aipa_interaction_outcomes, fit_interaction))
if (nrow(aipa_diagnosis_interactions) > 0L) {
  aipa_diagnosis_interactions <- aipa_diagnosis_interactions %>%
    dplyr::mutate(P_adj = p.adjust(P_raw, method = "BH")) %>%
    dplyr::arrange(P_adj)
}

## 25.6 Opposite-pole comparisons ----------------------------------------------
aipa_quartile_df <- dementia_aipa %>%
  dplyr::filter(
    Group %in% c("MCI", "AD"),
    AIPA_Quartile %in% c("Q1_TH2_TH17_pole", "Q4_TH1_Regulatory_pole")
  ) %>%
  dplyr::mutate(AIPA_Quartile = factor(
    AIPA_Quartile,
    levels = c("Q1_TH2_TH17_pole", "Q4_TH1_Regulatory_pole")
  ))

compare_aipa_quartiles <- function(metric) {
  sub <- aipa_quartile_df %>%
    dplyr::select(AIPA_Quartile, dplyr::all_of(metric)) %>%
    dplyr::filter(!is.na(.data[[metric]]))
  x <- sub[[metric]][sub$AIPA_Quartile == "Q1_TH2_TH17_pole"]
  y <- sub[[metric]][sub$AIPA_Quartile == "Q4_TH1_Regulatory_pole"]
  if (length(x) < 2L || length(y) < 2L) {
    return(data.frame(Metric = metric, N_Q1 = length(x), N_Q4 = length(y),
                      Mean_Q1 = mean(x, na.rm = TRUE), Mean_Q4 = mean(y, na.rm = TRUE),
                      Delta_Q4_minus_Q1 = NA_real_, P_raw = NA_real_, Cliff = NA_real_))
  }
  data.frame(
    Metric = metric, N_Q1 = length(x), N_Q4 = length(y),
    Mean_Q1 = mean(x, na.rm = TRUE), Mean_Q4 = mean(y, na.rm = TRUE),
    Delta_Q4_minus_Q1 = mean(y, na.rm = TRUE) - mean(x, na.rm = TRUE),
    P_raw = suppressWarnings(stats::wilcox.test(x, y)$p.value),
    Cliff = suppressWarnings(effsize::cliff.delta(y, x)$estimate)
  )
}

aipa_quartile_metrics <- intersect(unique(c(
  "tau_z", "CECR", "MECR", "Warburg_Index", "CID", "MIS",
  "Cytosolic_Gap", "Warburg_Gap", "Global_Gap", tau_module_names
)), colnames(aipa_quartile_df))
aipa_quartile_comparison <- dplyr::bind_rows(lapply(aipa_quartile_metrics, compare_aipa_quartiles)) %>%
  dplyr::mutate(P_adj = p.adjust(P_raw, method = "BH")) %>%
  dplyr::arrange(P_adj)

## 25.7 Gene-level continuous AIPA association in MCI + AD ---------------------
disease_aipa_gene_idx <- which(
  dementia_aipa$Group %in% c("MCI", "AD") & !is.na(dementia_aipa$AIPA_PC1)
)
X_gene <- logcpm_full[, dementia_aipa$Sample[disease_aipa_gene_idx], drop = FALSE]
aipa_gene_predictor <- dementia_aipa$AIPA_PC1[disease_aipa_gene_idx]
design_aipa <- stats::model.matrix(~ aipa_gene_predictor)
fit_aipa_gene <- limma::lmFit(X_gene, design_aipa) %>% limma::eBayes()
aipa_gene_table <- limma::topTable(
  fit_aipa_gene, coef = "aipa_gene_predictor", number = Inf, sort.by = "P"
) %>%
  tibble::rownames_to_column("ENSG") %>%
  dplyr::rename(
    AIPA_Beta = logFC, Mean_Expression = AveExpr, T_value = t,
    P_raw = P.Value, P_adj = adj.P.Val, B_statistic = B
  ) %>%
  dplyr::left_join(full_annot, by = "ENSG") %>%
  dplyr::mutate(
    Is_CD4_Classifier_Gene = ENSG %in% cd4_classifier_ensg,
    Is_TAO_Gene = ENSG %in% gene_tao$ENSG,
    Direction = ifelse(AIPA_Beta >= 0,
                       "TH1/Tfh/Treg/Tr1 pole", "TH2/TH17 pole")
  ) %>%
  dplyr::select(
    ENSG, GeneSymbol, Modules, Enzyme, Category, TCD4_Subtype,
    Is_CD4_Classifier_Gene, Is_TAO_Gene, Direction,
    AIPA_Beta, Mean_Expression, T_value, P_raw, P_adj, B_statistic
  )
aipa_gene_nonclassifier <- aipa_gene_table %>% dplyr::filter(!Is_CD4_Classifier_Gene)

## 25.8 Summaries and figures --------------------------------------------------
aipa_subtype_summary <- dementia_aipa %>%
  dplyr::group_by(Group, AIPA_DominantProgram) %>%
  dplyr::summarise(
    N = dplyr::n(),
    AIPA_H_mean = mean(AIPA_H, na.rm = TRUE),
    AIPA_H_sd = stats::sd(AIPA_H, na.rm = TRUE),
    AIPA_PC1_mean = mean(AIPA_PC1, na.rm = TRUE),
    AIPA_PC1_sd = stats::sd(AIPA_PC1, na.rm = TRUE),
    AIPA_Consensus_mean = mean(AIPA_Consensus, na.rm = TRUE),
    tau_z_mean = mean(tau_z, na.rm = TRUE),
    Cytosolic_Gap_mean = mean(Cytosolic_Gap, na.rm = TRUE),
    Warburg_Gap_mean = mean(Warburg_Gap, na.rm = TRUE),
    Global_Gap_mean = mean(Global_Gap, na.rm = TRUE),
    .groups = "drop"
  )

p_aipa_scree <- ggplot2::ggplot(
  aipa_eigen_table,
  ggplot2::aes(x = Component, y = Variance_Explained)
) +
  ggplot2::geom_col() +
  ggplot2::geom_line(ggplot2::aes(group = 1)) +
  ggplot2::geom_point() +
  ggplot2::scale_y_continuous(labels = scales::percent_format()) +
  ggplot2::labs(title = "AIPA PCA variance", x = NULL, y = "Variance explained") +
  ggplot2::theme_minimal(base_size = 13)

p_aipa_loadings <- ggplot2::ggplot(
  aipa_loading_table,
  ggplot2::aes(x = reorder(CD4_Program, PC1_Loading), y = PC1_Loading)
) +
  ggplot2::geom_col() +
  ggplot2::coord_flip() +
  ggplot2::geom_hline(yintercept = 0, linetype = "dashed") +
  ggplot2::labs(title = "Oriented AIPA PC1 loadings", x = NULL, y = "PC1 loading") +
  ggplot2::theme_minimal(base_size = 13)

p_aipa_stage <- ggplot2::ggplot(
  dementia_aipa,
  ggplot2::aes(x = Group, y = AIPA_PC1, fill = Group)
) +
  ggplot2::geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  ggplot2::geom_jitter(width = 0.12, alpha = 0.45, size = 1.5) +
  ggplot2::labs(
    title = "AIPA across control, MCI and AD",
    subtitle = paste0("Spearman stage rho = ", round(cor_aipa_stage$estimate, 2),
                      ", p = ", signif(cor_aipa_stage$p.value, 3)),
    x = NULL, y = "AIPA PC1"
  ) +
  ggplot2::theme_minimal(base_size = 13) +
  ggplot2::theme(legend.position = "none")

p_aipa_subtype <- ggplot2::ggplot(
  dementia_aipa %>% dplyr::filter(Group %in% c("MCI", "AD")),
  ggplot2::aes(x = AIPA_DominantProgram, y = AIPA_PC1, fill = Group)
) +
  ggplot2::geom_boxplot(outlier.shape = NA, alpha = 0.7, position = ggplot2::position_dodge(width = 0.8)) +
  ggplot2::geom_jitter(ggplot2::aes(color = Group), width = 0.12, alpha = 0.45, size = 1.2) +
  ggplot2::labs(title = "AIPA by dominant CD4 program and diagnosis", x = NULL, y = "AIPA PC1") +
  ggplot2::theme_minimal(base_size = 12) +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))

p_aipa_tau <- ggplot2::ggplot(
  dementia_aipa %>% dplyr::filter(Group %in% c("MCI", "AD")),
  ggplot2::aes(x = AIPA_PC1, y = tau_z, color = Group)
) +
  ggplot2::geom_point(alpha = 0.7) +
  ggplot2::geom_smooth(method = "lm", se = TRUE) +
  ggplot2::labs(title = "AIPA versus tau-axis", x = "AIPA PC1", y = "tau_z") +
  ggplot2::theme_minimal(base_size = 13)

p_aipa_gap <- ggplot2::ggplot(
  dementia_aipa %>% dplyr::filter(Group %in% c("MCI", "AD")),
  ggplot2::aes(x = AIPA_PC1, y = Global_Gap, color = Group)
) +
  ggplot2::geom_point(alpha = 0.7) +
  ggplot2::geom_smooth(method = "lm", se = TRUE) +
  ggplot2::labs(title = "AIPA versus global metabolic gap", x = "AIPA PC1", y = "Global_Gap") +
  ggplot2::theme_minimal(base_size = 13)

figure_list <- list(
  AIPA_01_Scree = p_aipa_scree,
  AIPA_02_Loadings = p_aipa_loadings,
  AIPA_03_ByDiagnosis = p_aipa_stage,
  AIPA_04_BySubtype = p_aipa_subtype,
  AIPA_05_vs_Tau = p_aipa_tau,
  AIPA_06_vs_GlobalGap = p_aipa_gap
)
for (nm in names(figure_list)) {
  ggplot2::ggsave(
    file.path("Dementia_AIPA_Figures/Individual", paste0(nm, ".png")),
    figure_list[[nm]], width = 8, height = 6, dpi = 350, bg = "white"
  )
}

p_aipa_main <- (p_aipa_scree | p_aipa_loadings) /
  (p_aipa_stage | p_aipa_subtype) +
  patchwork::plot_annotation(
    title = "Adaptive Immune Polarization Axis in GSE140829 dementia blood",
    tag_levels = "A"
  )
ggplot2::ggsave("Dementia_AIPA_Figures/Figure_AIPA_Main.png",
                p_aipa_main, width = 14, height = 11, dpi = 400, bg = "white")

p_aipa_metabolic <- p_aipa_tau | p_aipa_gap
p_aipa_metabolic <- p_aipa_metabolic + patchwork::plot_annotation(
  title = "AIPA-linked immunometabolic remodeling in MCI and AD",
  tag_levels = "A"
)
ggplot2::ggsave("Dementia_AIPA_Figures/Figure_AIPA_Immunometabolic.png",
                p_aipa_metabolic, width = 14, height = 6, dpi = 400, bg = "white")

## 25.9 Export ------------------------------------------------------------------
aipa_signature_cols <- unname(aipa_z_cols)
explicit_aipa_cols <- unique(intersect(c(
  "Sample", "Group", "ImmuneState", "Age", "Sex", "Batch", "APOE", "ConnectivityZ",
  aipa_signature_cols, "AIPA_DominantProgram",
  "AIPA_EffectorPole", "AIPA_AdaptivePole", "AIPA_H_raw", "AIPA_H",
  "AIPA_PC1_raw", "AIPA_PC1", "AIPA_PC2", "AIPA_Consensus",
  "AIPA_Pole", "AIPA_Quartile", "tau_z", "CECR", "MECR", "Warburg_Index",
  "CID", "MIS", "Cytosolic_Gap", "Warburg_Gap", "Global_Gap"
), colnames(dementia_aipa)))

tau_module_export_cols <- unique(intersect(
  setdiff(tau_module_names, explicit_aipa_cols), colnames(dementia_aipa)
))
aipa_sample_table <- dementia_aipa %>%
  dplyr::select(dplyr::all_of(explicit_aipa_cols), dplyr::all_of(tau_module_export_cols))

aipa_parameter_table <- data.frame(
  Parameter = c(
    "Discovery_population", "PCA_centered", "PCA_scaled_again",
    "PC1_orientation_correlation_before_flip", "PC1_orientation_multiplier",
    "PC1_variance_explained", "PC2_variance_explained",
    "PC1_permutation_p", "N_permutations", "N_bootstrap",
    "Disease_Q1_cutpoint", "Disease_Q4_cutpoint"
  ),
  Value = c(
    "MCI_AD_only", "TRUE", "FALSE", orient_cor, AIPA_ORIENTATION,
    aipa_variance[1], aipa_variance[2], aipa_pc1_perm_p,
    N_PERM, N_BOOT, aipa_q[1], aipa_q[2]
  ),
  stringsAsFactors = FALSE
)

aipa_workbook <- list(
  AIPA_Parameters = aipa_parameter_table,
  AIPA_SampleLevel = aipa_sample_table,
  AIPA_SubtypeSummary = aipa_subtype_summary,
  Diagnosis_Summary = aipa_stage_summary,
  Clinical_Correlations = aipa_clinical_correlations,
  Stage_AdjustedModels = aipa_stage_models,
  Diagnosis_Interactions = aipa_diagnosis_interactions,
  PCA_Eigenvalues = aipa_eigen_table,
  PCA_Loadings = aipa_loading_table,
  Bootstrap_Loadings = aipa_bootstrap_table,
  PC1_Permutation = aipa_permutation_summary,
  AIPA_CoreCorrelations = aipa_corr_core,
  AIPA_ModuleCorrelations = aipa_module_corr,
  AIPA_ContinuousModels = aipa_regression_table,
  AIPA_QuartileComparison = aipa_quartile_comparison,
  AIPA_GeneAssociation = aipa_gene_table,
  AIPA_Gene_NonClassifier = aipa_gene_nonclassifier
)

writexl::write_xlsx(
  aipa_workbook,
  "Dementia_AIPA_Results/GSE140829_Dementia_Blood_AIPA_Complete_Results.xlsx"
)
utils::write.csv(aipa_sample_table,
                 "Dementia_AIPA_Results/GSE140829_Dementia_Blood_AIPA_SampleLevel.csv",
                 row.names = FALSE)
utils::write.csv(aipa_loading_table,
                 "Dementia_AIPA_Results/GSE140829_Dementia_Blood_AIPA_Loadings.csv",
                 row.names = FALSE)
utils::write.csv(aipa_gene_nonclassifier,
                 "Dementia_AIPA_Results/GSE140829_Dementia_Blood_AIPA_GeneAssociation_NonClassifier.csv",
                 row.names = FALSE)

saveRDS(
  list(
    pca = aipa_pca,
    parameters = aipa_parameter_table,
    sample_scores = aipa_sample_table,
    loadings = aipa_loading_table
  ),
  "Dementia_AIPA_Results/GSE140829_Dementia_Blood_AIPA_Model.rds"
)

cat("\nDementia AIPA analysis complete.\n")
cat("Primary score: MCI/AD-derived, hypothesis-oriented AIPA_PC1.\n")
cat("Outputs:\n")
cat("1) Dementia_AIPA_Results/GSE140829_Dementia_Blood_AIPA_Complete_Results.xlsx\n")
cat("2) Dementia_AIPA_Results/GSE140829_Dementia_Blood_AIPA_Model.rds\n")
cat("3) Dementia_AIPA_Figures/Figure_AIPA_Main.png\n")
cat("4) Dementia_AIPA_Figures/Figure_AIPA_Immunometabolic.png\n")
