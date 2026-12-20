################################################################################
## GSE65391 -- Longitudinal pediatric SLE whole-blood immunometabolic (TAO) +
## CD4 subtype analysis pipeline
##
## Adapted from the GSE141631 Allergy / GSE185263 Sepsis TAO pipelines. Same
## gene panels (Gene_TAO.xlsx / T_CD4_2.xlsx), same module + Gap-metric
## formulas, same CD4 dominant-subtype logic -- so results are directly
## comparable across the ASD / Crohn-UC / HepB / Sepsis / Dementia / Allergy /
## SLE TAO analyses.
##
## Cohort (Banchereau et al., pediatric SLE, whole blood, Illumina HumanHT-12
## V4, GPL10558, already log2-normalized + batch-corrected in the series
## matrix):
##   996 total array records = 72 Healthy (48 unique + 24 technical
##   replicates) + 924 SLE (900 unique + 24 technical replicates), from 204
##   distinct subjects (46 Healthy, 158 SLE), followed longitudinally for up
##   to ~4 years (up to 15+ visits per subject).
##
## TWO DESIGN DECISIONS THAT DIFFER FROM PRIOR TAO PIPELINES -- READ BEFORE RUNNING:
##
## 1) TECHNICAL REPLICATES: 48 records (batch_replicate == TRUE) are re-runs
##    of the same biological sample used by the depositors for batch
##    correction, not independent biology. They are dropped everywhere below.
##
## 2) LONGITUDINAL -> CROSS-SECTIONAL: this dataset is repeated-measures
##    (up to 15+ visits per SLE subject), which the established TAO pipeline
##    (Wilcoxon / Cliff's delta / limma group comparisons) is not built to
##    handle -- pooling all 924 SLE arrays would pseudoreplicate (one
##    patient's 10 correlated timepoints counted as 10 independent samples)
##    and inflate significance. As a first pass, this script collapses each
##    subject to ONE sample -- their earliest available non-replicate visit
##    (not necessarily visit "1" for every subject; 30/204 subjects have no
##    visit-1 record, so "first available visit" is used instead) -- giving
##    an independent-sample cross-sectional cohort directly analogous to the
##    single-timepoint designs used for every prior TAO dataset:
##      Control (Healthy):        n = 46
##      Low_Activity    (SLEDAI 0-2, tier "1"):  n = 36
##      Moderate_Activity (SLEDAI 2-7, tier "2"): n = 47
##      High_Activity   (SLEDAI 8-35, tier "3"): n = 74
##      Total expected cross-sectional cohort: 203
##    The disease_activity tiers are the depositors' own SLEDAI-based
##    groupings (confirmed against the sledai field below), directly
##    analogous to the Low/Medium/Severe SOFA tiers used for sepsis.
##    All 996 records (including every longitudinal visit) remain available
##    in `pheno_all` / the full expression matrix if you later want a
##    mixed-effects, repeated-measures extension -- that is a substantial
##    additional undertaking and is NOT built here.
##
## No AIPA section in this script (matching the base request) -- the AIPA
## architecture used for Sepsis/Allergy can be layered on afterward exactly
## as before, once you have a specific CD4-polarization hypothesis for SLE
## (e.g. Tfh/IFN-driven Th1 skewing is the more literature-typical
## expectation than Th2 dominance for this disease).
################################################################################

## 0. Setup ---------------------------------------------------------------------
## NOTE: adjust this path if GSE65391_series_matrix.txt / Gene_TAO.xlsx /
## T_CD4_2.xlsx live elsewhere on your machine.
rm(list = ls())
options(stringsAsFactors = FALSE)
setwd("~/Desktop/TAO/SLE")

## 1. Libraries -----------------------------------------------------------------
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("illuminaHumanv4.db", quietly = TRUE)) {
  BiocManager::install("illuminaHumanv4.db", update = FALSE, ask = FALSE)
}

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(readxl)
  library(GEOquery)
  library(Biobase)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(illuminaHumanv4.db)
  library(limma)
  library(effsize)
  library(pROC)
  library(writexl)
  library(ggplot2)
})

## 2. Helper functions ------------------------------------------------------------
## (identical to the sepsis/allergy pipelines -- dataset-agnostic)

clean_id <- function(x) {
  ## For Ensembl IDs: strips version suffix (".12").
  x <- as.character(x)
  x <- trimws(x)
  x <- gsub('"', '', x, fixed = TRUE)
  x <- sub("\\.[0-9]+$", "", x)
  x <- gsub("\\s+", "", x)
  x
}

clean_probe_id <- function(x) {
  ## Light cleaning only -- for platform probe IDs (here Illumina "ILMN_..."),
  ## which must NOT have anything stripped off them.
  x <- as.character(x)
  x <- trimws(x)
  x <- gsub('"', '', x, fixed = TRUE)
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
  if (nrow(sub) < 3) return(list(estimate = NA_real_, p.value = NA_real_, n = nrow(sub)))
  ct <- cor.test(sub[[xcol]], sub[[ycol]], method = method, exact = FALSE)
  list(estimate = unname(ct$estimate), p.value = ct$p.value, n = nrow(sub))
}

run_auc <- function(data, case_group, predictor = "tau_z") {
  sub <- data %>%
    dplyr::filter(ImmuneState %in% c("Control", case_group)) %>%
    dplyr::mutate(Label = ifelse(ImmuneState == case_group, 1, 0))
  if (length(unique(sub$Label)) < 2) return(list(roc = NULL, auc = NA_real_, ci = c(NA, NA, NA)))
  roc_obj <- pROC::roc(sub$Label, sub[[predictor]], quiet = TRUE)
  list(roc = roc_obj, auc = pROC::auc(roc_obj), ci = pROC::ci.auc(roc_obj))
}

compare_metric_by_group <- function(df, metric_col) {
  pairs <- expand.grid(g1 = levels(df$ImmuneState), g2 = levels(df$ImmuneState), stringsAsFactors = FALSE) %>%
    dplyr::filter(g1 < g2)
  out_list <- lapply(seq_len(nrow(pairs)), function(i) {
    g1 <- pairs$g1[i]; g2 <- pairs$g2[i]
    sub_df <- df %>%
      dplyr::filter(ImmuneState %in% c(g1, g2)) %>%
      dplyr::select(ImmuneState, dplyr::all_of(metric_col)) %>%
      dplyr::filter(!is.na(.data[[metric_col]]))
    x1 <- sub_df %>% dplyr::filter(ImmuneState == g1) %>% dplyr::pull(dplyr::all_of(metric_col))
    x2 <- sub_df %>% dplyr::filter(ImmuneState == g2) %>% dplyr::pull(dplyr::all_of(metric_col))
    n1 <- length(x1); n2 <- length(x2)
    if (n1 < 2 || n2 < 2) return(data.frame(
      Metric=metric_col, Group1=g1, Group2=g2, N_g1=n1, N_g2=n2,
      Mean_g1=ifelse(n1>0,mean(x1,na.rm=TRUE),NA_real_),
      Mean_g2=ifelse(n2>0,mean(x2,na.rm=TRUE),NA_real_),
      Delta=ifelse(n1>0 & n2>0,mean(x2,na.rm=TRUE)-mean(x1,na.rm=TRUE),NA_real_),
      p_raw=NA_real_, Cliff=NA_real_, stringsAsFactors=FALSE))
    data.frame(Metric=metric_col, Group1=g1, Group2=g2, N_g1=n1, N_g2=n2,
      Mean_g1=mean(x1,na.rm=TRUE), Mean_g2=mean(x2,na.rm=TRUE),
      Delta=mean(x2,na.rm=TRUE)-mean(x1,na.rm=TRUE),
      p_raw=suppressWarnings(wilcox.test(x1,x2)$p.value),
      Cliff=suppressWarnings(effsize::cliff.delta(x2,x1)$estimate), stringsAsFactors=FALSE)
  })
  out <- dplyr::bind_rows(out_list)
  valid_idx <- which(!is.na(out$p_raw)); out$p_adj <- NA_real_
  if (length(valid_idx)>0) out$p_adj[valid_idx] <- p.adjust(out$p_raw[valid_idx], method="BH")
  out %>% dplyr::mutate(Signif=dplyr::case_when(
    is.na(p_adj)~"", p_adj<0.001~"***", p_adj<0.01~"**", p_adj<0.05~"*", TRUE~"")) %>%
    dplyr::arrange(p_adj)
}

## Extract a GEO characteristics field irrespective of duplicated column
## suffixes or row order. GSE65391's 88 characteristics_ch1 fields are fully
## populated for every sample (no missing-field shift like the allergy
## dataset had), but key-based extraction is kept for consistency/safety.
extract_characteristic <- function(pdat, pattern) {
  characteristic_cols <- grep("^characteristics_ch1", colnames(pdat), value = TRUE)
  if (length(characteristic_cols) == 0L) stop("No characteristics_ch1 fields found in GEO metadata.")
  apply(pdat[, characteristic_cols, drop = FALSE], 1, function(z) {
    hit <- z[grepl(pattern, z, ignore.case = TRUE)]
    if (length(hit) == 0L) return(NA_character_)
    sub("^[^:]+:\\s*", "", as.character(hit[1]))
  })
}

## 3. Load GEO metadata + expression -----------------------------------------
## This file is large (~480MB) and covers 996 array records -- parsing may
## take several minutes and needs a few GB of free RAM.
series_file <- "GSE65391_series_matrix.txt"
if (!file.exists(series_file) && file.exists(paste0(series_file, ".gz"))) series_file <- paste0(series_file, ".gz")
if (!file.exists(series_file)) stop("GSE65391 Series Matrix not found in: ", getwd())

message("Parsing series matrix (large file, ~480MB -- may take several minutes)...")
eset <- GEOquery::getGEO(filename = series_file)
pheno_raw <- Biobase::pData(eset)
if (!"geo_accession" %in% colnames(pheno_raw)) pheno_raw$geo_accession <- rownames(pheno_raw)

pheno_all <- data.frame(
  GSM              = trimws(as.character(pheno_raw$geo_accession)),
  title            = trimws(as.character(pheno_raw$title)),
  Subject          = extract_characteristic(pheno_raw, "^subject:"),
  Visit            = suppressWarnings(as.integer(extract_characteristic(pheno_raw, "^visit:"))),
  Batch_Replicate  = extract_characteristic(pheno_raw, "^batch_replicate:"),
  DiseaseState_raw = extract_characteristic(pheno_raw, "^disease state:"),
  DiseaseActivity_raw = extract_characteristic(pheno_raw, "^disease_activity:"),
  SLEDAI           = suppressWarnings(as.numeric(extract_characteristic(pheno_raw, "^sledai:"))),
  Sex_raw          = extract_characteristic(pheno_raw, "^gender:"),
  Race_raw         = extract_characteristic(pheno_raw, "^race:"),
  Age              = suppressWarnings(as.numeric(extract_characteristic(pheno_raw, "^age:"))),
  Renal            = extract_characteristic(pheno_raw, "^renal:"),
  Serology         = extract_characteristic(pheno_raw, "^serology:"),
  Low_Complement   = extract_characteristic(pheno_raw, "^low_complement:"),
  Increased_dsDNA_Binding = extract_characteristic(pheno_raw, "^increased_dna_binding:"),
  ds_DNA           = suppressWarnings(as.numeric(extract_characteristic(pheno_raw, "^ds_dna:"))),
  C3               = suppressWarnings(as.numeric(extract_characteristic(pheno_raw, "^c3:"))),
  C4               = suppressWarnings(as.numeric(extract_characteristic(pheno_raw, "^c4:"))),
  stringsAsFactors = FALSE
) %>%
  dplyr::mutate(
    Sex  = dplyr::case_when(Sex_raw == "F" ~ "Female", Sex_raw == "M" ~ "Male", TRUE ~ NA_character_),
    Race = dplyr::case_when(
      Race_raw == "H"  ~ "Hispanic",
      Race_raw == "AA" ~ "African_American",
      Race_raw == "C"  ~ "Caucasian",
      Race_raw == "AS" ~ "Asian",
      TRUE ~ Race_raw
    )
  )

cat("\nFull longitudinal cohort (all visits, before any filtering):\n")
cat("Total array records:", nrow(pheno_all), "\n")
cat("Distinct subjects:", length(unique(pheno_all$Subject)), "\n")
print(table(pheno_all$DiseaseState_raw, useNA = "ifany"))
print(table(pheno_all$Batch_Replicate, useNA = "ifany"))

## 4. Drop technical replicates, collapse to one (earliest) visit per subject ---
pheno_nonrep <- pheno_all %>% dplyr::filter(Batch_Replicate == "FALSE")

pheno_baseline <- pheno_nonrep %>%
  dplyr::filter(!is.na(Visit)) %>%
  dplyr::group_by(Subject) %>%
  dplyr::filter(Visit == min(Visit)) %>%
  dplyr::slice(1) %>%
  dplyr::ungroup()

cat("\nSubjects retained after replicate removal + earliest-visit selection:", nrow(pheno_baseline),
    "/", length(unique(pheno_all$Subject)), "\n")

pheno <- pheno_baseline %>%
  dplyr::mutate(
    Group = dplyr::case_when(
      DiseaseState_raw == "Healthy" ~ "Control",
      DiseaseActivity_raw == "1" ~ "Low_Activity",
      DiseaseActivity_raw == "2" ~ "Moderate_Activity",
      DiseaseActivity_raw == "3" ~ "High_Activity",
      TRUE ~ NA_character_
    )
  ) %>%
  dplyr::filter(!is.na(Group))

pheno$Group <- factor(pheno$Group, levels = c("Control", "Low_Activity", "Moderate_Activity", "High_Activity"))

cat("\nCross-sectional (one sample per subject) SLE-activity phenotype table:\n")
print(table(pheno$Group, useNA = "ifany"))
cat("Final subjects:", nrow(pheno), "\n")

expected_n <- c(Control = 46L, Low_Activity = 36L, Moderate_Activity = 47L, High_Activity = 74L)
observed_n <- table(pheno$Group)
if (!all(as.integer(observed_n[names(expected_n)]) == expected_n)) {
  warning("Observed Group counts differ from the expected 46/36/47/74 baseline-selection counts. ",
          "This can happen if a subject's earliest non-replicate visit differs from what was used ",
          "to derive these expectations -- inspect pheno_baseline before proceeding.")
}

## 5. Load normalized expression matrix and align to phenotype ------------------
expr_probe_full <- Biobase::exprs(eset)
colnames(expr_probe_full) <- trimws(colnames(expr_probe_full))
rownames(expr_probe_full) <- clean_probe_id(rownames(expr_probe_full))

common_gsm <- intersect(pheno$GSM, colnames(expr_probe_full))
pheno <- pheno %>% dplyr::filter(GSM %in% common_gsm) %>% dplyr::arrange(match(GSM, common_gsm))
expr_probe <- expr_probe_full[, pheno$GSM, drop = FALSE]
stopifnot(identical(colnames(expr_probe), pheno$GSM))

## Free the full 996-sample matrix now that we only need the cross-sectional subset.
rm(expr_probe_full, eset, pheno_raw, pheno_all, pheno_nonrep, pheno_baseline)
gc()

cat("Aligned probe-level expression matrix:", nrow(expr_probe), "probes x", ncol(expr_probe), "samples\n")
print(table(pheno$Group))

## 6. Illumina probe -> Ensembl gene mapping, collapse to gene level -----------
## Two-step mapping (PROBEID -> SYMBOL via illuminaHumanv4.db, then
## SYMBOL -> ENSEMBL via org.Hs.eg.db), same pattern used for the HTA 2.0
## allergy pipeline -- avoids depending on whether the chip package directly
## exposes an ENSEMBL column.
probe_ids <- rownames(expr_probe)

map_symbol <- AnnotationDbi::select(
  illuminaHumanv4.db,
  keys = probe_ids,
  keytype = "PROBEID",
  columns = "SYMBOL"
) %>%
  as.data.frame(stringsAsFactors = FALSE) %>%
  dplyr::filter(!is.na(SYMBOL), SYMBOL != "") %>%
  dplyr::distinct(PROBEID, SYMBOL, .keep_all = TRUE)

pct_mapped <- round(100 * length(unique(map_symbol$PROBEID)) / length(probe_ids), 1)
cat("Illumina probes mapped to a gene symbol:", length(unique(map_symbol$PROBEID)),
    "/", length(probe_ids), "(", pct_mapped, "%)\n")

symbol_to_ensg <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = unique(map_symbol$SYMBOL),
  keytype = "SYMBOL",
  columns = "ENSEMBL"
) %>%
  as.data.frame(stringsAsFactors = FALSE) %>%
  dplyr::filter(!is.na(ENSEMBL), ENSEMBL != "") %>%
  dplyr::group_by(SYMBOL) %>%
  dplyr::summarise(ENSEMBL = dplyr::first(ENSEMBL), .groups = "drop")

probe_to_ensg <- map_symbol %>%
  dplyr::inner_join(symbol_to_ensg, by = "SYMBOL") %>%
  dplyr::filter(PROBEID %in% rownames(expr_probe)) %>%
  dplyr::distinct(PROBEID, ENSEMBL, .keep_all = TRUE)

cat("Probes with a usable ENSG mapping:", length(unique(probe_to_ensg$PROBEID)),
    "/", nrow(expr_probe), "\n")

## Collapse to gene level: mean of probe-level log2 intensities per ENSG
## (values are already log2 and batch-corrected by the depositors, so
## averaging in log space is standard -- same approach as the allergy
## pipeline's HTA 2.0 transcript-cluster collapse).
sum_mat <- rowsum(expr_probe[probe_to_ensg$PROBEID, , drop = FALSE],
                   group = probe_to_ensg$ENSEMBL, reorder = FALSE, na.rm = TRUE)
n_per_gene <- as.numeric(table(probe_to_ensg$ENSEMBL)[rownames(sum_mat)])
expr_full <- sum_mat / n_per_gene
rownames(expr_full) <- rownames(sum_mat)

cat("Final gene-level expression matrix:", nrow(expr_full), "genes x", ncol(expr_full), "samples\n")

## 7. Load TAO metabolic gene modules --------------------------------------------
## Same sheet (Tabelle9) used for the sepsis/allergy pipelines, so module
## definitions and Gap-metric formulas match exactly across TAO analyses.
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
cd4_classifier_ensg <- unique(cd4_classifier$ENSG)

gene_tao_tau <- gene_tao %>%
  dplyr::filter(!(ENSG %in% cd4_classifier_ensg))

cat("TAO genes before CD4 exclusion:", nrow(gene_tao), "\n")
cat("TAO genes after CD4 exclusion:", nrow(gene_tao_tau), "\n")
cat("Excluded overlapping classifier genes:", nrow(gene_tao) - nrow(gene_tao_tau), "\n")

## 10. Build TAO module scores --------------------------------------------------
common_tau_genes <- intersect(rownames(expr_full), gene_tao_tau$ENSG)
expr_tau <- expr_full[common_tau_genes, , drop = FALSE]
gene_tao_tau <- gene_tao_tau %>% dplyr::filter(ENSG %in% common_tau_genes)

cat("Final tau-axis gene set:", nrow(expr_tau), "genes\n")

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
  function(m) score_module(expr_tau, tau_modules[[m]])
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

ldha_ensg <- intersect(ldha_row$ENSG, rownames(expr_full))
if (length(ldha_ensg) == 0) stop("LDHA is present in Gene_TAO.xlsx but absent after mapping.")

scores_df$LDHA <- score_single_gene(expr_full, ldha_ensg[1])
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
  intersect(g, rownames(expr_full))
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

  scores_df[[raw_col]] <- score_module(expr_full, cd4_gene_sets[[st]])
  scores_df[[z_col]] <- as.numeric(scale(scores_df[[raw_col]]))
}

## 14. Dominant SLE-activity-tier CD4 phenotype assignment ----------------------
## Controls (Healthy) remain the reference category. Each activity tier is
## assigned a dominant CD4 subtype only when the winning subtype score is
## positive and beats the runner-up by at least MARGIN_THRESHOLD.
MARGIN_THRESHOLD <- 0.0  # use e.g. 0.30 for a conservative sensitivity analysis

scores_df$ImmuneState <- NA_character_
scores_df$Subtype_margin <- NA_real_
scores_df$ImmuneState[scores_df$Group == "Control"] <- "Control"
z_cols <- paste0(unname(cd4_safe), "_z")

assign_dominant_subtype <- function(index, disease_prefix) {
  if (length(index) == 0L) return(invisible(NULL))
  pheno_mat <- as.matrix(scores_df[index, z_cols, drop = FALSE])
  assignment <- apply(pheno_mat, 1, function(x) {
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
    paste0(disease_prefix, "_", winner_col)
  })
  scores_df$ImmuneState[index] <<- assignment
  scores_df$Subtype_margin[index] <<- apply(pheno_mat, 1, function(x) {
    vals <- sort(x[!is.na(x)], decreasing = TRUE)
    if (length(vals) >= 2L) vals[1] - vals[2] else NA_real_
  })
}

disease_groups <- c("Low_Activity", "Moderate_Activity", "High_Activity")
for (dg in disease_groups) assign_dominant_subtype(which(scores_df$Group == dg), dg)

present_immune_states <- c(
  "Control",
  unlist(lapply(disease_groups, function(dg) {
    intersect(paste0(dg, "_", unname(cd4_safe)), unique(scores_df$ImmuneState))
  }), use.names = FALSE)
)
immune_levels <- unique(present_immune_states)
scores_df$ImmuneState <- factor(scores_df$ImmuneState, levels = immune_levels)

cat("\nImmuneState distribution; margin threshold =", MARGIN_THRESHOLD, "\n")
print(table(scores_df$ImmuneState, useNA = "ifany"))
for (dg in disease_groups) {
  cat("Ambiguous", dg, "samples excluded:", sum(scores_df$Group == dg & is.na(scores_df$ImmuneState)), "\n")
}

final_df <- scores_df %>%
  dplyr::filter(!is.na(ImmuneState)) %>%
  dplyr::mutate(ImmuneState = factor(ImmuneState, levels = immune_levels))

cat("\nFinal immune states used for downstream analysis:\n")
print(table(final_df$ImmuneState))

## 15. Full ENSG annotation -----------------------------------------------------
cat("Building full ENSG annotation from org.Hs.eg.db...\n")
ensg_symbol_map <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = unique(rownames(expr_full)),
  columns = "SYMBOL",
  keytype = "ENSEMBL"
) %>%
  as.data.frame(stringsAsFactors = FALSE) %>%
  dplyr::filter(!is.na(ENSEMBL), ENSEMBL != "") %>%
  dplyr::group_by(ENSEMBL) %>%
  dplyr::summarise(GeneSymbol_full = dplyr::first(na.omit(SYMBOL)), .groups = "drop") %>%
  dplyr::rename(ENSG = ENSEMBL)

full_annot <- data.frame(ENSG = rownames(expr_full), stringsAsFactors = FALSE)

gene_tao_annot <- gene_tao %>%
  dplyr::select(ENSG, GeneSymbol, Modules, Enzyme, Category) %>%
  dplyr::distinct(ENSG, .keep_all = TRUE) %>%
  dplyr::rename(GeneSymbol_tao = GeneSymbol)

full_annot <- full_annot %>%
  dplyr::left_join(ensg_symbol_map, by = "ENSG") %>%
  dplyr::left_join(gene_tao_annot, by = "ENSG") %>%
  dplyr::mutate(GeneSymbol = dplyr::coalesce(GeneSymbol_tao, GeneSymbol_full)) %>%
  dplyr::left_join(
    cd4_classifier %>% dplyr::select(ENSG, TCD4_Subtype) %>% dplyr::distinct(ENSG, .keep_all = TRUE),
    by = "ENSG"
  ) %>%
  dplyr::select(ENSG, GeneSymbol, Modules, Enzyme, Category, TCD4_Subtype)

cat("Full annotation built for", nrow(full_annot), "ENSGs\n")

## 16. Gene-level comparison function --------------------------------------------
make_gene_table <- function(g1, g2, label) {
  cat("Building gene table:", label, "\n")

  sub <- final_df %>% dplyr::filter(ImmuneState %in% c(g1, g2))

  if (nrow(sub) < 4) stop(paste("Too few samples for", label))
  if (sum(sub$ImmuneState == g1) < 2) stop(paste("Not enough samples in", g1))
  if (sum(sub$ImmuneState == g2) < 2) stop(paste("Not enough samples in", g2))

  grp <- droplevels(stats::relevel(sub$ImmuneState, ref = g1))
  mat <- expr_full[, sub$Sample, drop = FALSE]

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

## 17. Module-level comparison function ------------------------------------------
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

## 18. Control vs SLE-activity-tier/CD4-subtype gene/module comparisons ---------
comparison_groups <- unlist(lapply(disease_groups, function(dg) {
  paste0(dg, "_", unname(cd4_safe))
}), use.names = FALSE)

comparison_groups <- comparison_groups[
  comparison_groups %in% unique(as.character(final_df$ImmuneState))
]

gene_results <- list()
mod_results  <- list()
skipped_groups <- list()

MIN_SAMPLES <- 2L

for (g in comparison_groups) {

  n_control <- sum(final_df$ImmuneState == "Control", na.rm = TRUE)
  n_group   <- sum(final_df$ImmuneState == g, na.rm = TRUE)

  cat(
    "\nChecking comparison: Control vs", g,
    "| Control n =", n_control,
    "|", g, "n =", n_group, "\n"
  )

  if (n_control < MIN_SAMPLES || n_group < MIN_SAMPLES) {

    warning(
      "Skipping ", g,
      ": insufficient samples. Control n = ", n_control,
      ", ", g, " n = ", n_group
    )

    skipped_groups[[g]] <- data.frame(
      Group = g,
      N_Control = n_control,
      N_Group = n_group,
      Reason = "Insufficient samples",
      stringsAsFactors = FALSE
    )

    next
  }

  sheet_base <- safe_name(g)
  sheet_base <- substr(sheet_base, 1, 20)

  gene_results[[paste0(sheet_base, "_Gene")]] <-
    make_gene_table("Control", g, paste0("Control_vs_", g))

  mod_results[[paste0(sheet_base, "_Module")]] <-
    mod_comp("Control", g)
}

skipped_groups_df <- if (length(skipped_groups) > 0) {
  dplyr::bind_rows(skipped_groups)
} else {
  data.frame(Group = character(), N_Control = integer(), N_Group = integer(), Reason = character())
}

cat("\nCompleted valid comparisons:", length(gene_results), "\n")
cat("Skipped comparisons:", nrow(skipped_groups_df), "\n")
if (nrow(skipped_groups_df) > 0) print(skipped_groups_df)

## 19. Sample-level table -------------------------------------------------------
sample_tau <- final_df %>%
  dplyr::select(
    Sample, Group, Subject, Visit, Age, Sex, Race,
    SLEDAI, Renal, Serology, Low_Complement, Increased_dsDNA_Binding,
    ds_DNA, C3, C4,
    title, ImmuneState,
    dplyr::all_of(paste0(unname(cd4_safe), "_raw")),
    dplyr::all_of(paste0(unname(cd4_safe), "_z")),
    Subtype_margin,
    dplyr::all_of(tau_module_names),
    LDHA,
    tau_raw, tau_z
  )

dir.create("TAO_Results", showWarnings = FALSE)
dir.create("TAO_Figures", showWarnings = FALSE)

writexl::write_xlsx(
  c(mod_results, gene_results, list(Sample_TauAxis = sample_tau)),
  "TAO_Results/GSE65391_SLE_CD4Subtype_Comparisons.xlsx"
)

## 20. ROC/AUC analysis (dominant-phenotype comparisons) -------------------------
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
cat("AUC summary (tau_z, dominant-phenotype comparisons):\n")
print(auc_table)

## Also test tau_z directly against continuous SLEDAI (available for SLE
## samples only) -- a natural severity check parallel to the sepsis SOFA
## correlation, independent of the dominant-CD4-phenotype machinery above.
cor_tauz_sledai <- safe_cor_test(sample_tau %>% dplyr::filter(Group != "Control"), "tau_z", "SLEDAI")
cat("\ntau_z vs continuous SLEDAI (SLE samples only): rho =", round(cor_tauz_sledai$estimate, 3),
    ", p =", signif(cor_tauz_sledai$p.value, 3), ", n =", cor_tauz_sledai$n, "\n")

## 21. CECR, MECR, Warburg, CID, MIS and Gap metrics -----------------------------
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
    dplyr::mutate(MIS = NA_real_, MIS_version = "not_available")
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

analysis_disease <- analysis_df %>% dplyr::filter(Group %in% disease_groups)

cor_tau_cecr_disease    <- safe_cor_test(analysis_disease, "tau_z", "CECR")
cor_tau_mecr_disease    <- safe_cor_test(analysis_disease, "tau_z", "MECR")
cor_tau_warburg_disease <- safe_cor_test(analysis_disease, "tau_z", "Warburg_Index")
cor_cid_cecr_disease    <- safe_cor_test(analysis_disease, "CID", "CECR")
cor_cid_warburg_disease <- safe_cor_test(analysis_disease, "CID", "Warburg_Index")
cor_mis_tau_disease     <- safe_cor_test(analysis_disease, "MIS", "tau_z")
cor_gap_tau_disease     <- safe_cor_test(analysis_disease, "Cytosolic_Gap", "tau_z")
cor_wgap_tau_disease    <- safe_cor_test(analysis_disease, "Warburg_Gap", "tau_z")

corr_table <- dplyr::bind_rows(
  data.frame(Analysis = "ALL_tau_z_vs_CECR", N = cor_tau_cecr_all$n, Rho = cor_tau_cecr_all$estimate, P_value = cor_tau_cecr_all$p.value),
  data.frame(Analysis = "ALL_tau_z_vs_MECR", N = cor_tau_mecr_all$n, Rho = cor_tau_mecr_all$estimate, P_value = cor_tau_mecr_all$p.value),
  data.frame(Analysis = "ALL_tau_z_vs_Warburg_Index", N = cor_tau_warburg_all$n, Rho = cor_tau_warburg_all$estimate, P_value = cor_tau_warburg_all$p.value),
  data.frame(Analysis = "ALL_CID_vs_CECR", N = cor_cid_cecr_all$n, Rho = cor_cid_cecr_all$estimate, P_value = cor_cid_cecr_all$p.value),
  data.frame(Analysis = "ALL_CID_vs_Warburg_Index", N = cor_cid_warburg_all$n, Rho = cor_cid_warburg_all$estimate, P_value = cor_cid_warburg_all$p.value),
  data.frame(Analysis = "ALL_MIS_vs_tau_z", N = cor_mis_tau_all$n, Rho = cor_mis_tau_all$estimate, P_value = cor_mis_tau_all$p.value),
  data.frame(Analysis = "ALL_Cytosolic_Gap_vs_tau_z", N = cor_gap_tau_all$n, Rho = cor_gap_tau_all$estimate, P_value = cor_gap_tau_all$p.value),
  data.frame(Analysis = "ALL_Warburg_Gap_vs_tau_z", N = cor_wgap_tau_all$n, Rho = cor_wgap_tau_all$estimate, P_value = cor_wgap_tau_all$p.value),
  data.frame(Analysis = "SLE_tau_z_vs_CECR", N = cor_tau_cecr_disease$n, Rho = cor_tau_cecr_disease$estimate, P_value = cor_tau_cecr_disease$p.value),
  data.frame(Analysis = "SLE_tau_z_vs_MECR", N = cor_tau_mecr_disease$n, Rho = cor_tau_mecr_disease$estimate, P_value = cor_tau_mecr_disease$p.value),
  data.frame(Analysis = "SLE_tau_z_vs_Warburg_Index", N = cor_tau_warburg_disease$n, Rho = cor_tau_warburg_disease$estimate, P_value = cor_tau_warburg_disease$p.value),
  data.frame(Analysis = "SLE_CID_vs_CECR", N = cor_cid_cecr_disease$n, Rho = cor_cid_cecr_disease$estimate, P_value = cor_cid_cecr_disease$p.value),
  data.frame(Analysis = "SLE_CID_vs_Warburg_Index", N = cor_cid_warburg_disease$n, Rho = cor_cid_warburg_disease$estimate, P_value = cor_cid_warburg_disease$p.value),
  data.frame(Analysis = "SLE_MIS_vs_tau_z", N = cor_mis_tau_disease$n, Rho = cor_mis_tau_disease$estimate, P_value = cor_mis_tau_disease$p.value),
  data.frame(Analysis = "SLE_Cytosolic_Gap_vs_tau_z", N = cor_gap_tau_disease$n, Rho = cor_gap_tau_disease$estimate, P_value = cor_gap_tau_disease$p.value),
  data.frame(Analysis = "SLE_Warburg_Gap_vs_tau_z", N = cor_wgap_tau_disease$n, Rho = cor_wgap_tau_disease$estimate, P_value = cor_wgap_tau_disease$p.value),
  data.frame(Analysis = "SLE_tau_z_vs_SLEDAI", N = cor_tauz_sledai$n, Rho = cor_tauz_sledai$estimate, P_value = cor_tauz_sledai$p.value)
)

## 23. Group comparisons and summaries ------------------------------------------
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
    CECR_mean = mean(CECR, na.rm = TRUE), CECR_sd = sd(CECR, na.rm = TRUE),
    MECR_mean = mean(MECR, na.rm = TRUE), MECR_sd = sd(MECR, na.rm = TRUE),
    Warburg_Index_mean = mean(Warburg_Index, na.rm = TRUE), Warburg_Index_sd = sd(Warburg_Index, na.rm = TRUE),
    tau_z_mean = mean(tau_z, na.rm = TRUE), tau_z_sd = sd(tau_z, na.rm = TRUE),
    CID_mean = mean(CID, na.rm = TRUE), CID_sd = sd(CID, na.rm = TRUE),
    MIS_mean = mean(MIS, na.rm = TRUE), MIS_sd = sd(MIS, na.rm = TRUE),
    Cytosolic_Gap_mean = mean(Cytosolic_Gap, na.rm = TRUE), Cytosolic_Gap_sd = sd(Cytosolic_Gap, na.rm = TRUE),
    Warburg_Gap_mean = mean(Warburg_Gap, na.rm = TRUE), Warburg_Gap_sd = sd(Warburg_Gap, na.rm = TRUE),
    Global_Gap_mean = mean(Global_Gap, na.rm = TRUE), Global_Gap_sd = sd(Global_Gap, na.rm = TRUE),
    MIS_version = dplyr::first(MIS_version),
    .groups = "drop"
  )

## 24. CD4 subtype profile across the full cross-sectional cohort (NEW) --------
## Direct, full-power (no dominant-phenotype exclusions) look at all six CD4
## z-scores by Group -- useful groundwork before committing to any one
## SLE-polarization hypothesis (Tfh and Th1/IFN skewing are more
## literature-typical expectations here than Th2, but nothing is assumed).
group_all_df <- scores_df %>% dplyr::mutate(ImmuneState = Group)
group_all_df$ImmuneState <- factor(group_all_df$ImmuneState,
                                    levels = c("Control", disease_groups))

subtype_group_comp <- lapply(cd4_subtypes, function(st) {
  compare_metric_by_group(group_all_df, paste0(cd4_safe[[st]], "_z")) %>%
    dplyr::mutate(Subtype = st)
}) %>% dplyr::bind_rows()

subtype_mean_by_group <- group_all_df %>%
  dplyr::group_by(Group) %>%
  dplyr::summarise(
    n = dplyr::n(),
    dplyr::across(dplyr::all_of(paste0(unname(cd4_safe), "_z")), ~ mean(.x, na.rm = TRUE)),
    .groups = "drop"
  )

dominant_by_group <- subtype_mean_by_group %>%
  dplyr::rowwise() %>%
  dplyr::mutate(
    Dominant_subtype = cd4_subtypes[which.max(dplyr::c_across(dplyr::all_of(paste0(unname(cd4_safe), "_z"))))]
  ) %>%
  dplyr::ungroup() %>%
  dplyr::select(Group, n, Dominant_subtype)

cat("\nMean CD4 subtype z-scores by SLE-activity group (full N, no exclusions):\n")
print(as.data.frame(subtype_mean_by_group))
cat("\nHighest-mean-z subtype per group:\n")
print(as.data.frame(dominant_by_group))

cat("\nDominant-CD4-phenotype assignment counts within each SLE-activity tier:\n")
for (dg in disease_groups) {
  tab <- table(sub("^.*_", "", as.character(scores_df$ImmuneState[scores_df$Group == dg])), useNA = "ifany")
  cat("\n", dg, ":\n", sep = "")
  print(tab)
}

## 25. Figures -----------------------------------------------------------------
p_density <- ggplot(sample_tau, aes(x = tau_z, color = ImmuneState, fill = ImmuneState)) +
  geom_density(alpha = 0.25, linewidth = 1.2, na.rm = TRUE) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.8) +
  labs(title = "Tau-axis density by immune state", x = "tau_z", y = "Density") +
  theme_minimal(base_size = 16) +
  theme(legend.position = "top", plot.title = element_text(face = "bold"))

subtype_long <- group_all_df %>%
  tidyr::pivot_longer(cols = dplyr::all_of(paste0(unname(cd4_safe), "_z")),
                       names_to = "Subtype_col", values_to = "z") %>%
  dplyr::mutate(Subtype = cd4_subtypes[match(Subtype_col, paste0(unname(cd4_safe), "_z"))])

p_subtype_profile <- ggplot(subtype_long, aes(x = Subtype, y = z, fill = Subtype)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA, na.rm = TRUE) +
  facet_wrap(~ Group) +
  labs(title = "CD4 subtype z-score profile by SLE-activity group", x = "", y = "z-score") +
  theme_minimal(base_size = 13) +
  theme(plot.title = element_text(face = "bold"), legend.position = "none",
        axis.text.x = element_text(angle = 45, hjust = 1))

p_global_gap <- ggplot(analysis_df, aes(x = ImmuneState, y = Global_Gap, fill = ImmuneState)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA, na.rm = TRUE) +
  geom_jitter(width = 0.12, alpha = 0.7, size = 2, na.rm = TRUE) +
  labs(title = "Global metabolic response gap by immune state", x = "", y = "Global_Gap = Global_Response - MIS") +
  theme_minimal(base_size = 15) +
  theme(plot.title = element_text(face = "bold"), legend.position = "none",
        axis.text.x = element_text(angle = 20, hjust = 1))

p_tau_sledai <- sample_tau %>%
  dplyr::filter(Group != "Control") %>%
  ggplot(aes(x = SLEDAI, y = tau_z, color = Group)) +
  geom_point(size = 2.5, alpha = 0.8, na.rm = TRUE) +
  geom_smooth(method = "lm", se = TRUE, color = "black", fill = "grey80", na.rm = TRUE) +
  labs(
    title = "tau-z vs continuous SLEDAI",
    subtitle = paste0("Spearman rho = ", round(cor_tauz_sledai$estimate, 2),
                      ", p = ", signif(cor_tauz_sledai$p.value, 3)),
    x = "SLEDAI", y = "tau-z"
  ) +
  theme_minimal(base_size = 14) +
  theme(plot.title = element_text(face = "bold"), legend.position = "bottom")

ggsave("TAO_Figures/TauAxis_Density_by_ImmuneState.png", p_density, width = 8, height = 6, dpi = 300)
ggsave("TAO_Figures/CD4Subtype_Profile_by_SLEGroup.png", p_subtype_profile, width = 10, height = 8, dpi = 300)
ggsave("TAO_Figures/Global_Gap_by_ImmuneState.png", p_global_gap, width = 8, height = 6, dpi = 300)
ggsave("TAO_Figures/TauZ_vs_SLEDAI.png", p_tau_sledai, width = 8, height = 6, dpi = 300)

## 26. Export final workbook -----------------------------------------------------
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
  GlobalGap_Comp = global_gap_comp,
  CD4Subtype_GroupComp = subtype_group_comp,
  SubtypeMean_byGroup = as.data.frame(subtype_mean_by_group),
  Dominant_bySubtype_byGroup = as.data.frame(dominant_by_group)
)

writexl::write_xlsx(
  energy_excel,
  "TAO_Results/GSE65391_SLE_CECR_MECR_Warburg_TAO_CD4_CID_MIS_GAP_Analysis.xlsx"
)

cat("\nCore TAO pipeline complete. Outputs written to TAO_Results/ and TAO_Figures/\n")
cat("Reminder: this used one cross-sectional (earliest-visit) sample per subject.\n")
cat("The remaining", "longitudinal visits were not analyzed -- see the header note\n")
cat("at the top of this script if you want a repeated-measures extension.\n")

################################################################################
## AIPA extension -- adapted from the GSE185263 Sepsis / GSE141631 Allergy
## TAO/AIPA pipelines
##
## Discovery population:
##   All SLE cross-sectional samples (Low_Activity/Moderate_Activity/
##   High_Activity) with complete six-program CD4 scores.
##
## Controls:
##   Healthy children are projected into the SLE-derived PCA space.
##
## Clinical validation:
##   Unlike allergy (no severity score available), SLE has a genuine
##   continuous disease-activity index -- SLEDAI -- and a clinically serious
##   binary outcome -- renal (lupus nephritis) involvement -- so this
##   section is structured closer to the original sepsis SOFA/mortality
##   validation than the allergy version was.
##
## NOTE on pole definition: the Effector (TH2+TH17) vs Adaptive/Regulatory
## (TH1+Tfh+FOXP3 Treg+Tr1-like) pole grouping and Hypothesis_Weight vector
## below are kept IDENTICAL to the sepsis/allergy pipelines for cross-disease
## comparability. This grouping is arguably more literature-plausible for SLE
## than it was for allergy -- Tfh (germinal-center/autoantibody help) and a
## Th1/IFN signature are both classically implicated in lupus, so having them
## co-locate on the same "Adaptive" pole is not an unreasonable prior here --
## but it is still a carried-over assumption, not something this script
## derives from SLE data itself. Swap the AIPA_H formula in 26.1 if you want
## a different grouping (e.g. Tfh isolated as its own pole).
################################################################################

## AIPA plotting dependencies ---------------------------------------------------
for (pkg in c("patchwork", "ggrepel", "scales")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}
suppressPackageStartupMessages({
  library(patchwork)
  library(ggrepel)
  library(scales)
})

################################################################################
## 27. Adaptive Immune Polarization Axis (AIPA) ---------------------------------
################################################################################
## Primary biological hypothesis:
##   TH2/TH17 pole  <---- continuous AIPA ---->  TH1/Tfh/FOXP3-Treg/Tr1 pole
##
## AIPA is estimated in two complementary ways:
##   1. AIPA_H: hypothesis-directed contrast of the six continuous CD4 z-scores.
##   2. AIPA_PC1: data-driven first principal component of the six CD4 z-scores,
##      oriented to correlate positively with AIPA_H.
##
## Primary discovery population: SLE samples only, to prevent diagnosis from
## dominating the latent axis. Healthy controls are projected into the
## SLE-derived PCA space as an external reference/sensitivity analysis.

cat("\nBeginning AIPA analysis...\n")

## Collapse tier-prefixed immune-state labels into the six biological CD4
## programs while preserving SLE-activity Group separately.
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
      levels = c("Control", "TH1", "TH2", "TH17", "Tfh", "FOXP3 Treg", "Tr1-like")
    )
  )

cat("\nAIPA dominant-program distribution:\n")
print(table(analysis_df$AIPA_DominantProgram, useNA = "ifany"))

dir.create("SLE_AIPA_Results", showWarnings = FALSE, recursive = TRUE)
dir.create("SLE_AIPA_Figures", showWarnings = FALSE, recursive = TRUE)
dir.create("SLE_AIPA_Figures/Individual", showWarnings = FALSE, recursive = TRUE)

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

## 27.1 Hypothesis-directed AIPA score -----------------------------------------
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

## 27.2 SLE-derived PCA and projection of all samples ----------------------------
sle_complete_idx <- which(
  analysis_df$Group != "Control" &
    stats::complete.cases(analysis_df[, aipa_z_cols, drop = FALSE])
)

if (length(sle_complete_idx) < 10) {
  stop("Too few complete SLE samples for a stable six-score AIPA PCA.")
}

X_sle <- as.matrix(analysis_df[sle_complete_idx, aipa_z_cols, drop = FALSE])
colnames(X_sle) <- required_aipa_subtypes

## Scores are already standardized, but PCA re-centers within SLE discovery data.
aipa_pca <- stats::prcomp(X_sle, center = TRUE, scale. = FALSE)

## Project every complete sample (including Healthy controls) into
## SLE-derived loading space.
all_complete_idx <- which(stats::complete.cases(analysis_df[, aipa_z_cols, drop = FALSE]))
X_all <- as.matrix(analysis_df[all_complete_idx, aipa_z_cols, drop = FALSE])
colnames(X_all) <- required_aipa_subtypes
X_all_centered <- sweep(X_all, 2, aipa_pca$center, FUN = "-")
projected_scores <- X_all_centered %*% aipa_pca$rotation

analysis_df$AIPA_PC1_raw <- NA_real_
analysis_df$AIPA_PC2_raw <- NA_real_
analysis_df$AIPA_PC1_raw[all_complete_idx] <- projected_scores[, 1]
analysis_df$AIPA_PC2_raw[all_complete_idx] <- projected_scores[, 2]

## Orient PC1 so positive values indicate TH1/Tfh/FOXP3/Tr1 pole.
orient_cor <- suppressWarnings(stats::cor(
  analysis_df$AIPA_PC1_raw[sle_complete_idx],
  analysis_df$AIPA_H[sle_complete_idx],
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

## SLE quartiles for robust end-state comparisons.
sle_aipa_values <- analysis_df$AIPA_PC1[analysis_df$Group != "Control"]
aipa_q <- stats::quantile(sle_aipa_values, probs = c(0.25, 0.75), na.rm = TRUE)
analysis_df$AIPA_Quartile <- NA_character_
analysis_df$AIPA_Quartile[
  analysis_df$Group != "Control" & analysis_df$AIPA_PC1 <= aipa_q[1]
] <- "Q1_TH2_TH17_pole"
analysis_df$AIPA_Quartile[
  analysis_df$Group != "Control" & analysis_df$AIPA_PC1 >= aipa_q[2]
] <- "Q4_TH1_Regulatory_pole"
analysis_df$AIPA_Quartile[
  analysis_df$Group != "Control" & is.na(analysis_df$AIPA_Quartile)
] <- "Middle_50pct"

## 27.3 Eigenvalues, loadings, communal structure --------------------------------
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

## 27.4 Permutation test for dominant latent component ---------------------------
set.seed(65391)
N_PERM <- 1000
perm_pc1 <- replicate(N_PERM, {
  X_perm <- apply(X_sle, 2, sample, replace = FALSE)
  p <- stats::prcomp(X_perm, center = TRUE, scale. = FALSE)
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

## 27.5 Bootstrap stability of PC1 loadings --------------------------------------
set.seed(65392)
N_BOOT <- 1000
boot_loadings <- matrix(NA_real_, nrow = N_BOOT, ncol = ncol(X_sle),
                        dimnames = list(NULL, colnames(X_sle)))

for (b in seq_len(N_BOOT)) {
  idx_b <- sample(seq_len(nrow(X_sle)), replace = TRUE)
  p_b <- try(stats::prcomp(X_sle[idx_b, , drop = FALSE], center = TRUE, scale. = FALSE),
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

## 27.6 One-factor sensitivity model ---------------------------------------------
aipa_factor <- try(stats::factanal(X_sle, factors = 1, scores = "regression"), silent = TRUE)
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

## 27.7 Correlation matrix: AIPA, tau, gaps, capacity, induction -----------------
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

aipa_corr_core_sle <- make_pairwise_cor_table(
  analysis_df %>% dplyr::filter(Group != "Control"),
  c("AIPA_H", "AIPA_PC1", "AIPA_Consensus"),
  setdiff(aipa_core_metrics, c("AIPA_H", "AIPA_PC1", "AIPA_Consensus")),
  "SLE_only"
)

aipa_corr_core <- dplyr::bind_rows(aipa_corr_core_all, aipa_corr_core_sle)

## All TAO modules against AIPA in SLE-only and all samples.
aipa_module_corr <- dplyr::bind_rows(
  make_pairwise_cor_table(analysis_df, c("AIPA_PC1"), tau_module_names, "All_samples"),
  make_pairwise_cor_table(
    analysis_df %>% dplyr::filter(Group != "Control"),
    c("AIPA_PC1"), tau_module_names, "SLE_only"
  )
) %>%
  dplyr::arrange(Population, P_adj)

## 27.8 Continuous regression of metabolic outcomes on AIPA ----------------------
fit_aipa_metric <- function(df, outcome, population_label) {
  required_cols <- c(outcome, "AIPA_PC1")
  missing_cols <- setdiff(required_cols, colnames(df))

  if (length(missing_cols) > 0L) {
    return(data.frame(Population = population_label, Outcome = outcome, N = 0L,
                      Beta = NA_real_, SE = NA_real_, T = NA_real_,
                      P_raw = NA_real_, R2 = NA_real_, stringsAsFactors = FALSE))
  }

  sub <- data.frame(
    outcome_value = suppressWarnings(as.numeric(df[[outcome]])),
    AIPA_PC1 = suppressWarnings(as.numeric(df[["AIPA_PC1"]])),
    stringsAsFactors = FALSE
  )
  sub <- sub[stats::complete.cases(sub), , drop = FALSE]

  outcome_sd <- if (nrow(sub) >= 2L) stats::sd(sub$outcome_value) else NA_real_
  predictor_sd <- if (nrow(sub) >= 2L) stats::sd(sub$AIPA_PC1) else NA_real_

  if (nrow(sub) < 10L || !is.finite(outcome_sd) || outcome_sd == 0 ||
      !is.finite(predictor_sd) || predictor_sd == 0) {
    return(data.frame(Population = population_label, Outcome = outcome, N = nrow(sub),
                      Beta = NA_real_, SE = NA_real_, T = NA_real_,
                      P_raw = NA_real_, R2 = NA_real_, stringsAsFactors = FALSE))
  }

  fit <- stats::lm(outcome_value ~ AIPA_PC1, data = sub)
  fit_summary <- summary(fit)
  co <- fit_summary$coefficients["AIPA_PC1", ]

  data.frame(
    Population = population_label, Outcome = outcome, N = nrow(sub),
    Beta = unname(co[["Estimate"]]), SE = unname(co[["Std. Error"]]),
    T = unname(co[["t value"]]), P_raw = unname(co[["Pr(>|t|)"]]),
    R2 = unname(fit_summary$r.squared), stringsAsFactors = FALSE
  )
}

aipa_regression_outcomes <- unique(c(
  "tau_z", "CECR", "MECR", "Warburg_Index", "CID", "MIS",
  "Cytosolic_Gap", "Warburg_Gap", "Global_Gap", tau_module_names
))
aipa_regression_outcomes <- intersect(aipa_regression_outcomes, colnames(analysis_df))

aipa_regression_table <- dplyr::bind_rows(
  lapply(aipa_regression_outcomes, function(v) fit_aipa_metric(analysis_df, v, "All_samples")),
  lapply(aipa_regression_outcomes, function(v)
    fit_aipa_metric(analysis_df %>% dplyr::filter(Group != "Control"), v, "SLE_only"))
) %>%
  dplyr::group_by(Population) %>%
  dplyr::mutate(P_adj = p.adjust(P_raw, method = "BH")) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(Population, P_adj)

## 27.9 SLE quartile comparison: opposite AIPA poles ------------------------------
aipa_quartile_df <- analysis_df %>%
  dplyr::filter(Group != "Control",
                AIPA_Quartile %in% c("Q1_TH2_TH17_pole", "Q4_TH1_Regulatory_pole")) %>%
  dplyr::mutate(
    AIPA_Quartile = factor(AIPA_Quartile,
                           levels = c("Q1_TH2_TH17_pole", "Q4_TH1_Regulatory_pole"))
  )

compare_aipa_quartiles <- function(metric) {
  sub <- aipa_quartile_df %>%
    dplyr::select(AIPA_Quartile, dplyr::all_of(metric)) %>%
    dplyr::filter(!is.na(.data[[metric]]))

  x <- sub %>% dplyr::filter(AIPA_Quartile == "Q1_TH2_TH17_pole") %>% dplyr::pull(dplyr::all_of(metric))
  y <- sub %>% dplyr::filter(AIPA_Quartile == "Q4_TH1_Regulatory_pole") %>% dplyr::pull(dplyr::all_of(metric))

  if (length(x) < 2 || length(y) < 2) {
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

aipa_quartile_metrics <- unique(c(
  "tau_z", "CECR", "MECR", "Warburg_Index", "CID", "MIS",
  "Cytosolic_Gap", "Warburg_Gap", "Global_Gap", tau_module_names
))
aipa_quartile_metrics <- intersect(aipa_quartile_metrics, colnames(aipa_quartile_df))

aipa_quartile_comparison <- dplyr::bind_rows(
  lapply(aipa_quartile_metrics, compare_aipa_quartiles)
) %>%
  dplyr::mutate(P_adj = p.adjust(P_raw, method = "BH")) %>%
  dplyr::arrange(P_adj)

## 27.10 Gene-level continuous AIPA association within SLE samples --------------
## This tests whether the immunometabolic axis is supported beyond the genes
## used to define the CD4 classifier. Classifier genes are flagged for
## transparency.
sle_aipa_gene_idx <- which(analysis_df$Group != "Control" & !is.na(analysis_df$AIPA_PC1))
X_gene <- expr_full[, analysis_df$Sample[sle_aipa_gene_idx], drop = FALSE]
aipa_gene_predictor <- analysis_df$AIPA_PC1[sle_aipa_gene_idx]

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
    Direction = ifelse(AIPA_Beta >= 0, "TH1/Tfh/Treg/Tr1 pole", "TH2/TH17 pole")
  ) %>%
  dplyr::select(
    ENSG, GeneSymbol, Modules, Enzyme, Category, TCD4_Subtype,
    Is_CD4_Classifier_Gene, Is_TAO_Gene, Direction,
    AIPA_Beta, Mean_Expression, T_value, P_raw, P_adj, B_statistic
  )

## Non-classifier sensitivity table avoids tautological interpretation.
aipa_gene_nonclassifier <- aipa_gene_table %>%
  dplyr::filter(!Is_CD4_Classifier_Gene)

## 27.11 Subtype-level AIPA summary ----------------------------------------------
aipa_subtype_summary <- analysis_df %>%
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

## 27.11.1 Clinical association with SLEDAI and renal involvement ---------------
## Unlike allergy, this dataset has a genuine continuous severity score
## (SLEDAI) and a clinically serious binary outcome (renal/nephritis
## involvement), so this mirrors the original sepsis SOFA/mortality
## validation more closely than the allergy version could.
sle_clinical_aipa <- analysis_df %>%
  dplyr::filter(Group != "Control", !is.na(AIPA_PC1)) %>%
  dplyr::mutate(
    Activity_Ordinal = dplyr::case_when(
      Group == "Low_Activity" ~ 1,
      Group == "Moderate_Activity" ~ 2,
      Group == "High_Activity" ~ 3,
      TRUE ~ NA_real_
    ),
    Renal_binary = dplyr::case_when(
      Renal == "1" ~ 1,
      Renal == "0" ~ 0,
      TRUE ~ NA_real_
    )
  )

cor_aipa_sledai_continuous <- safe_cor_test(sle_clinical_aipa, "AIPA_PC1", "SLEDAI")
cor_aipa_activity_ordinal  <- safe_cor_test(sle_clinical_aipa, "AIPA_PC1", "Activity_Ordinal")

aipa_severity_summary <- sle_clinical_aipa %>%
  dplyr::group_by(Group) %>%
  dplyr::summarise(
    N = dplyr::n(),
    AIPA_mean = mean(AIPA_PC1, na.rm = TRUE),
    AIPA_sd = stats::sd(AIPA_PC1, na.rm = TRUE),
    AIPA_median = stats::median(AIPA_PC1, na.rm = TRUE),
    AIPA_IQR = stats::IQR(AIPA_PC1, na.rm = TRUE),
    .groups = "drop"
  )

aipa_renal_model <- NULL
aipa_renal_table <- data.frame()

renal_complete <- sle_clinical_aipa %>%
  dplyr::filter(!is.na(Renal_binary), !is.na(AIPA_PC1), !is.na(SLEDAI), !is.na(Age), !is.na(Sex))

if (nrow(renal_complete) >= 20L &&
    length(unique(renal_complete$Renal_binary)) == 2L) {

  aipa_renal_model <- stats::glm(
    Renal_binary ~ AIPA_PC1 + SLEDAI + Age + Sex,
    data = renal_complete,
    family = stats::binomial()
  )

  renal_coef <- summary(aipa_renal_model)$coefficients

  aipa_renal_table <- data.frame(
    Term = rownames(renal_coef),
    Beta = renal_coef[, "Estimate"],
    SE = renal_coef[, "Std. Error"],
    Z = renal_coef[, "z value"],
    P_value = renal_coef[, "Pr(>|z|)"],
    OR = exp(renal_coef[, "Estimate"]),
    CI_low = exp(renal_coef[, "Estimate"] - 1.96 * renal_coef[, "Std. Error"]),
    CI_high = exp(renal_coef[, "Estimate"] + 1.96 * renal_coef[, "Std. Error"]),
    row.names = NULL,
    stringsAsFactors = FALSE
  )
} else {
  warning("Insufficient complete cases for the Renal ~ AIPA_PC1 + SLEDAI + Age + Sex model.")
}

aipa_clinical_correlations <- data.frame(
  Analysis = c("AIPA_vs_SLEDAI_continuous", "AIPA_vs_Activity_ordinal"),
  N = c(cor_aipa_sledai_continuous$n, cor_aipa_activity_ordinal$n),
  Rho = c(cor_aipa_sledai_continuous$estimate, cor_aipa_activity_ordinal$estimate),
  P_value = c(cor_aipa_sledai_continuous$p.value, cor_aipa_activity_ordinal$p.value),
  stringsAsFactors = FALSE
)

## 27.12 Figures ------------------------------------------------------------------
## Figure A: scree plot
p_aipa_scree <- ggplot(aipa_eigen_table,
                       aes(x = factor(Component, levels = Component), y = Variance_Explained)) +
  geom_col(width = 0.72, fill = "grey35") +
  geom_line(aes(group = 1), linewidth = 0.8, color = "black") +
  geom_point(size = 2.6, color = "black") +
  geom_hline(yintercept = aipa_permutation_summary$Null_95pct,
             linetype = "dashed", linewidth = 0.8) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  labs(
    title = "AIPA latent structure",
    subtitle = paste0("PC1 permutation p = ", signif(aipa_pc1_perm_p, 3)),
    x = NULL, y = "Variance explained"
  ) +
  theme_minimal(base_size = 14) +
  theme(plot.title = element_text(face = "bold"))

## Figure B: loadings with bootstrap CIs
p_aipa_loadings <- aipa_bootstrap_table %>%
  dplyr::mutate(CD4_Program = factor(CD4_Program, levels = CD4_Program[order(Loading)])) %>%
  ggplot(aes(x = Loading, y = CD4_Program)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0.18) +
  geom_point(size = 3) +
  labs(title = "AIPA PC1 loadings", subtitle = "Bootstrap 95% confidence intervals",
       x = "Oriented PC1 loading", y = NULL) +
  theme_minimal(base_size = 14) +
  theme(plot.title = element_text(face = "bold"))

## Figure C: sample-space PCA
p_aipa_space <- analysis_df %>%
  dplyr::filter(Group != "Control", !is.na(AIPA_PC1), !is.na(AIPA_PC2)) %>%
  ggplot(aes(x = AIPA_PC1, y = AIPA_PC2, color = AIPA_DominantProgram, shape = Group)) +
  geom_hline(yintercept = 0, color = "grey85") +
  geom_vline(xintercept = 0, color = "grey85") +
  geom_point(size = 3, alpha = 0.85) +
  labs(
    title = "SLE adaptive immune-state space",
    x = paste0("AIPA PC1 (", scales::percent(aipa_variance[1], accuracy = 1), ")"),
    y = paste0("PC2 (", scales::percent(aipa_variance[2], accuracy = 1), ")")
  ) +
  theme_minimal(base_size = 14) +
  theme(plot.title = element_text(face = "bold"), legend.position = "bottom")

## Figure D: AIPA distribution by dominant subtype
p_aipa_subtype <- analysis_df %>%
  dplyr::filter(Group != "Control") %>%
  ggplot(aes(x = AIPA_DominantProgram, y = AIPA_PC1, fill = AIPA_DominantProgram)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.65) +
  geom_jitter(width = 0.12, alpha = 0.65, size = 1.8) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(title = "AIPA position by dominant SLE CD4 program", x = NULL, y = "AIPA PC1") +
  theme_minimal(base_size = 14) +
  theme(plot.title = element_text(face = "bold"), legend.position = "none",
        axis.text.x = element_text(angle = 25, hjust = 1))

## Figure E: AIPA vs tau-z
cor_aipa_tau_sle <- safe_cor_test(
  analysis_df %>% dplyr::filter(Group != "Control"), "AIPA_PC1", "tau_z"
)
p_aipa_tau <- analysis_df %>%
  dplyr::filter(Group != "Control") %>%
  ggplot(aes(x = AIPA_PC1, y = tau_z, color = AIPA_DominantProgram, shape = Group)) +
  geom_point(size = 3, alpha = 0.85) +
  geom_smooth(method = "lm", se = TRUE, color = "black", fill = "grey80") +
  labs(
    title = "AIPA-tau coupling in SLE",
    subtitle = paste0("Spearman rho = ", round(cor_aipa_tau_sle$estimate, 2),
                      ", p = ", signif(cor_aipa_tau_sle$p.value, 3)),
    x = "AIPA PC1", y = "tau-z"
  ) +
  theme_minimal(base_size = 14) +
  theme(plot.title = element_text(face = "bold"), legend.position = "bottom")

## Figure E2: AIPA by SLE-activity group
p_aipa_group <- sle_clinical_aipa %>%
  ggplot(aes(x = Group, y = AIPA_PC1, fill = Group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.65) +
  geom_jitter(width = 0.12, alpha = 0.45, size = 1.5) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(
    title = "AIPA distribution across SLE-activity groups",
    subtitle = paste0("Spearman rho with SLEDAI = ", round(cor_aipa_sledai_continuous$estimate, 2),
                      ", p = ", signif(cor_aipa_sledai_continuous$p.value, 3)),
    x = NULL, y = "AIPA PC1"
  ) +
  theme_minimal(base_size = 14) +
  theme(plot.title = element_text(face = "bold"), legend.position = "none")

## Figure F: AIPA against the three gap metrics
plot_aipa_gap <- function(metric, label) {
  z <- safe_cor_test(analysis_df %>% dplyr::filter(Group != "Control"), "AIPA_PC1", metric)
  analysis_df %>%
    dplyr::filter(Group != "Control") %>%
    ggplot(aes(x = AIPA_PC1, y = .data[[metric]], color = AIPA_DominantProgram, shape = Group)) +
    geom_point(size = 2.5, alpha = 0.8) +
    geom_smooth(method = "lm", se = TRUE, color = "black", fill = "grey85") +
    labs(title = label, subtitle = paste0("rho = ", round(z$estimate, 2), ", p = ", signif(z$p.value, 3)),
         x = "AIPA PC1", y = label) +
    theme_minimal(base_size = 12) +
    theme(plot.title = element_text(face = "bold"), legend.position = "none")
}

p_aipa_cytogap <- plot_aipa_gap("Cytosolic_Gap", "Cytosolic gap")
p_aipa_warbgap <- plot_aipa_gap("Warburg_Gap", "Warburg gap")
p_aipa_globalgap <- plot_aipa_gap("Global_Gap", "Global gap")
p_aipa_gaps <- p_aipa_cytogap + p_aipa_warbgap + p_aipa_globalgap +
  patchwork::plot_layout(ncol = 3)

## Figure G: module correlation heatmap (SLE samples only)
aipa_module_heat <- aipa_module_corr %>%
  dplyr::filter(Population == "SLE_only") %>%
  dplyr::mutate(
    Significance = dplyr::case_when(
      P_adj < 0.001 ~ "***", P_adj < 0.01 ~ "**", P_adj < 0.05 ~ "*", TRUE ~ ""
    ),
    Y = factor(Y, levels = rev(Y[order(Rho)]))
  )

p_aipa_module_heat <- ggplot(aipa_module_heat, aes(x = "AIPA PC1", y = Y, fill = Rho)) +
  geom_tile(color = "white") +
  geom_text(aes(label = paste0(sprintf("%.2f", Rho), Significance)), size = 3.2) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = 0, limits = c(-1, 1)) +
  labs(title = "AIPA coupling to TAO modules in SLE", x = NULL, y = NULL, fill = "Spearman rho") +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold"), panel.grid = element_blank(),
        axis.text.x = element_text(face = "bold"))

## Figure H: opposite-pole module effects
quartile_plot_data <- aipa_quartile_comparison %>%
  dplyr::filter(Metric %in% tau_module_names) %>%
  dplyr::mutate(
    Metric = factor(Metric, levels = Metric[order(Delta_Q4_minus_Q1)]),
    Sig = ifelse(P_adj < 0.05, "FDR < 0.05", "Not FDR-significant")
  )

p_aipa_quartile <- ggplot(quartile_plot_data, aes(x = Delta_Q4_minus_Q1, y = Metric, shape = Sig)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_point(size = 3) +
  labs(
    title = "Metabolic-module shift between opposite AIPA poles",
    subtitle = "Q4 TH1/Tfh/Treg/Tr1 pole minus Q1 TH2/TH17 pole",
    x = "Difference in mean module expression", y = NULL, shape = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold"), legend.position = "bottom")

## Figure I: conceptual loading map
loading_labels <- aipa_loading_table %>%
  dplyr::mutate(y = 0, label_y = ifelse(PC1_Loading >= 0, 0.10, -0.10))

p_aipa_axis <- ggplot(loading_labels, aes(x = PC1_Loading, y = y)) +
  geom_segment(aes(x = min(PC1_Loading) - 0.1, xend = max(PC1_Loading) + 0.1, y = 0, yend = 0),
               arrow = arrow(ends = "both", length = grid::unit(0.15, "cm")), linewidth = 0.8) +
  geom_point(size = 4) +
  ggrepel::geom_text_repel(aes(label = CD4_Program), nudge_y = loading_labels$label_y,
                           direction = "both", seed = 65391) +
  annotate("text", x = min(loading_labels$PC1_Loading) - 0.05, y = 0.22,
           label = "TH2/TH17 pole", fontface = "bold", hjust = 0) +
  annotate("text", x = max(loading_labels$PC1_Loading) + 0.05, y = 0.22,
           label = "TH1/Tfh/Treg/Tr1 pole", fontface = "bold", hjust = 1) +
  coord_cartesian(ylim = c(-0.35, 0.35), clip = "off") +
  labs(title = "Adaptive Immune Polarization Axis (AIPA)", x = "Oriented PC1 loading", y = NULL) +
  theme_void(base_size = 14) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5), plot.margin = margin(10, 30, 10, 30))

## Save individual figures (PNG + PDF)
figure_list <- list(
  AIPA_01_Scree = p_aipa_scree,
  AIPA_02_Loadings = p_aipa_loadings,
  AIPA_03_ImmuneStateSpace = p_aipa_space,
  AIPA_04_BySubtype = p_aipa_subtype,
  AIPA_05_vs_Tau = p_aipa_tau,
  AIPA_06_Gaps = p_aipa_gaps,
  AIPA_07_ModuleCorrelations = p_aipa_module_heat,
  AIPA_08_QuartileModuleShift = p_aipa_quartile,
  AIPA_09_ConceptualAxis = p_aipa_axis,
  AIPA_10_BySLEGroup = p_aipa_group
)

for (nm in names(figure_list)) {
  fig_width <- ifelse(nm == "AIPA_06_Gaps", 14, 8)
  fig_height <- ifelse(nm == "AIPA_07_ModuleCorrelations", 10, 6)
  ggsave(file.path("SLE_AIPA_Figures/Individual", paste0(nm, ".png")),
         figure_list[[nm]], width = fig_width, height = fig_height, dpi = 350, bg = "white")
  ggsave(file.path("SLE_AIPA_Figures/Individual", paste0(nm, ".pdf")),
         figure_list[[nm]], width = fig_width, height = fig_height, device = cairo_pdf, bg = "white")
}

## Manuscript-style composite figures
p_aipa_main <- (p_aipa_scree | p_aipa_loadings) /
  (p_aipa_subtype | p_aipa_tau) +
  patchwork::plot_annotation(
    title = "Adaptive Immune Polarization Axis in GSE65391 whole-blood microarray (pediatric SLE)",
    tag_levels = "A"
  )

ggsave("SLE_AIPA_Figures/Figure_AIPA_Main.png", p_aipa_main,
       width = 14, height = 11, dpi = 400, bg = "white")
ggsave("SLE_AIPA_Figures/Figure_AIPA_Main.pdf", p_aipa_main,
       width = 14, height = 11, device = cairo_pdf, bg = "white")

p_aipa_metabolic <- p_aipa_gaps /
  (p_aipa_module_heat | p_aipa_quartile) +
  patchwork::plot_annotation(
    title = "AIPA-linked immunometabolic remodeling",
    tag_levels = "A"
  )

ggsave("SLE_AIPA_Figures/Figure_AIPA_Immunometabolic.png", p_aipa_metabolic,
       width = 16, height = 15, dpi = 400, bg = "white")
ggsave("SLE_AIPA_Figures/Figure_AIPA_Immunometabolic.pdf", p_aipa_metabolic,
       width = 16, height = 15, device = cairo_pdf, bg = "white")

## 27.13 Export AIPA workbooks and machine-readable tables -----------------------
aipa_signature_cols <- unname(aipa_z_cols)

explicit_aipa_cols <- unique(intersect(
  c(
    "Sample", "Group", "ImmuneState",
    aipa_signature_cols,
    "AIPA_EffectorPole", "AIPA_AdaptivePole",
    "AIPA_H_raw", "AIPA_H", "AIPA_PC1_raw", "AIPA_PC1", "AIPA_PC2",
    "AIPA_Consensus", "AIPA_Pole", "AIPA_Quartile",
    "tau_z", "CECR", "MECR", "Warburg_Index", "CID", "MIS",
    "Cytosolic_Gap", "Warburg_Gap", "Global_Gap"
  ),
  colnames(analysis_df)
))

tau_module_export_cols <- unique(intersect(
  setdiff(tau_module_names, explicit_aipa_cols),
  colnames(analysis_df)
))

aipa_sample_table <- analysis_df %>%
  dplyr::select(dplyr::all_of(explicit_aipa_cols), dplyr::all_of(tau_module_export_cols))

aipa_parameter_table <- data.frame(
  Parameter = c(
    "Discovery_population", "PCA_centered", "PCA_scaled_again",
    "PC1_orientation_correlation_before_flip", "PC1_orientation_multiplier",
    "PC1_variance_explained", "PC2_variance_explained",
    "PC1_permutation_p", "N_permutations", "N_bootstrap",
    "SLE_Q1_cutpoint", "SLE_Q4_cutpoint"
  ),
  Value = c(
    "SLE_only", "TRUE", "FALSE",
    orient_cor, AIPA_ORIENTATION,
    aipa_variance[1], aipa_variance[2],
    aipa_pc1_perm_p, N_PERM, N_BOOT,
    aipa_q[1], aipa_q[2]
  ),
  stringsAsFactors = FALSE
)

aipa_workbook <- list(
  Clinical_Correlations = aipa_clinical_correlations,
  Severity_Summary = aipa_severity_summary,
  Renal_Model = aipa_renal_table,
  AIPA_Parameters = aipa_parameter_table,
  AIPA_SampleLevel = aipa_sample_table,
  AIPA_SubtypeSummary = aipa_subtype_summary,
  PCA_Eigenvalues = aipa_eigen_table,
  PCA_Loadings = aipa_loading_table,
  Bootstrap_Loadings = aipa_bootstrap_table,
  Factor1_Sensitivity = aipa_factor_table,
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
  "SLE_AIPA_Results/GSE65391_SLE_AIPA_Complete_Results.xlsx"
)

utils::write.csv(aipa_sample_table,
                 "SLE_AIPA_Results/GSE65391_SLE_AIPA_SampleLevel.csv", row.names = FALSE)
utils::write.csv(aipa_loading_table,
                 "SLE_AIPA_Results/GSE65391_SLE_AIPA_Loadings.csv", row.names = FALSE)
utils::write.csv(aipa_module_corr,
                 "SLE_AIPA_Results/GSE65391_SLE_AIPA_ModuleCorrelations.csv", row.names = FALSE)
utils::write.csv(aipa_gene_nonclassifier,
                 "SLE_AIPA_Results/GSE65391_SLE_AIPA_GeneAssociation_NonClassifier.csv", row.names = FALSE)

saveRDS(
  list(
    pca = aipa_pca,
    factor_model = if (!inherits(aipa_factor, "try-error")) aipa_factor else NULL,
    parameters = aipa_parameter_table,
    sample_scores = aipa_sample_table,
    loadings = aipa_loading_table
  ),
  "SLE_AIPA_Results/GSE65391_SLE_AIPA_Model.rds"
)

cat("\nAIPA analysis complete.\n")
cat("Primary score: SLE-derived, hypothesis-oriented AIPA_PC1.\n")
cat("Recall: AIPA_PC1 > 0 = TH1/Tfh/FOXP3Treg/Tr1-like pole; AIPA_PC1 < 0 = TH2/TH17 pole.\n")
cat("AIPA outputs:\n")
cat("1) SLE_AIPA_Results/GSE65391_SLE_AIPA_Complete_Results.xlsx\n")
cat("2) SLE_AIPA_Results/GSE65391_SLE_AIPA_Model.rds\n")
cat("3) SLE_AIPA_Figures/Figure_AIPA_Main.[png|pdf]\n")
cat("4) SLE_AIPA_Figures/Figure_AIPA_Immunometabolic.[png|pdf]\n")
cat("5) SLE_AIPA_Figures/Individual/*.[png|pdf]\n")

cat("\nDONE.\n")
cat("Main outputs:\n")
cat("1) TAO_Results/GSE65391_SLE_CD4Subtype_Comparisons.xlsx\n")
cat("2) TAO_Results/GSE65391_SLE_CECR_MECR_Warburg_TAO_CD4_CID_MIS_GAP_Analysis.xlsx\n")
cat("3) TAO_Figures/*.png\n")
cat("4) SLE_AIPA_Results/*.xlsx / *.rds\n")
cat("5) SLE_AIPA_Figures/*.png / *.pdf\n")
cat("Reminder: cross-sectional (one earliest-visit sample per subject) design throughout.\n")
