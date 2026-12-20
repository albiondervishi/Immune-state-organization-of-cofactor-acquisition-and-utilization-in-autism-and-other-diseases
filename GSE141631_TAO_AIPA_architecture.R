################################################################################
## GSE141631 -- INMA whole-blood allergy multimorbidity (asthma/eczema/
## rhinitis) immunometabolic + CD4 subtype (TAO) analysis pipeline
##
## Adapted from the GSE185263 Sepsis TAO/AIPA pipeline. Same gene panels
## (Gene_TAO.xlsx / T_CD4_2.xlsx), same module + Gap-metric formulas, same
## CD4 dominant-subtype logic -- so results are directly comparable across
## the ASD / Crohn-UC / HepB / Sepsis / Dementia / Allergy TAO analyses.
##
## Cohort (INMA, Spanish children cohort, whole blood, Affymetrix HTA 2.0,
## RMA-normalized log2 intensities already provided in the series matrix):
##   Healthy (no allergic disease):            n = 109
##   Asthma only:                              n = 18
##   Dermatitis(eczema) only:                  n = 48
##   Rhinitis only:                            n = 4   (small -- interpret with caution)
##   Multimorbid (>=2 of asthma/dermatitis/rhinitis): n = 22
##   Total expected cohort: 201 (no exclusions needed -- every subject has a
##   complete allergy/asthma/dermatitis/rhinitis flag set)
##
## Primary hypothesis being tested: allergic children show TH2-dominant CD4
## polarization (elevated TH2 module/z-score, TH2 as winning dominant subtype)
## relative to healthy children, consistent with established Th2 allergy
## immunobiology (IL4/IL5/IL13/GATA3/STAT6 axis).
##
## Expression processing:
##   Data are already RMA-normalized log2 transcript-cluster intensities
##   (GPL17586, Affymetrix HTA 2.0). No count filtering/TMM step is needed
##   here (that step in the sepsis script was RNA-seq-specific). What IS
##   needed here instead is transcript-cluster -> Ensembl gene mapping,
##   since HTA 2.0 IDs (e.g. "TC01000001.hg.1") are not Ensembl IDs and the
##   Gene_TAO.xlsx / T_CD4_2.xlsx panels are keyed on ENSG.
################################################################################

## 0. Setup ---------------------------------------------------------------------
## NOTE: adjust this path to wherever GSE141631_series_matrix.txt,
## Gene_TAO.xlsx and T_CD4_2.xlsx actually live on your machine.
rm(list = ls())
options(stringsAsFactors = FALSE)
setwd("~/Desktop/TAO/Chronic_TH2")

## 1. Libraries -----------------------------------------------------------------
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("hta20transcriptcluster.db", quietly = TRUE)) {
  BiocManager::install("hta20transcriptcluster.db", update = FALSE, ask = FALSE)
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
  library(hta20transcriptcluster.db)
  library(limma)
  library(effsize)
  library(pROC)
  library(writexl)
  library(ggplot2)
})

## 2. Helper functions ----------------------------------------------------------
## (identical to the sepsis pipeline -- dataset-agnostic)

clean_id <- function(x) {
  ## For Ensembl IDs: strips version suffix (".12"). Do NOT use this on
  ## HTA transcript-cluster IDs -- see clean_probe_id() below instead.
  x <- as.character(x)
  x <- trimws(x)
  x <- gsub('"', '', x, fixed = TRUE)
  x <- sub("\\.[0-9]+$", "", x)       # remove Ensembl version suffix
  x <- gsub("\\s+", "", x)
  x
}

clean_probe_id <- function(x) {
  ## Light cleaning only -- HTA transcript-cluster IDs (e.g. "TC01000001.hg.1")
  ## must keep their ".hg.1" suffix intact for annotation-package lookups.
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

## Extract a GEO characteristics field irrespective of duplicated column suffixes
## or samples that are missing a given characteristic (which shifts the raw
## column order for that sample -- GSE141631 has at least one such case, so
## this key-based extraction, not positional indexing, is essential here).
extract_characteristic <- function(pdat, pattern) {
  characteristic_cols <- grep("^characteristics_ch1", colnames(pdat), value = TRUE)
  if (length(characteristic_cols) == 0L) stop("No characteristics_ch1 fields found in GEO metadata.")
  apply(pdat[, characteristic_cols, drop = FALSE], 1, function(z) {
    hit <- z[grepl(pattern, z, ignore.case = TRUE)]
    if (length(hit) == 0L) return(NA_character_)
    sub("^[^:]+:\\s*", "", as.character(hit[1]))
  })
}

## 3. Load GEO metadata + expression, construct allergy-tier phenotype ---------
## Unlike the sepsis series matrix (metadata only, raw counts in a separate
## supplementary file), GSE141631's series matrix already contains the full
## RMA-normalized expression table, so a single getGEO() call gives us both.
series_file <- "GSE141631_series_matrix.txt"
if (!file.exists(series_file) && file.exists(paste0(series_file, ".gz"))) series_file <- paste0(series_file, ".gz")
if (!file.exists(series_file)) stop("GSE141631 Series Matrix not found in: ", getwd())

message("Parsing series matrix (this file is large, ~150MB -- may take a minute)...")
eset <- GEOquery::getGEO(filename = series_file)
pheno_raw <- Biobase::pData(eset)
if (!"geo_accession" %in% colnames(pheno_raw)) pheno_raw$geo_accession <- rownames(pheno_raw)

pheno <- data.frame(
  GSM      = trimws(as.character(pheno_raw$geo_accession)),
  title    = trimws(as.character(pheno_raw$title)),
  Sex_raw  = extract_characteristic(pheno_raw, "^gender:"),
  Age      = suppressWarnings(as.numeric(extract_characteristic(pheno_raw, "^age:"))),  # months
  Allergy  = suppressWarnings(as.integer(extract_characteristic(pheno_raw, "^allergy:"))),
  Asthma   = suppressWarnings(as.integer(extract_characteristic(pheno_raw, "^asthma:"))),
  Dermatitis = suppressWarnings(as.integer(extract_characteristic(pheno_raw, "^dermatitis:"))),
  Rhinitis = suppressWarnings(as.integer(extract_characteristic(pheno_raw, "^rhinitis:"))),
  stringsAsFactors = FALSE
) %>%
  dplyr::mutate(
    Sex = dplyr::case_when(Sex_raw == "1" ~ "Male", Sex_raw == "0" ~ "Female", TRUE ~ NA_character_),
    NDiseases = Asthma + Dermatitis + Rhinitis,
    Group = dplyr::case_when(
      NDiseases == 0 ~ "Control",                                   # Healthy
      NDiseases >= 2 ~ "Multimorbid",
      Asthma == 1     ~ "Asthma_only",
      Dermatitis == 1 ~ "Dermatitis_only",
      Rhinitis == 1   ~ "Rhinitis_only",
      TRUE ~ NA_character_
    )
  ) %>%
  dplyr::filter(GSM != "", title != "", !is.na(Group))

pheno$Group <- factor(pheno$Group, levels = c("Control", "Asthma_only", "Dermatitis_only", "Rhinitis_only", "Multimorbid"))

cat("\nAllergy-tier phenotype table:\n")
print(table(pheno$Group, useNA = "ifany"))
cat("Final subjects:", nrow(pheno), "\n")

expected_n <- c(Control=109L, Asthma_only=18L, Dermatitis_only=48L, Rhinitis_only=4L, Multimorbid=22L)
observed_n <- table(pheno$Group)
if (!all(as.integer(observed_n[names(expected_n)]) == expected_n)) {
  warning("Observed allergy-tier counts differ from expected 109/18/48/4/22. Inspect phenotype parsing.")
}
if (nrow(pheno) != 201L) warning("Expected 201 subjects; observed ", nrow(pheno), ".")
if (any(is.na(pheno$Age))) cat("Note:", sum(is.na(pheno$Age)), "subject(s) missing Age -- retained in analysis, Age simply NA for them.\n")

## 4. Load normalized expression matrix and align to phenotype ------------------
expr_probe <- Biobase::exprs(eset)
colnames(expr_probe) <- trimws(colnames(expr_probe))
rownames(expr_probe) <- clean_probe_id(rownames(expr_probe))

common_gsm <- intersect(pheno$GSM, colnames(expr_probe))
pheno <- pheno %>% dplyr::filter(GSM %in% common_gsm) %>% dplyr::arrange(match(GSM, common_gsm))
expr_probe <- expr_probe[, pheno$GSM, drop = FALSE]
stopifnot(identical(colnames(expr_probe), pheno$GSM))

cat("Aligned probe-level expression matrix:", nrow(expr_probe), "transcript clusters x", ncol(expr_probe), "samples\n")
print(table(pheno$Group))

## 5. Transcript-cluster -> Ensembl gene mapping, collapse to gene level --------
## Two-step mapping (PROBEID -> SYMBOL via hta20transcriptcluster.db, then
## SYMBOL -> ENSEMBL via org.Hs.eg.db) avoids depending on whether the chip
## package directly exposes an ENSEMBL column.
probe_ids <- rownames(expr_probe)

map_symbol <- AnnotationDbi::select(
  hta20transcriptcluster.db,
  keys = probe_ids,
  keytype = "PROBEID",
  columns = "SYMBOL"
) %>%
  as.data.frame(stringsAsFactors = FALSE) %>%
  dplyr::filter(!is.na(SYMBOL), SYMBOL != "") %>%
  dplyr::distinct(PROBEID, SYMBOL, .keep_all = TRUE)

pct_mapped <- round(100 * length(unique(map_symbol$PROBEID)) / length(probe_ids), 1)
cat("Transcript clusters mapped to a gene symbol:", length(unique(map_symbol$PROBEID)),
    "/", length(probe_ids), "(", pct_mapped, "%)\n")

if (pct_mapped < 30) {
  ## Fallback: retry without the ".hg.1" suffix, in case the installed
  ## package version keys PROBEID without it.
  message("Low mapping rate with full PROBEID -- retrying without '.hg.1' suffix...")
  probe_ids_alt <- sub("\\.hg\\.1$", "", probe_ids)
  map_symbol_alt <- AnnotationDbi::select(
    hta20transcriptcluster.db, keys = probe_ids_alt, keytype = "PROBEID", columns = "SYMBOL"
  ) %>% as.data.frame(stringsAsFactors = FALSE) %>% dplyr::filter(!is.na(SYMBOL), SYMBOL != "")
  if (nrow(map_symbol_alt) > nrow(map_symbol)) {
    id_lookup <- setNames(probe_ids, probe_ids_alt)
    map_symbol_alt$PROBEID <- unname(id_lookup[map_symbol_alt$PROBEID])
    map_symbol <- map_symbol_alt %>% dplyr::distinct(PROBEID, SYMBOL, .keep_all = TRUE)
    cat("Improved mapping using suffix-stripped keys:", length(unique(map_symbol$PROBEID)),
        "/", length(probe_ids), "\n")
  }
}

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

cat("Transcript clusters with a usable ENSG mapping:", length(unique(probe_to_ensg$PROBEID)),
    "/", nrow(expr_probe), "\n")

## Collapse to gene level: mean of transcript-cluster log2 intensities per
## ENSG (values are already RMA log2, so averaging in log space is standard --
## this replaces the sepsis pipeline's rowsum-of-raw-counts step, which
## summed instead of averaged because that pipeline worked on raw counts).
sum_mat <- rowsum(expr_probe[probe_to_ensg$PROBEID, , drop = FALSE],
                   group = probe_to_ensg$ENSEMBL, reorder = FALSE, na.rm = TRUE)
n_per_gene <- as.numeric(table(probe_to_ensg$ENSEMBL)[rownames(sum_mat)])
expr_full <- sum_mat / n_per_gene
rownames(expr_full) <- rownames(sum_mat)

cat("Final gene-level expression matrix:", nrow(expr_full), "genes x", ncol(expr_full), "samples\n")

## 6. Load TAO metabolic gene modules --------------------------------------------
## Same sheet (Tabelle9) used for the sepsis pipeline, so module definitions
## and Gap-metric formulas match exactly across TAO analyses.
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

## 7. Load CD4+ subtype classifier ---------------------------------------------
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

## 8. Remove CD4 classifier genes from TAO before tau scoring -------------------
## Avoids circularity between immune subtype assignment and metabolic scoring
## (Tabelle9's own IL4_Th2 / TH17 pathway modules overlap with the T_CD4_2
## lineage classifier genes, e.g. IL4/IL13).
cd4_classifier_ensg <- unique(cd4_classifier$ENSG)

gene_tao_tau <- gene_tao %>%
  dplyr::filter(!(ENSG %in% cd4_classifier_ensg))

cat("TAO genes before CD4 exclusion:", nrow(gene_tao), "\n")
cat("TAO genes after CD4 exclusion:", nrow(gene_tao_tau), "\n")
cat("Excluded overlapping classifier genes:", nrow(gene_tao) - nrow(gene_tao_tau), "\n")

## 9. Build TAO module scores --------------------------------------------------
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

## 10. Add LDHA as single-gene Warburg-associated variable ----------------------
ldha_row <- gene_tao %>%
  dplyr::filter(toupper(GeneSymbol) == "LDHA") %>%
  dplyr::select(ENSG, GeneSymbol, Modules)

if (nrow(ldha_row) == 0) stop("LDHA was not found in Gene_TAO.xlsx / Tabelle9.")

ldha_ensg <- intersect(ldha_row$ENSG, rownames(expr_full))
if (length(ldha_ensg) == 0) stop("LDHA is present in Gene_TAO.xlsx but absent after mapping.")

scores_df$LDHA <- score_single_gene(expr_full, ldha_ensg[1])
cat("LDHA added using ENSG:", ldha_ensg[1], "\n")

## 11. Tau-index calculation ----------------------------------------------------
tau_module_names <- intersect(tau_module_names, colnames(scores_df))
module_mat <- as.matrix(scores_df[, tau_module_names, drop = FALSE])

tau_weights <- setNames(rep(1, length(tau_module_names)), tau_module_names)
tau_raw <- as.numeric(module_mat %*% tau_weights[tau_module_names])
tau_z <- as.numeric(scale(tau_raw))

scores_df$tau_raw <- tau_raw
scores_df$tau_z <- tau_z

## 12. CD4 subtype scoring ------------------------------------------------------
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



## 12b. TAO–AIPA architecture ---------------------------------------------------
## Adaptive Immune Polarization Axis (AIPA):
##   positive values = TH2/TH17-polarized inflammatory arm
##   negative values = TH1/Tfh/FOXP3-Treg/Tr1-like regulatory-opposing arm
##
## We retain both component arms and the net axis so that the biology is not
## reduced to a single contrast. All component subtype scores are already
## standardized across the full cohort in Section 12.

required_aipa_subtypes <- c("TH1", "TH2", "TH17", "Tfh", "FOXP3 Treg", "Tr1-like")
missing_aipa_subtypes <- setdiff(required_aipa_subtypes, names(cd4_safe))
if (length(missing_aipa_subtypes) > 0L) {
  stop("Cannot calculate AIPA. Missing CD4 subtype(s): ", paste(missing_aipa_subtypes, collapse = ", "))
}

aipa_cols <- setNames(paste0(unname(cd4_safe[required_aipa_subtypes]), "_z"), required_aipa_subtypes)

scores_df <- scores_df %>%
  dplyr::mutate(
    AIPA_Inflammatory_Arm = rowMeans(
      dplyr::select(., dplyr::all_of(aipa_cols[c("TH2", "TH17")])),
      na.rm = TRUE
    ),
    AIPA_Regulatory_Arm = rowMeans(
      dplyr::select(., dplyr::all_of(aipa_cols[c("TH1", "Tfh", "FOXP3 Treg", "Tr1-like")])),
      na.rm = TRUE
    ),
    AIPA_raw = AIPA_Inflammatory_Arm - AIPA_Regulatory_Arm,
    AIPA_z = as.numeric(scale(AIPA_raw)),
    AIPA_Pole = dplyr::case_when(
      AIPA_z >=  0.50 ~ "TH2_TH17_polarized",
      AIPA_z <= -0.50 ~ "TH1_Regulatory_polarized",
      TRUE ~ "Intermediate"
    ),
    TH2_TH17_balance = .data[[aipa_cols[["TH2"]]]] - .data[[aipa_cols[["TH17"]]]],
    Regulatory_balance = rowMeans(
      dplyr::select(., dplyr::all_of(aipa_cols[c("FOXP3 Treg", "Tr1-like")])),
      na.rm = TRUE
    ) - rowMeans(
      dplyr::select(., dplyr::all_of(aipa_cols[c("TH1", "Tfh")])),
      na.rm = TRUE
    )
  )

cat("\nAIPA architecture summary (full cohort):\n")
print(summary(scores_df$AIPA_z))
print(table(scores_df$AIPA_Pole, useNA = "ifany"))


## 13. Dominant allergy-tier CD4 phenotype assignment ---------------------------
## Controls (Healthy) remain the reference category. Each allergy tier is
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

disease_groups <- c("Asthma_only", "Dermatitis_only", "Rhinitis_only", "Multimorbid")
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

## 14. Full ENSG annotation -----------------------------------------------------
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

## 15. Gene-level comparison function --------------------------------------------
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

## 16. Module-level comparison function ------------------------------------------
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

## 17. Control vs allergy-tier/CD4-subtype gene/module comparisons --------------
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

## 18. Sample-level table -------------------------------------------------------
sample_tau <- final_df %>%
  dplyr::select(
    Sample, Group, Age, Sex, Allergy, Asthma, Dermatitis, Rhinitis, NDiseases,
    title, ImmuneState,
    dplyr::all_of(paste0(unname(cd4_safe), "_raw")),
    dplyr::all_of(paste0(unname(cd4_safe), "_z")),
    AIPA_Inflammatory_Arm, AIPA_Regulatory_Arm, AIPA_raw, AIPA_z,
    AIPA_Pole, TH2_TH17_balance, Regulatory_balance,
    Subtype_margin,
    dplyr::all_of(tau_module_names),
    LDHA,
    tau_raw, tau_z
  )

dir.create("TAO_Results", showWarnings = FALSE)
dir.create("TAO_Figures", showWarnings = FALSE)

writexl::write_xlsx(
  c(mod_results, gene_results, list(Sample_TauAxis = sample_tau)),
  "TAO_Results/GSE141631_Allergy_TH2_CD4Subtype_Comparisons.xlsx"
)

## 19. ROC/AUC analysis (dominant-phenotype comparisons) -------------------------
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

## 19b. TH2 hypothesis -- direct AUC (TH2_z, Allergic vs Healthy) ---------------
## NEW vs the sepsis script: this tests the primary hypothesis (TH2_z
## distinguishing any allergic disease from healthy) directly and with full
## sample power, independent of whether TH2 "won" the dominant-subtype vote.
if ("TH2" %in% cd4_subtypes) {
  th2_z_col <- paste0(cd4_safe[["TH2"]], "_z")
  th2_auc_df <- scores_df %>%
    dplyr::mutate(AllergyState = ifelse(Group == "Control", "Control", "Allergic")) %>%
    dplyr::filter(!is.na(.data[[th2_z_col]]))
  roc_th2 <- pROC::roc(ifelse(th2_auc_df$AllergyState == "Allergic", 1, 0),
                        th2_auc_df[[th2_z_col]], quiet = TRUE)
  cat("\nTH2_z AUC, Allergic (any) vs Healthy:", round(as.numeric(pROC::auc(roc_th2)), 3),
      " [", paste(round(as.numeric(pROC::ci.auc(roc_th2))[c(1,3)], 3), collapse = "-"), "]\n")
} else {
  warning("TH2 subtype not found in cd4_subtypes -- check T_CD4_2.xlsx.")
}

## 20. CECR, MECR, Warburg, CID, MIS and Gap metrics -----------------------------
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



## 20b. TAO–AIPA coupling metrics ------------------------------------------------
## These variables explicitly connect adaptive immune polarization to the TAO
## metabolic state. Positive concordance means the inflammatory AIPA arm rises
## together with tau/metabolic stress; negative values indicate discordance.

analysis_df <- analysis_df %>%
  dplyr::mutate(
    TAO_AIPA_Coupling = tau_z * AIPA_z,
    TAO_AIPA_Mean = (tau_z + AIPA_z) / 2,
    TAO_AIPA_Divergence = tau_z - AIPA_z,
    TAO_AIPA_Quadrant = dplyr::case_when(
      tau_z >= 0 & AIPA_z >= 0 ~ "High_TAO__TH2_TH17",
      tau_z <  0 & AIPA_z >= 0 ~ "Low_TAO__TH2_TH17",
      tau_z >= 0 & AIPA_z <  0 ~ "High_TAO__TH1_Regulatory",
      TRUE                     ~ "Low_TAO__TH1_Regulatory"
    )
  )

cat("\nTAO–AIPA quadrant distribution:\n")
print(table(analysis_df$TAO_AIPA_Quadrant, useNA = "ifany"))


## 21. Correlation analyses -----------------------------------------------------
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
  data.frame(Analysis = "ALLERGY_tau_z_vs_CECR", N = cor_tau_cecr_disease$n, Rho = cor_tau_cecr_disease$estimate, P_value = cor_tau_cecr_disease$p.value),
  data.frame(Analysis = "ALLERGY_tau_z_vs_MECR", N = cor_tau_mecr_disease$n, Rho = cor_tau_mecr_disease$estimate, P_value = cor_tau_mecr_disease$p.value),
  data.frame(Analysis = "ALLERGY_tau_z_vs_Warburg_Index", N = cor_tau_warburg_disease$n, Rho = cor_tau_warburg_disease$estimate, P_value = cor_tau_warburg_disease$p.value),
  data.frame(Analysis = "ALLERGY_CID_vs_CECR", N = cor_cid_cecr_disease$n, Rho = cor_cid_cecr_disease$estimate, P_value = cor_cid_cecr_disease$p.value),
  data.frame(Analysis = "ALLERGY_CID_vs_Warburg_Index", N = cor_cid_warburg_disease$n, Rho = cor_cid_warburg_disease$estimate, P_value = cor_cid_warburg_disease$p.value),
  data.frame(Analysis = "ALLERGY_MIS_vs_tau_z", N = cor_mis_tau_disease$n, Rho = cor_mis_tau_disease$estimate, P_value = cor_mis_tau_disease$p.value),
  data.frame(Analysis = "ALLERGY_Cytosolic_Gap_vs_tau_z", N = cor_gap_tau_disease$n, Rho = cor_gap_tau_disease$estimate, P_value = cor_gap_tau_disease$p.value),
  data.frame(Analysis = "ALLERGY_Warburg_Gap_vs_tau_z", N = cor_wgap_tau_disease$n, Rho = cor_wgap_tau_disease$estimate, P_value = cor_wgap_tau_disease$p.value)
)



## 21b. AIPA and TAO–AIPA statistical architecture -------------------------------
cor_aipa_tau_all      <- safe_cor_test(analysis_df, "AIPA_z", "tau_z")
cor_aipa_cecr_all     <- safe_cor_test(analysis_df, "AIPA_z", "CECR")
cor_aipa_mecr_all     <- safe_cor_test(analysis_df, "AIPA_z", "MECR")
cor_aipa_warburg_all  <- safe_cor_test(analysis_df, "AIPA_z", "Warburg_Index")
cor_aipa_cid_all      <- safe_cor_test(analysis_df, "AIPA_z", "CID")
cor_aipa_mis_all      <- safe_cor_test(analysis_df, "AIPA_z", "MIS")
cor_aipa_cgap_all     <- safe_cor_test(analysis_df, "AIPA_z", "Cytosolic_Gap")
cor_aipa_wgap_all     <- safe_cor_test(analysis_df, "AIPA_z", "Warburg_Gap")
cor_aipa_ggap_all     <- safe_cor_test(analysis_df, "AIPA_z", "Global_Gap")

cor_aipa_tau_disease     <- safe_cor_test(analysis_disease, "AIPA_z", "tau_z")
cor_aipa_warburg_disease <- safe_cor_test(analysis_disease, "AIPA_z", "Warburg_Index")
cor_aipa_cid_disease     <- safe_cor_test(analysis_disease, "AIPA_z", "CID")
cor_aipa_mis_disease     <- safe_cor_test(analysis_disease, "AIPA_z", "MIS")
cor_aipa_ggap_disease    <- safe_cor_test(analysis_disease, "AIPA_z", "Global_Gap")

corr_table <- dplyr::bind_rows(
  corr_table,
  data.frame(Analysis="ALL_AIPA_z_vs_tau_z", N=cor_aipa_tau_all$n, Rho=cor_aipa_tau_all$estimate, P_value=cor_aipa_tau_all$p.value),
  data.frame(Analysis="ALL_AIPA_z_vs_CECR", N=cor_aipa_cecr_all$n, Rho=cor_aipa_cecr_all$estimate, P_value=cor_aipa_cecr_all$p.value),
  data.frame(Analysis="ALL_AIPA_z_vs_MECR", N=cor_aipa_mecr_all$n, Rho=cor_aipa_mecr_all$estimate, P_value=cor_aipa_mecr_all$p.value),
  data.frame(Analysis="ALL_AIPA_z_vs_Warburg_Index", N=cor_aipa_warburg_all$n, Rho=cor_aipa_warburg_all$estimate, P_value=cor_aipa_warburg_all$p.value),
  data.frame(Analysis="ALL_AIPA_z_vs_CID", N=cor_aipa_cid_all$n, Rho=cor_aipa_cid_all$estimate, P_value=cor_aipa_cid_all$p.value),
  data.frame(Analysis="ALL_AIPA_z_vs_MIS", N=cor_aipa_mis_all$n, Rho=cor_aipa_mis_all$estimate, P_value=cor_aipa_mis_all$p.value),
  data.frame(Analysis="ALL_AIPA_z_vs_Cytosolic_Gap", N=cor_aipa_cgap_all$n, Rho=cor_aipa_cgap_all$estimate, P_value=cor_aipa_cgap_all$p.value),
  data.frame(Analysis="ALL_AIPA_z_vs_Warburg_Gap", N=cor_aipa_wgap_all$n, Rho=cor_aipa_wgap_all$estimate, P_value=cor_aipa_wgap_all$p.value),
  data.frame(Analysis="ALL_AIPA_z_vs_Global_Gap", N=cor_aipa_ggap_all$n, Rho=cor_aipa_ggap_all$estimate, P_value=cor_aipa_ggap_all$p.value),
  data.frame(Analysis="ALLERGY_AIPA_z_vs_tau_z", N=cor_aipa_tau_disease$n, Rho=cor_aipa_tau_disease$estimate, P_value=cor_aipa_tau_disease$p.value),
  data.frame(Analysis="ALLERGY_AIPA_z_vs_Warburg_Index", N=cor_aipa_warburg_disease$n, Rho=cor_aipa_warburg_disease$estimate, P_value=cor_aipa_warburg_disease$p.value),
  data.frame(Analysis="ALLERGY_AIPA_z_vs_CID", N=cor_aipa_cid_disease$n, Rho=cor_aipa_cid_disease$estimate, P_value=cor_aipa_cid_disease$p.value),
  data.frame(Analysis="ALLERGY_AIPA_z_vs_MIS", N=cor_aipa_mis_disease$n, Rho=cor_aipa_mis_disease$estimate, P_value=cor_aipa_mis_disease$p.value),
  data.frame(Analysis="ALLERGY_AIPA_z_vs_Global_Gap", N=cor_aipa_ggap_disease$n, Rho=cor_aipa_ggap_disease$estimate, P_value=cor_aipa_ggap_disease$p.value)
) %>%
  dplyr::mutate(P_adj_BH = p.adjust(P_value, method = "BH"))

## Full-cohort disease-group comparisons for AIPA architecture
all_group_df <- analysis_df %>%
  dplyr::mutate(ImmuneState = factor(Group, levels = c("Control", disease_groups)))

aipa_group_comp <- compare_metric_by_group(all_group_df, "AIPA_z")
aipa_inflammatory_comp <- compare_metric_by_group(all_group_df, "AIPA_Inflammatory_Arm")
aipa_regulatory_comp <- compare_metric_by_group(all_group_df, "AIPA_Regulatory_Arm")
tao_aipa_coupling_comp <- compare_metric_by_group(all_group_df, "TAO_AIPA_Coupling")
tao_aipa_divergence_comp <- compare_metric_by_group(all_group_df, "TAO_AIPA_Divergence")

## Logistic models: any allergy vs healthy, adjusted for age and sex when present
model_df <- analysis_df %>%
  dplyr::mutate(
    AnyAllergy = as.integer(Group != "Control"),
    Sex = factor(Sex)
  )

fit_logistic_safe <- function(formula, data, model_name) {
  fit <- tryCatch(glm(formula, data = data, family = binomial()), error = function(e) NULL)
  if (is.null(fit)) return(data.frame(Model=model_name, Term=NA, Estimate=NA, SE=NA, OR=NA, CI_low=NA, CI_high=NA, P_value=NA))
  sm <- summary(fit)$coefficients
  ci <- suppressMessages(suppressWarnings(confint.default(fit)))
  data.frame(
    Model = model_name,
    Term = rownames(sm),
    Estimate = sm[,1], SE = sm[,2],
    OR = exp(sm[,1]), CI_low = exp(ci[,1]), CI_high = exp(ci[,2]),
    P_value = sm[,4], row.names = NULL
  )
}

aipa_models <- dplyr::bind_rows(
  fit_logistic_safe(AnyAllergy ~ AIPA_z, model_df, "AnyAllergy_AIPA_unadjusted"),
  fit_logistic_safe(AnyAllergy ~ AIPA_z + Age + Sex, model_df, "AnyAllergy_AIPA_adjusted"),
  fit_logistic_safe(AnyAllergy ~ tau_z + AIPA_z + Age + Sex, model_df, "AnyAllergy_TAO_AIPA_adjusted"),
  fit_logistic_safe(AnyAllergy ~ TAO_AIPA_Coupling + Age + Sex, model_df, "AnyAllergy_Coupling_adjusted")
) %>%
  dplyr::mutate(P_adj_BH = p.adjust(P_value, method = "BH"))

## Direct ROC/AUC for AIPA and combined TAO+AIPA score
roc_aipa <- pROC::roc(model_df$AnyAllergy, model_df$AIPA_z, quiet = TRUE)
roc_tao_aipa <- pROC::roc(model_df$AnyAllergy, model_df$TAO_AIPA_Mean, quiet = TRUE)

aipa_auc_table <- dplyr::bind_rows(
  data.frame(Predictor="AIPA_z", AUC=as.numeric(pROC::auc(roc_aipa)),
             CI_low=as.numeric(pROC::ci.auc(roc_aipa)[1]),
             CI_mid=as.numeric(pROC::ci.auc(roc_aipa)[2]),
             CI_high=as.numeric(pROC::ci.auc(roc_aipa)[3])),
  data.frame(Predictor="TAO_AIPA_Mean", AUC=as.numeric(pROC::auc(roc_tao_aipa)),
             CI_low=as.numeric(pROC::ci.auc(roc_tao_aipa)[1]),
             CI_mid=as.numeric(pROC::ci.auc(roc_tao_aipa)[2]),
             CI_high=as.numeric(pROC::ci.auc(roc_tao_aipa)[3]))
)


## 22. Group comparisons and summaries ------------------------------------------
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

## 23. TH2-dominance hypothesis summary (NEW) ------------------------------------
## Direct, full-power test of the stated hypothesis: does TH2 dominate the
## other five CD4 programs in allergic children, and does it scale with
## disease category / multimorbidity? Uses Group (all 201 samples, no
## dominant-phenotype exclusions) rather than the ImmuneState subset above.

group_all_df <- scores_df %>% dplyr::mutate(ImmuneState = Group)
group_all_df$ImmuneState <- factor(group_all_df$ImmuneState,
                                    levels = c("Control", disease_groups))

th2_group_comp <- lapply(cd4_subtypes, function(st) {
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

cat("\n================ TH2 DOMINANCE HYPOTHESIS -- SUMMARY ================\n")
cat("Mean CD4 subtype z-scores by allergy group (full N=201, no exclusions):\n")
print(as.data.frame(subtype_mean_by_group))

dominant_by_group <- subtype_mean_by_group %>%
  dplyr::rowwise() %>%
  dplyr::mutate(
    Dominant_subtype = cd4_subtypes[which.max(dplyr::c_across(dplyr::all_of(paste0(unname(cd4_safe), "_z"))))]
  ) %>%
  dplyr::ungroup() %>%
  dplyr::select(Group, n, Dominant_subtype)

cat("\nHighest-mean-z subtype per group:\n")
print(as.data.frame(dominant_by_group))

cat("\nControl vs each allergy group, TH2_z only (Wilcoxon + Cliff's delta):\n")
print(th2_group_comp %>% dplyr::filter(Subtype == "TH2", Group1 == "Control" | Group2 == "Control"))

cat("\nDominant-CD4-phenotype assignment counts within each allergy tier\n")
cat("(i.e. which subtype actually WON the per-sample competition; NA = ambiguous/non-positive, excluded):\n")
for (dg in disease_groups) {
  tab <- table(sub("^.*_", "", as.character(scores_df$ImmuneState[scores_df$Group == dg])), useNA = "ifany")
  cat("\n", dg, ":\n", sep = "")
  print(tab)
}
cat("=======================================================================\n\n")

## 24. Figures -----------------------------------------------------------------
p_density <- ggplot(sample_tau, aes(x = tau_z, color = ImmuneState, fill = ImmuneState)) +
  geom_density(alpha = 0.25, linewidth = 1.2, na.rm = TRUE) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.8) +
  labs(title = "Tau-axis density by immune state", x = "tau_z", y = "Density") +
  theme_minimal(base_size = 16) +
  theme(legend.position = "top", plot.title = element_text(face = "bold"))

th2_z_col <- paste0(cd4_safe[["TH2"]], "_z")
p_th2_by_group <- ggplot(group_all_df, aes(x = Group, y = .data[[th2_z_col]], fill = Group)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA, na.rm = TRUE) +
  geom_jitter(width = 0.12, alpha = 0.6, size = 1.8, na.rm = TRUE) +
  labs(title = "TH2 module z-score by allergy group (full cohort)", x = "", y = "TH2_z") +
  theme_minimal(base_size = 15) +
  theme(plot.title = element_text(face = "bold"), legend.position = "none",
        axis.text.x = element_text(angle = 20, hjust = 1))

subtype_long <- group_all_df %>%
  tidyr::pivot_longer(cols = dplyr::all_of(paste0(unname(cd4_safe), "_z")),
                       names_to = "Subtype_col", values_to = "z") %>%
  dplyr::mutate(Subtype = cd4_subtypes[match(Subtype_col, paste0(unname(cd4_safe), "_z"))])

p_subtype_profile <- ggplot(subtype_long, aes(x = Subtype, y = z, fill = Subtype)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA, na.rm = TRUE) +
  facet_wrap(~ Group) +
  labs(title = "CD4 subtype z-score profile by allergy group", x = "", y = "z-score") +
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

ggsave("TAO_Figures/TauAxis_Density_by_ImmuneState.png", p_density, width = 8, height = 6, dpi = 300)
ggsave("TAO_Figures/TH2z_by_AllergyGroup.png", p_th2_by_group, width = 7, height = 6, dpi = 300)
ggsave("TAO_Figures/CD4Subtype_Profile_by_AllergyGroup.png", p_subtype_profile, width = 10, height = 8, dpi = 300)
ggsave("TAO_Figures/Global_Gap_by_ImmuneState.png", p_global_gap, width = 8, height = 6, dpi = 300)



## 24b. TAO–AIPA architecture figures -------------------------------------------
p_aipa_by_group <- ggplot(all_group_df, aes(x = Group, y = AIPA_z, fill = Group)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA, na.rm = TRUE) +
  geom_jitter(width = 0.12, alpha = 0.55, size = 1.7, na.rm = TRUE) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(title = "Adaptive Immune Polarization Axis by allergy group",
       subtitle = "Positive: TH2/TH17 arm | Negative: TH1/Tfh/Treg/Tr1-like arm",
       x = "", y = "AIPA z-score") +
  theme_minimal(base_size = 15) +
  theme(plot.title = element_text(face = "bold"), legend.position = "none",
        axis.text.x = element_text(angle = 20, hjust = 1))

p_tao_aipa <- ggplot(analysis_df, aes(x = AIPA_z, y = tau_z, shape = Group)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_point(alpha = 0.75, size = 2.5) +
  geom_smooth(method = "lm", se = TRUE, linewidth = 0.9) +
  labs(title = "TAO–AIPA architecture",
       subtitle = "Immune polarization versus immunometabolic tau-axis state",
       x = "AIPA z-score", y = "tau z-score") +
  theme_minimal(base_size = 15) +
  theme(plot.title = element_text(face = "bold"), legend.position = "top")

p_tao_aipa_quadrant <- ggplot(analysis_df, aes(x = AIPA_z, y = tau_z, label = Sample)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_point(aes(shape = TAO_AIPA_Quadrant), alpha = 0.8, size = 2.6) +
  labs(title = "TAO–AIPA four-state landscape", x = "AIPA z-score", y = "tau z-score") +
  theme_minimal(base_size = 15) +
  theme(plot.title = element_text(face = "bold"), legend.position = "top")

ggsave("TAO_Figures/AIPA_by_AllergyGroup.png", p_aipa_by_group, width = 8, height = 6, dpi = 300)
ggsave("TAO_Figures/TAO_AIPA_Architecture.png", p_tao_aipa, width = 8, height = 6.5, dpi = 300)
ggsave("TAO_Figures/TAO_AIPA_FourState_Landscape.png", p_tao_aipa_quadrant, width = 8, height = 6.5, dpi = 300)


## 25. Export final workbook -----------------------------------------------------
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
  TH2_Subtype_GroupComp = th2_group_comp,
  SubtypeMean_byGroup = as.data.frame(subtype_mean_by_group),
  Dominant_bySubtype_byGroup = as.data.frame(dominant_by_group),
  AIPA_GroupComp = aipa_group_comp,
  AIPA_Inflammatory_Comp = aipa_inflammatory_comp,
  AIPA_Regulatory_Comp = aipa_regulatory_comp,
  TAO_AIPA_Coupling_Comp = tao_aipa_coupling_comp,
  TAO_AIPA_Divergence_Comp = tao_aipa_divergence_comp,
  TAO_AIPA_LogisticModels = aipa_models,
  TAO_AIPA_AUC = aipa_auc_table
)

writexl::write_xlsx(
  energy_excel,
  "TAO_Results/GSE141631_Allergy_CECR_MECR_Warburg_TAO_CD4_CID_MIS_GAP_Analysis.xlsx"
)

cat("\nPipeline complete. Outputs written to TAO_Results/ and TAO_Figures/\n")
