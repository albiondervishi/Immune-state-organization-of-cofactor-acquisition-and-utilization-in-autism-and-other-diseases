################################################################################
## GSE185263 Sepsis whole-blood RNA-seq immunometabolic analysis pipeline
##
## Cohort:
##   Healthy controls: n = 44
##   Low-SOFA:         SOFA < 4, n = 234
##   Medium-SOFA:      SOFA 4-7, n = 60
##   Severe-SOFA:      SOFA > 7, n = 51
##   Final expected cohort: 389 adults (3 sepsis samples excluded for missing SOFA)
##
## Expression processing:
##   Raw RNA-seq counts -> edgeR filtering -> TMM normalization -> log2 CPM
##   Ensembl identifiers are cleaned and version suffixes removed.
################################################################################
setwd("~/Desktop/TAO/Sepsis ")
## 0. Setup ---------------------------------------------------------------------
rm(list = ls())
options(stringsAsFactors = FALSE)
setwd("~/Desktop/TAO/Sepsis ")

## 1. Libraries -----------------------------------------------------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(readxl)
  library(GEOquery)
  library(Biobase)
  library(edgeR)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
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
  x <- gsub('"', '', x, fixed = TRUE)
  x <- sub("\\.[0-9]+$", "", x)       # remove Ensembl version suffix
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
extract_characteristic <- function(pdat, pattern) {
  characteristic_cols <- grep("^characteristics_ch1", colnames(pdat), value = TRUE)
  if (length(characteristic_cols) == 0L) stop("No characteristics_ch1 fields found in GEO metadata.")
  apply(pdat[, characteristic_cols, drop = FALSE], 1, function(z) {
    hit <- z[grepl(pattern, z, ignore.case = TRUE)]
    if (length(hit) == 0L) return(NA_character_)
    sub("^[^:]+:\\s*", "", as.character(hit[1]))
  })
}

## 3. Load GEO metadata and construct SOFA phenotype ----------------------------
series_file <- "GSE185263_series_matrix.txt"
if (!file.exists(series_file) && file.exists(paste0(series_file, ".gz"))) series_file <- paste0(series_file, ".gz")
if (!file.exists(series_file)) stop("GSE185263 Series Matrix not found in: ", getwd())

eset <- GEOquery::getGEO(filename = series_file)
pheno_raw <- Biobase::pData(eset)
if (!"geo_accession" %in% colnames(pheno_raw)) pheno_raw$geo_accession <- rownames(pheno_raw)

pheno <- data.frame(
  GSM = trimws(as.character(pheno_raw$geo_accession)),
  title = trimws(as.character(pheno_raw$title)),
  Disease = tolower(extract_characteristic(pheno_raw, "^disease state:")),
  Age = suppressWarnings(as.numeric(extract_characteristic(pheno_raw, "^age:"))),
  Sex = toupper(extract_characteristic(pheno_raw, "^sex:")),
  Collection_location = extract_characteristic(pheno_raw, "^collection location:"),
  Collection_site = extract_characteristic(pheno_raw, "^collection site:"),
  SOFA_24h = suppressWarnings(as.numeric(extract_characteristic(pheno_raw, "^sofa 24h post admisssion:"))),
  Mortality = extract_characteristic(pheno_raw, "^in hospital mortality:"),
  stringsAsFactors = FALSE
) %>%
  dplyr::mutate(
    Disease = dplyr::case_when(
      grepl("healthy|control", Disease, ignore.case = TRUE) ~ "Healthy",
      grepl("sepsis", Disease, ignore.case = TRUE) ~ "Sepsis",
      TRUE ~ NA_character_
    ),
    Sex = dplyr::case_when(Sex %in% c("M", "MALE") ~ "Male",
                           Sex %in% c("F", "FEMALE") ~ "Female",
                           TRUE ~ NA_character_),
    Group = dplyr::case_when(
      Disease == "Healthy" ~ "Control",
      Disease == "Sepsis" & !is.na(SOFA_24h) & SOFA_24h < 4 ~ "Low_SOFA",
      Disease == "Sepsis" & !is.na(SOFA_24h) & SOFA_24h >= 4 & SOFA_24h <= 7 ~ "Medium_SOFA",
      Disease == "Sepsis" & !is.na(SOFA_24h) & SOFA_24h > 7 ~ "Severe_SOFA",
      TRUE ~ NA_character_
    )
  ) %>%
  dplyr::filter(!is.na(Age), Age >= 18, !is.na(Group), GSM != "", title != "")

pheno$Group <- factor(pheno$Group, levels = c("Control", "Low_SOFA", "Medium_SOFA", "Severe_SOFA"))

cat("\nSOFA phenotype table:\n")
print(table(pheno$Group, useNA = "ifany"))
cat("Final adults:", nrow(pheno), "\n")

expected_n <- c(Control=44L, Low_SOFA=234L, Medium_SOFA=60L, Severe_SOFA=51L)
observed_n <- table(pheno$Group)
if (!all(as.integer(observed_n[names(expected_n)]) == expected_n)) {
  warning("Observed SOFA counts differ from expected 44/234/60/51. Inspect phenotype parsing.")
}
if (nrow(pheno) != 389L) warning("Expected 389 adults after SOFA selection; observed ", nrow(pheno), ".")

## 4. Load raw RNA-seq counts ---------------------------------------------------
counts_file <- "GSE185263_raw_counts.csv.gz"
if (!file.exists(counts_file) && file.exists("GSE185263_raw_counts.csv")) counts_file <- "GSE185263_raw_counts.csv"
if (!file.exists(counts_file)) {
  counts_url <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE185nnn/GSE185263/suppl/GSE185263_raw_counts.csv.gz"
  message("Raw-count file absent; downloading from GEO...")
  try(utils::download.file(counts_url, destfile = "GSE185263_raw_counts.csv.gz", mode = "wb"), silent = TRUE)
  counts_file <- "GSE185263_raw_counts.csv.gz"
}
if (!file.exists(counts_file)) stop("Raw-count file unavailable. Place GSE185263_raw_counts.csv.gz in ", getwd())

counts_df <- utils::read.csv(counts_file, check.names = FALSE, stringsAsFactors = FALSE)
if (ncol(counts_df) < 2L) stop("Raw-count file has fewer than two columns.")

gene_col <- colnames(counts_df)[1]
gene_id <- clean_id(counts_df[[gene_col]])
counts_df[[gene_col]] <- NULL
counts_df[] <- lapply(counts_df, function(x) suppressWarnings(as.numeric(as.character(x))))
count_mat <- as.matrix(counts_df)
rownames(count_mat) <- gene_id

## Aggregate duplicate Ensembl IDs by summing raw counts
valid_gene <- !is.na(rownames(count_mat)) & rownames(count_mat) != ""
count_mat <- count_mat[valid_gene, , drop = FALSE]
count_mat <- rowsum(count_mat, group = rownames(count_mat), reorder = FALSE, na.rm = TRUE)

## Match count columns to either GEO titles or GSM accessions
clean_sample_name <- function(x) sub("^X(?=[0-9])", "", trimws(x), perl = TRUE)
colnames(count_mat) <- clean_sample_name(colnames(count_mat))

title_to_gsm <- setNames(pheno$GSM, pheno$title)
matched_gsm <- ifelse(colnames(count_mat) %in% pheno$GSM,
                      colnames(count_mat),
                      unname(title_to_gsm[colnames(count_mat)]))

keep_samples <- !is.na(matched_gsm) & matched_gsm %in% pheno$GSM
count_mat <- count_mat[, keep_samples, drop = FALSE]
colnames(count_mat) <- matched_gsm[keep_samples]

## Remove duplicate sample columns if any
count_mat <- count_mat[, !duplicated(colnames(count_mat)), drop = FALSE]
common <- intersect(pheno$GSM, colnames(count_mat))
pheno <- pheno %>% dplyr::filter(GSM %in% common) %>% dplyr::arrange(match(GSM, common))
count_mat <- count_mat[, pheno$GSM, drop = FALSE]
stopifnot(identical(colnames(count_mat), pheno$GSM))

cat("Aligned raw-count matrix:", nrow(count_mat), "genes x", ncol(count_mat), "samples\n")
print(table(pheno$Group))
if (ncol(count_mat) != 389L) warning("Expected 389 aligned samples; observed ", ncol(count_mat), ".")

## 5. edgeR filtering, TMM normalization and logCPM ----------------------------
group <- droplevels(pheno$Group)
dge <- edgeR::DGEList(counts = round(count_mat), group = group)
keep_gene <- edgeR::filterByExpr(dge, group = group, min.count = 10)
cat("Genes retained by filterByExpr:", sum(keep_gene), "of", length(keep_gene), "\n")
dge <- dge[keep_gene, , keep.lib.sizes = FALSE]
dge <- edgeR::calcNormFactors(dge, method = "TMM")
logcpm_full <- edgeR::cpm(dge, log = TRUE, prior.count = 1)

cat("Final TMM-logCPM matrix:", nrow(logcpm_full), "genes x", ncol(logcpm_full), "samples\n")
cat("Library sizes range:", paste(range(dge$samples$lib.size), collapse = " - "), "\n")
cat("TMM factors range:", paste(round(range(dge$samples$norm.factors), 4), collapse = " - "), "\n")

## Ensure row names are clean version-free Ensembl IDs
rownames(logcpm_full) <- clean_id(rownames(logcpm_full))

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

## 14. Dominant Sepsis CD4 phenotype assignment -------------------------------
## Controls remain the reference category. Each sepsis SOFA stratum is assigned
## a dominant CD4 subtype only when the winning subtype score is positive.
MARGIN_THRESHOLD <- 0.0  # use 0.30 for conservative sensitivity analysis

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

sofa_groups <- c("Low_SOFA", "Medium_SOFA", "Severe_SOFA")
for (sg in sofa_groups) assign_dominant_subtype(which(scores_df$Group == sg), sg)

present_immune_states <- c(
  "Control",
  unlist(lapply(sofa_groups, function(sg) {
    intersect(paste0(sg, "_", unname(cd4_safe)), unique(scores_df$ImmuneState))
  }), use.names = FALSE)
)
immune_levels <- unique(present_immune_states)
scores_df$ImmuneState <- factor(scores_df$ImmuneState, levels = immune_levels)

cat("\nImmuneState distribution; margin threshold =", MARGIN_THRESHOLD, "\n")
print(table(scores_df$ImmuneState, useNA = "ifany"))
for (sg in sofa_groups) {
  cat("Ambiguous", sg, "samples excluded:", sum(scores_df$Group == sg & is.na(scores_df$ImmuneState)), "\n")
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
  keys = unique(rownames(logcpm_full)),
  columns = "SYMBOL",
  keytype = "ENSEMBL"
) %>%
  as.data.frame(stringsAsFactors = FALSE) %>%
  dplyr::filter(!is.na(ENSEMBL), ENSEMBL != "") %>%
  dplyr::group_by(ENSEMBL) %>%
  dplyr::summarise(GeneSymbol_full = dplyr::first(na.omit(SYMBOL)), .groups = "drop") %>%
  dplyr::rename(ENSG = ENSEMBL)                      # <-- added: align column name with the rest of the pipeline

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
    cd4_classifier %>% dplyr::select(ENSG, TCD4_Subtype) %>% dplyr::distinct(ENSG, .keep_all = TRUE),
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

## 18. Control vs SOFA/CD4-subtype gene/module comparisons ----------------------

comparison_groups <- unlist(lapply(sofa_groups, function(sg) {
  paste0(sg, "_", unname(cd4_safe))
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
    make_gene_table(
      "Control",
      g,
      paste0("Control_vs_", g)
    )
  
  mod_results[[paste0(sheet_base, "_Module")]] <-
    mod_comp(
      "Control",
      g
    )
}

## Combine skipped-group information
skipped_groups_df <- if (length(skipped_groups) > 0) {
  dplyr::bind_rows(skipped_groups)
} else {
  data.frame(
    Group = character(),
    N_Control = integer(),
    N_Group = integer(),
    Reason = character()
  )
}

cat("\nCompleted valid comparisons:", length(gene_results), "\n")
cat("Skipped comparisons:", nrow(skipped_groups_df), "\n")

if (nrow(skipped_groups_df) > 0) {
  print(skipped_groups_df)
}


## 19. Sample-level table -------------------------------------------------------
sample_tau <- final_df %>%
  dplyr::select(
    Sample, Group, Age, Sex, SOFA_24h, Mortality, Collection_location, Collection_site, title, ImmuneState,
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
  "τ-Axis_Results/GSE185263_Sepsis_SOFA_CD4Subtype_Comparisons.xlsx"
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

analysis_disease <- analysis_df %>% dplyr::filter(Group %in% c("Low_SOFA", "Medium_SOFA", "Severe_SOFA"))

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
  data.frame(Analysis = "SEPSIS_tau_z_vs_CECR", N = cor_tau_cecr_disease$n, Rho = cor_tau_cecr_disease$estimate, P_value = cor_tau_cecr_disease$p.value),
  data.frame(Analysis = "SEPSIS_tau_z_vs_MECR", N = cor_tau_mecr_disease$n, Rho = cor_tau_mecr_disease$estimate, P_value = cor_tau_mecr_disease$p.value),
  data.frame(Analysis = "SEPSIS_tau_z_vs_Warburg_Index", N = cor_tau_warburg_disease$n, Rho = cor_tau_warburg_disease$estimate, P_value = cor_tau_warburg_disease$p.value),
  data.frame(Analysis = "SEPSIS_CID_vs_CECR", N = cor_cid_cecr_disease$n, Rho = cor_cid_cecr_disease$estimate, P_value = cor_cid_cecr_disease$p.value),
  data.frame(Analysis = "SEPSIS_CID_vs_Warburg_Index", N = cor_cid_warburg_disease$n, Rho = cor_cid_warburg_disease$estimate, P_value = cor_cid_warburg_disease$p.value),
  data.frame(Analysis = "SEPSIS_MIS_vs_tau_z", N = cor_mis_tau_disease$n, Rho = cor_mis_tau_disease$estimate, P_value = cor_mis_tau_disease$p.value),
  data.frame(Analysis = "SEPSIS_Cytosolic_Gap_vs_tau_z", N = cor_gap_tau_disease$n, Rho = cor_gap_tau_disease$estimate, P_value = cor_gap_tau_disease$p.value),
  data.frame(Analysis = "SEPSIS_Warburg_Gap_vs_tau_z", N = cor_wgap_tau_disease$n, Rho = cor_wgap_tau_disease$estimate, P_value = cor_wgap_tau_disease$p.value)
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


################################################################################
## AIPA extension added to the existing GSE185263 sepsis pipeline
##
## Discovery population:
##   All adult sepsis samples with complete six-program CD4 scores.
##
## Controls:
##   Healthy controls are projected into the sepsis-derived PCA space.
##
## Clinical validation:
##   AIPA is tested against continuous SOFA, SOFA severity strata, mortality,
##   tau, metabolic gaps, and TAO modules.
################################################################################

## AIPA plotting dependencies ---------------------------------------------------
for (pkg in c("patchwork", "ggrepel", "scales")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

################################################################################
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
## Primary discovery population: sepsis samples only, to prevent diagnosis from
## dominating the latent axis. Controls are projected into the sepsis-derived PCA
## space as an external reference/sensitivity analysis.


cat("\nBeginning AIPA analysis...\n")

## Collapse severity-prefixed immune-state labels into the six biological
## CD4 programs while preserving SOFA severity separately in Group.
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
      levels = c(
        "Control", "TH1", "TH2", "TH17",
        "Tfh", "FOXP3 Treg", "Tr1-like"
      )
    )
  )

cat("\nAIPA dominant-program distribution:\n")
print(table(analysis_df$AIPA_DominantProgram, useNA = "ifany"))


dir.create("Sepsis_AIPA_Results", showWarnings = FALSE, recursive = TRUE)
dir.create("Sepsis_AIPA_Figures", showWarnings = FALSE, recursive = TRUE)
dir.create("Sepsis_AIPA_Figures/Individual", showWarnings = FALSE, recursive = TRUE)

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

## 26.2 sepsis-derived PCA and projection of all samples --------------------------
sepsis_complete_idx <- which(
  analysis_df$Group != "Control" &
    stats::complete.cases(analysis_df[, aipa_z_cols, drop = FALSE])
)

if (length(sepsis_complete_idx) < 10) {
  stop("Too few complete sepsis samples for a stable six-score AIPA PCA.")
}

X_sepsis <- as.matrix(analysis_df[sepsis_complete_idx, aipa_z_cols, drop = FALSE])
colnames(X_sepsis) <- required_aipa_subtypes

## Scores are already standardized, but PCA re-centers within sepsis discovery data.
aipa_pca <- stats::prcomp(X_sepsis, center = TRUE, scale. = FALSE)

## Project every complete sample into sepsis-derived loading space.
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
  analysis_df$AIPA_PC1_raw[sepsis_complete_idx],
  analysis_df$AIPA_H[sepsis_complete_idx],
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

## Sepsis quartiles for robust end-state comparisons.
sepsis_aipa_values <- analysis_df$AIPA_PC1[analysis_df$Group != "Control"]
aipa_q <- stats::quantile(sepsis_aipa_values, probs = c(0.25, 0.75), na.rm = TRUE)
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

## 26.4 Permutation test for dominant latent component -------------------------
set.seed(18123)
N_PERM <- 1000
perm_pc1 <- replicate(N_PERM, {
  X_perm <- apply(X_sepsis, 2, sample, replace = FALSE)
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

## 26.5 Bootstrap stability of PC1 loadings ------------------------------------
set.seed(18124)
N_BOOT <- 1000
boot_loadings <- matrix(NA_real_, nrow = N_BOOT, ncol = ncol(X_sepsis),
                        dimnames = list(NULL, colnames(X_sepsis)))

for (b in seq_len(N_BOOT)) {
  idx_b <- sample(seq_len(nrow(X_sepsis)), replace = TRUE)
  p_b <- try(stats::prcomp(X_sepsis[idx_b, , drop = FALSE], center = TRUE, scale. = FALSE),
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
aipa_factor <- try(stats::factanal(X_sepsis, factors = 1, scores = "regression"), silent = TRUE)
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
  analysis_df %>% dplyr::filter(Group != "Control"),
  c("AIPA_H", "AIPA_PC1", "AIPA_Consensus"),
  setdiff(aipa_core_metrics, c("AIPA_H", "AIPA_PC1", "AIPA_Consensus")),
  "Sepsis_only"
)

aipa_corr_core <- dplyr::bind_rows(aipa_corr_core_all, aipa_corr_core_asd)

## All TAO modules against AIPA in Sepsis and all samples.
aipa_module_corr <- dplyr::bind_rows(
  make_pairwise_cor_table(
    analysis_df,
    c("AIPA_PC1"), tau_module_names,
    "All_samples"
  ),
  make_pairwise_cor_table(
    analysis_df %>% dplyr::filter(Group != "Control"),
    c("AIPA_PC1"), tau_module_names,
    "Sepsis_only"
  )
) %>%
  dplyr::arrange(Population, P_adj)

## 26.8 Continuous regression of metabolic outcomes on AIPA -------------------
fit_aipa_metric <- function(df, outcome, population_label) {
  required_cols <- c(outcome, "AIPA_PC1")
  missing_cols <- setdiff(required_cols, colnames(df))

  if (length(missing_cols) > 0L) {
    return(data.frame(
      Population = population_label,
      Outcome = outcome,
      N = 0L,
      Beta = NA_real_,
      SE = NA_real_,
      T = NA_real_,
      P_raw = NA_real_,
      R2 = NA_real_,
      stringsAsFactors = FALSE
    ))
  }

  sub <- data.frame(
    outcome_value = suppressWarnings(as.numeric(df[[outcome]])),
    AIPA_PC1 = suppressWarnings(as.numeric(df[["AIPA_PC1"]])),
    stringsAsFactors = FALSE
  )

  sub <- sub[stats::complete.cases(sub), , drop = FALSE]

  outcome_sd <- if (nrow(sub) >= 2L) stats::sd(sub$outcome_value) else NA_real_
  predictor_sd <- if (nrow(sub) >= 2L) stats::sd(sub$AIPA_PC1) else NA_real_

  if (
    nrow(sub) < 10L ||
    !is.finite(outcome_sd) || outcome_sd == 0 ||
    !is.finite(predictor_sd) || predictor_sd == 0
  ) {
    return(data.frame(
      Population = population_label,
      Outcome = outcome,
      N = nrow(sub),
      Beta = NA_real_,
      SE = NA_real_,
      T = NA_real_,
      P_raw = NA_real_,
      R2 = NA_real_,
      stringsAsFactors = FALSE
    ))
  }

  fit <- stats::lm(outcome_value ~ AIPA_PC1, data = sub)
  fit_summary <- summary(fit)
  co <- fit_summary$coefficients["AIPA_PC1", ]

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
aipa_regression_outcomes <- intersect(aipa_regression_outcomes, colnames(analysis_df))

aipa_regression_table <- dplyr::bind_rows(
  lapply(aipa_regression_outcomes, function(v)
    fit_aipa_metric(analysis_df, v, "All_samples")),
  lapply(aipa_regression_outcomes, function(v)
    fit_aipa_metric(analysis_df %>% dplyr::filter(Group != "Control"), v, "Sepsis_only"))
) %>%
  dplyr::group_by(Population) %>%
  dplyr::mutate(P_adj = p.adjust(P_raw, method = "BH")) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(Population, P_adj)

## 26.9 Sepsis quartile comparison: opposite AIPA poles --------------------------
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

  x <- sub %>% dplyr::filter(AIPA_Quartile == "Q1_TH2_TH17_pole") %>%
    dplyr::pull(dplyr::all_of(metric))
  y <- sub %>% dplyr::filter(AIPA_Quartile == "Q4_TH1_Regulatory_pole") %>%
    dplyr::pull(dplyr::all_of(metric))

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

## 26.10 Gene-level continuous AIPA association within Sepsis --------------------
## This tests whether the immunometabolic axis is supported beyond the genes used
## to define the CD4 classifier. Classifier genes are flagged for transparency.
sepsis_aipa_gene_idx <- which(analysis_df$Group != "Control" & !is.na(analysis_df$AIPA_PC1))
X_gene <- logcpm_full[, analysis_df$Sample[sepsis_aipa_gene_idx], drop = FALSE]
aipa_gene_predictor <- analysis_df$AIPA_PC1[sepsis_aipa_gene_idx]

design_aipa <- stats::model.matrix(~ aipa_gene_predictor)
fit_aipa_gene <- limma::lmFit(X_gene, design_aipa) %>% limma::eBayes()

aipa_gene_table <- limma::topTable(
  fit_aipa_gene, coef = "aipa_gene_predictor", number = Inf, sort.by = "P"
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
    Direction = ifelse(AIPA_Beta >= 0,
                       "TH1/Tfh/Treg/Tr1 pole",
                       "TH2/TH17 pole")
  ) %>%
  dplyr::select(
    ENSG, GeneSymbol, Modules, Enzyme, Category, TCD4_Subtype,
    Is_CD4_Classifier_Gene, Is_TAO_Gene, Direction,
    AIPA_Beta, Mean_Expression, T_value, P_raw, P_adj, B_statistic
  )

## Non-classifier sensitivity table avoids tautological interpretation.
aipa_gene_nonclassifier <- aipa_gene_table %>%
  dplyr::filter(!Is_CD4_Classifier_Gene)

## 26.11 Subtype-level AIPA summary --------------------------------------------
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


## 26.11.1 Clinical association with SOFA severity and mortality ----------------

sepsis_clinical_aipa <- analysis_df %>%
  dplyr::filter(Group != "Control", !is.na(AIPA_PC1)) %>%
  dplyr::mutate(
    SOFA_Severity_Ordinal = dplyr::case_when(
      Group == "Low_SOFA" ~ 1,
      Group == "Medium_SOFA" ~ 2,
      Group == "Severe_SOFA" ~ 3,
      TRUE ~ NA_real_
    ),
    Mortality_binary = dplyr::case_when(
      grepl("yes|dead|died|1", as.character(Mortality), ignore.case = TRUE) ~ 1,
      grepl("no|alive|surviv|0", as.character(Mortality), ignore.case = TRUE) ~ 0,
      TRUE ~ NA_real_
    )
  )

cor_aipa_sofa_continuous <- safe_cor_test(
  sepsis_clinical_aipa,
  "AIPA_PC1",
  "SOFA_24h"
)

cor_aipa_sofa_ordinal <- safe_cor_test(
  sepsis_clinical_aipa,
  "AIPA_PC1",
  "SOFA_Severity_Ordinal"
)

aipa_severity_summary <- sepsis_clinical_aipa %>%
  dplyr::group_by(Group) %>%
  dplyr::summarise(
    N = dplyr::n(),
    AIPA_mean = mean(AIPA_PC1, na.rm = TRUE),
    AIPA_sd = stats::sd(AIPA_PC1, na.rm = TRUE),
    AIPA_median = stats::median(AIPA_PC1, na.rm = TRUE),
    AIPA_IQR = stats::IQR(AIPA_PC1, na.rm = TRUE),
    .groups = "drop"
  )

aipa_mortality_model <- NULL
aipa_mortality_table <- data.frame()

mortality_complete <- sepsis_clinical_aipa %>%
  dplyr::filter(
    !is.na(Mortality_binary),
    !is.na(AIPA_PC1),
    !is.na(SOFA_24h)
  )

if (nrow(mortality_complete) >= 20L &&
    length(unique(mortality_complete$Mortality_binary)) == 2L) {

  aipa_mortality_model <- stats::glm(
    Mortality_binary ~ AIPA_PC1 + SOFA_24h + Age + Sex,
    data = mortality_complete,
    family = stats::binomial()
  )

  mortality_coef <- summary(aipa_mortality_model)$coefficients

  aipa_mortality_table <- data.frame(
    Term = rownames(mortality_coef),
    Beta = mortality_coef[, "Estimate"],
    SE = mortality_coef[, "Std. Error"],
    Z = mortality_coef[, "z value"],
    P_value = mortality_coef[, "Pr(>|z|)"],
    OR = exp(mortality_coef[, "Estimate"]),
    CI_low = exp(mortality_coef[, "Estimate"] - 1.96 * mortality_coef[, "Std. Error"]),
    CI_high = exp(mortality_coef[, "Estimate"] + 1.96 * mortality_coef[, "Std. Error"]),
    row.names = NULL,
    stringsAsFactors = FALSE
  )
}

aipa_clinical_correlations <- data.frame(
  Analysis = c(
    "AIPA_vs_SOFA_24h",
    "AIPA_vs_SOFA_severity_ordinal"
  ),
  N = c(
    cor_aipa_sofa_continuous$n,
    cor_aipa_sofa_ordinal$n
  ),
  Rho = c(
    cor_aipa_sofa_continuous$estimate,
    cor_aipa_sofa_ordinal$estimate
  ),
  P_value = c(
    cor_aipa_sofa_continuous$p.value,
    cor_aipa_sofa_ordinal$p.value
  ),
  stringsAsFactors = FALSE
)

## 26.12 Figures
## ---------------------------------------------------------------
  ################################################################################
## 26.12 Figures
################################################################################

## Confirm that all required upstream objects exist
required_scree_objects <- c(
  "aipa_eigen_table",
  "aipa_permutation_summary",
  "aipa_pc1_perm_p"
)

missing_scree_objects <- required_scree_objects[
  !vapply(
    required_scree_objects,
    exists,
    logical(1),
    inherits = TRUE
  )
]

if (length(missing_scree_objects) > 0L) {
  stop(
    "Missing objects required for the AIPA scree plot: ",
    paste(missing_scree_objects, collapse = ", "),
    ". Rerun the preceding AIPA PCA and permutation sections."
  )
}

## Validate the required columns
required_eigen_columns <- c(
  "Component",
  "Variance_Explained"
)

missing_eigen_columns <- setdiff(
  required_eigen_columns,
  colnames(aipa_eigen_table)
)

if (length(missing_eigen_columns) > 0L) {
  stop(
    "Missing columns in aipa_eigen_table: ",
    paste(missing_eigen_columns, collapse = ", ")
  )
}

if (!"Null_95pct" %in% colnames(aipa_permutation_summary)) {
  stop(
    "Column 'Null_95pct' is missing from aipa_permutation_summary."
  )
}

## Figure A: scree plot
p_aipa_scree <- ggplot2::ggplot(
  data = aipa_eigen_table,
  mapping = ggplot2::aes(
    x = factor(Component, levels = Component),
    y = Variance_Explained
  )
) +
  ggplot2::geom_col(
    width = 0.72,
    fill = "grey35"
  ) +
  ggplot2::geom_line(
    ggplot2::aes(group = 1),
    linewidth = 0.8,
    color = "black"
  ) +
  ggplot2::geom_point(
    size = 2.6,
    color = "black"
  ) +
  ggplot2::geom_hline(
    yintercept = as.numeric(
      aipa_permutation_summary$Null_95pct[1]
    ),
    linetype = "dashed",
    linewidth = 0.8
  ) +
  ggplot2::scale_y_continuous(
    labels = scales::percent_format(accuracy = 1)
  ) +
  ggplot2::labs(
    title = "AIPA latent structure",
    subtitle = paste0(
      "PC1 permutation p = ",
      signif(aipa_pc1_perm_p, 3)
    ),
    x = NULL,
    y = "Variance explained"
  ) +
  ggplot2::theme_minimal(base_size = 14) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold")
  )

print(p_aipa_scree)

cat("\np_aipa_scree created successfully.\n")
  ## Figure A: scree plot
p_aipa_scree <- ggplot(aipa_eigen_table,
                       aes(x = factor(Component, levels = Component),
                           y = Variance_Explained)) +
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
  dplyr::mutate(CD4_Program = factor(CD4_Program,
                                     levels = CD4_Program[order(Loading)])) %>%
  ggplot(aes(x = Loading, y = CD4_Program)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0.18) +
  geom_point(size = 3) +
  labs(
    title = "AIPA PC1 loadings",
    subtitle = "Bootstrap 95% confidence intervals",
    x = "Oriented PC1 loading", y = NULL
  ) +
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
    title = "Sepsis adaptive immune-state space",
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
  labs(title = "AIPA position by dominant sepsis CD4 program",
       x = NULL, y = "AIPA PC1") +
  theme_minimal(base_size = 14) +
  theme(plot.title = element_text(face = "bold"),
        legend.position = "none",
        axis.text.x = element_text(angle = 25, hjust = 1))

## Figure E: AIPA vs tau-z
cor_aipa_tau_asd <- safe_cor_test(
  analysis_df %>% dplyr::filter(Group != "Control"), "AIPA_PC1", "tau_z"
)
p_aipa_tau <- analysis_df %>%
  dplyr::filter(Group != "Control") %>%
  ggplot(aes(x = AIPA_PC1, y = tau_z, color = AIPA_DominantProgram, shape = Group)) +
  geom_point(size = 3, alpha = 0.85) +
  geom_smooth(method = "lm", se = TRUE, color = "black", fill = "grey80") +
  labs(
    title = "AIPA–tau coupling in sepsis",
    subtitle = paste0("Spearman rho = ", round(cor_aipa_tau_asd$estimate, 2),
                      ", p = ", signif(cor_aipa_tau_asd$p.value, 3)),
    x = "AIPA PC1", y = "tau-z"
  ) +
  theme_minimal(base_size = 14) +
  theme(plot.title = element_text(face = "bold"), legend.position = "bottom")


## Figure E2: AIPA by SOFA severity
p_aipa_sofa <- sepsis_clinical_aipa %>%
  ggplot2::ggplot(
    ggplot2::aes(
      x = Group,
      y = AIPA_PC1,
      fill = Group
    )
  ) +
  ggplot2::geom_boxplot(
    outlier.shape = NA,
    alpha = 0.65
  ) +
  ggplot2::geom_jitter(
    width = 0.12,
    alpha = 0.45,
    size = 1.5
  ) +
  ggplot2::geom_hline(
    yintercept = 0,
    linetype = "dashed"
  ) +
  ggplot2::labs(
    title = "AIPA distribution across sepsis severity",
    subtitle = paste0(
      "Spearman rho with SOFA = ",
      round(cor_aipa_sofa_continuous$estimate, 2),
      ", p = ",
      signif(cor_aipa_sofa_continuous$p.value, 3)
    ),
    x = NULL,
    y = "AIPA PC1"
  ) +
  ggplot2::theme_minimal(base_size = 14) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold"),
    legend.position = "none"
  )

## Figure F: AIPA against the three gap metrics

plot_aipa_gap <- function(metric, label) {
  z <- safe_cor_test(analysis_df %>% dplyr::filter(Group != "Control"),
                     "AIPA_PC1", metric)
  analysis_df %>%
    dplyr::filter(Group != "Control") %>%
    ggplot(aes(x = AIPA_PC1, y = .data[[metric]], color = AIPA_DominantProgram, shape = Group)) +
    geom_point(size = 2.5, alpha = 0.8) +
    geom_smooth(method = "lm", se = TRUE, color = "black", fill = "grey85") +
    labs(title = label,
         subtitle = paste0("rho = ", round(z$estimate, 2),
                           ", p = ", signif(z$p.value, 3)),
         x = "AIPA PC1", y = label) +
    theme_minimal(base_size = 12) +
    theme(plot.title = element_text(face = "bold"), legend.position = "none")
}

p_aipa_cytogap <- plot_aipa_gap("Cytosolic_Gap", "Cytosolic gap")
p_aipa_warbgap <- plot_aipa_gap("Warburg_Gap", "Warburg gap")
p_aipa_globalgap <- plot_aipa_gap("Global_Gap", "Global gap")
p_aipa_gaps <- p_aipa_cytogap + p_aipa_warbgap + p_aipa_globalgap +
  patchwork::plot_layout(ncol = 3)

## Figure G: module correlation heatmap (Sepsis only)
aipa_module_heat <- aipa_module_corr %>%
  dplyr::filter(Population == "Sepsis_only") %>%
  dplyr::mutate(
    Significance = dplyr::case_when(
      P_adj < 0.001 ~ "***",
      P_adj < 0.01 ~ "**",
      P_adj < 0.05 ~ "*",
      TRUE ~ ""
    ),
    Y = factor(Y, levels = rev(Y[order(Rho)]))
  )

p_aipa_module_heat <- ggplot(aipa_module_heat,
                             aes(x = "AIPA PC1", y = Y, fill = Rho)) +
  geom_tile(color = "white") +
  geom_text(aes(label = paste0(sprintf("%.2f", Rho), Significance)), size = 3.2) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = 0, limits = c(-1, 1)) +
  labs(title = "AIPA coupling to TAO modules in Sepsis",
       x = NULL, y = NULL, fill = "Spearman rho") +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold"),
        panel.grid = element_blank(),
        axis.text.x = element_text(face = "bold"))

## Figure H: opposite-pole module effects
quartile_plot_data <- aipa_quartile_comparison %>%
  dplyr::filter(Metric %in% tau_module_names) %>%
  dplyr::mutate(
    Metric = factor(Metric, levels = Metric[order(Delta_Q4_minus_Q1)]),
    Sig = ifelse(P_adj < 0.05, "FDR < 0.05", "Not FDR-significant")
  )

p_aipa_quartile <- ggplot(quartile_plot_data,
                          aes(x = Delta_Q4_minus_Q1, y = Metric, shape = Sig)) +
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
  geom_segment(aes(x = min(PC1_Loading) - 0.1,
                   xend = max(PC1_Loading) + 0.1,
                   y = 0, yend = 0),
               arrow = arrow(ends = "both", length = grid::unit(0.15, "cm")),
               linewidth = 0.8) +
  geom_point(size = 4) +
  ggrepel::geom_text_repel(aes(label = CD4_Program),
                           nudge_y = loading_labels$label_y,
                           direction = "both", seed = 18123) +
  annotate("text", x = min(loading_labels$PC1_Loading) - 0.05, y = 0.22,
           label = "TH2/TH17 pole", fontface = "bold", hjust = 0) +
  annotate("text", x = max(loading_labels$PC1_Loading) + 0.05, y = 0.22,
           label = "TH1/Tfh/Treg/Tr1 pole", fontface = "bold", hjust = 1) +
  coord_cartesian(ylim = c(-0.35, 0.35), clip = "off") +
  labs(title = "Adaptive Immune Polarization Axis (AIPA)",
       x = "Oriented PC1 loading", y = NULL) +
  theme_void(base_size = 14) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5),
        plot.margin = margin(10, 30, 10, 30))

## Save individual figures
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
  ggplot2::ggsave(
  "Sepsis_AIPA_Figures/Individual/AIPA_by_SOFA_Severity.png",
  p_aipa_sofa,
  width = 8,
  height = 6,
  dpi = 350,
  bg = "white"
)

ggsave(file.path("Sepsis_AIPA_Figures/Individual", paste0(nm, ".png")),
         figure_list[[nm]], width = ifelse(nm == "AIPA_06_Gaps", 14, 8),
         height = ifelse(nm == "AIPA_07_ModuleCorrelations", 10, 6),
         dpi = 350, bg = "white")
  ggsave(file.path("Sepsis_AIPA_Figures/Individual", paste0(nm, ".pdf")),
         figure_list[[nm]], width = ifelse(nm == "AIPA_06_Gaps", 14, 8),
         height = ifelse(nm == "AIPA_07_ModuleCorrelations", 10, 6),
         device = cairo_pdf, bg = "white")
}

## Manuscript-style composite figures
p_aipa_main <- (p_aipa_scree | p_aipa_loadings) /
  (p_aipa_subtype | p_aipa_tau) +
  patchwork::plot_annotation(
    title = "Adaptive Immune Polarization Axis in GSE185263 whole-blood RNA-seq",
    tag_levels = "A"
  )

ggsave("Sepsis_AIPA_Figures/Figure_AIPA_Main.png", p_aipa_main,
       width = 14, height = 11, dpi = 400, bg = "white")
ggsave("Sepsis_AIPA_Figures/Figure_AIPA_Main.pdf", p_aipa_main,
       width = 14, height = 11, device = cairo_pdf, bg = "white")

p_aipa_metabolic <- p_aipa_gaps /
  (p_aipa_module_heat | p_aipa_quartile) +
  patchwork::plot_annotation(
    title = "AIPA-linked immunometabolic remodeling",
    tag_levels = "A"
  )

ggsave("Sepsis_AIPA_Figures/Figure_AIPA_Immunometabolic.png", p_aipa_metabolic,
       width = 16, height = 15, dpi = 400, bg = "white")
ggsave("Sepsis_AIPA_Figures/Figure_AIPA_Immunometabolic.pdf", p_aipa_metabolic,
       width = 16, height = 15, device = cairo_pdf, bg = "white")

## 26.13 Export AIPA workbooks and machine-readable tables ---------------------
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
  dplyr::select(
    dplyr::all_of(explicit_aipa_cols),
    dplyr::all_of(tau_module_export_cols)
  )

aipa_parameter_table <- data.frame(
  Parameter = c(
    "Discovery_population", "PCA_centered", "PCA_scaled_again",
    "PC1_orientation_correlation_before_flip", "PC1_orientation_multiplier",
    "PC1_variance_explained", "PC2_variance_explained",
    "PC1_permutation_p", "N_permutations", "N_bootstrap",
    "Sepsis_Q1_cutpoint", "Sepsis_Q4_cutpoint"
  ),
  Value = c(
    "Sepsis_only", "TRUE", "FALSE",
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
  Mortality_Model = aipa_mortality_table,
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
  "Sepsis_AIPA_Results/GSE185263_Sepsis_RNAseq_AIPA_Complete_Results.xlsx"
)

utils::write.csv(aipa_sample_table,
                 "Sepsis_AIPA_Results/GSE185263_Sepsis_RNAseq_AIPA_SampleLevel.csv",
                 row.names = FALSE)
utils::write.csv(aipa_loading_table,
                 "Sepsis_AIPA_Results/GSE185263_Sepsis_RNAseq_AIPA_Loadings.csv",
                 row.names = FALSE)
utils::write.csv(aipa_module_corr,
                 "Sepsis_AIPA_Results/GSE185263_Sepsis_RNAseq_AIPA_ModuleCorrelations.csv",
                 row.names = FALSE)
utils::write.csv(aipa_gene_nonclassifier,
                 "Sepsis_AIPA_Results/GSE185263_Sepsis_RNAseq_AIPA_GeneAssociation_NonClassifier.csv",
                 row.names = FALSE)

saveRDS(
  list(
    pca = aipa_pca,
    factor_model = if (!inherits(aipa_factor, "try-error")) aipa_factor else NULL,
    parameters = aipa_parameter_table,
    sample_scores = aipa_sample_table,
    loadings = aipa_loading_table
  ),
  "Sepsis_AIPA_Results/GSE185263_Sepsis_RNAseq_AIPA_Model.rds"
)

cat("\nAIPA analysis complete.\n")
cat("Primary score: sepsis-derived, hypothesis-oriented AIPA_PC1.\n")
cat("AIPA outputs:\n")
cat("1) Sepsis_AIPA_Results/GSE185263_Sepsis_RNAseq_AIPA_Complete_Results.xlsx\n")
cat("2) Sepsis_AIPA_Results/GSE185263_Sepsis_RNAseq_AIPA_Model.rds\n")
cat("3) Sepsis_AIPA_Figures/Figure_AIPA_Main.[png|pdf]\n")
cat("4) Sepsis_AIPA_Figures/Figure_AIPA_Immunometabolic.[png|pdf]\n")
cat("5) Sepsis_AIPA_Figures/Individual/*.[png|pdf]\n")


cat("\nDONE.\n")
cat("Main outputs:\n")
cat("1) Sepsis_TauAxis_Results/Sepsis_Control_CD4Subtype_Comparisons.xlsx\n")
cat("2) Sepsis_TauAxis_Results/CECR_MECR_Warburg_TAO_CD4_CID_MIS_GAP_Analysis.xlsx\n")
cat("3) Tau_Figures/*.png\n")
