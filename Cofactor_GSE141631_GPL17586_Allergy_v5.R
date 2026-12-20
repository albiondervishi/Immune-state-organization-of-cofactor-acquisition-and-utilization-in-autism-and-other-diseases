################################################################################
## COFACTOR ARCHITECTURE ACROSS IMMUNE POLARIZATION AND METABOLIC DEMAND
## Version 5.0 -- FROZEN STATISTICAL ARCHITECTURE
##
## This script is run UNCHANGED on every cohort. Only the COHORT CONFIGURATION
## block below is edited between runs (cohort ID, platform, disease label,
## replication reference). Any change to the statistics after the freeze must
## be applied to ALL cohorts and re-run, never to one cohort after seeing its
## results.
##
## WHAT THIS FRAMEWORK MEASURES (and what it does not)
##   Measured from transcriptomics: cofactor-system architecture;
##   acquisition / processing / utilization / recycling layer balance
##   (CAS, CPS, CUS, CRS; CUG = CAS - CUS, PAC = CPS - CAS); compartmental
##   redistribution (CYTO / MITO / NUC, MCB = MITO - CYTO); transcriptional
##   demand/state along the CD4 polarization axis (AIPA-H, poles).
##   NOT measured: vitamin or mineral status. No output of this script is a
##   deficiency call; "low acquisition" means a lower acquisition-layer
##   transcript score, nothing more.
##
## v4.0 CHANGES vs v3.2 (applied before freezing)
##   1. Mitochondrial covariate renamed Mito_content -> Mito_program_score
##      (it is a transcriptional program score, not a measure of content)
##   2. Adjusted effects are regression-derived: standardized adjusted mean
##      difference = Hedges-corrected beta(group | covariate) / pooled
##      within-group SD (same denominator as the unadjusted effect), with 95% CI.
##      Replaces the residual-based Hedges g.
##   3. "Specificity" calls for the covariate analysis renamed to
##      "robustness beyond the mitochondrial transcriptional program";
##      camera / background / matched-null results are reported as
##      "enrichment relative to platform background".
##   4. Hard integrity checks: exactly the frozen workbook row count, exactly
##      the 19 frozen systems, no system lost on the platform, content MD5 lock
##      of the curated workbook table.
##   5. open_decisions audit now runs on the RAW workbook rows, before any
##      incomplete row is removed (in v3.x it could never fire).
##   6. Deficiency wording removed (screen renamed "acquisition imbalance").
##   7. Disease-agnostic internals: the disease group is coded "Disease"
##      internally and relabelled to DISEASE_LABEL in all outputs.
##   8. Run_Metadata sheet (version, cohort, workbook MD5, R/package versions).
##   Retained unchanged: camera, matched null, background rate, core-only,
##   overlap sensitivity, per-gene, compartment, cross-cohort replication.
##
## v5.0 CHANGES vs v4.0 (applied before re-freezing)
##   1. CAS/CPS/CUS/CRS are read DIRECTLY from the workbook's "Functional Layer
##      Code" column. The script-side System x Layer-text map (layer_map) and
##      the gene_layer_overrides tribble are REMOVED. The workbook is the sole
##      source of layer assignment: a curation decision made in the Excel is the
##      decision the pipeline scores. There is no second mapping to keep in sync
##      and no silent override.
##   2. The workbook lock is CONTENT-based -- an MD5 of the curated table text,
##      not of the binary .xlsx, which Excel rewrites on every save.
##   3. The REGULATORY category is retired. Every dictionary row is scored in
##      one of the four layers; PANK4 and MTF1 are scored as the workbook states
##      them.
##   4. Dictionary re-curated gene by gene. Substantive moves: ALAS1 and PPOX
##      iron CPS -> CUS (both act before Fe insertion; ALAS1 now matches its
##      Vitamin B6 row, FECH stays CPS as the insertion step); RBP1 and the
##      retinyl-ester storage genes (LRAT, DGAT1) to Vitamin A CPS;
##      CYP26A1/B1/C1, NNMT/AOX1 and NUDT7/8/19 to CRS.
##      Genes added: CRABP1, CRABP2, FABP5, PPARD (Vitamin A), VNN1 and
##      NUDT7/8/19 (B5), SELENOW (Selenium), NNMT and AOX1 (B3),
##      SOD1/ADA/CA2/ALAD (Zinc CUS).
##   5. Layers are defined only where the biology supports them, and absent
##      layers are reported as absent rather than filled with approximate genes:
##      no CRS for B1, B2 or B12 (no characterised human export or catabolic
##      route); no CPS for Vitamin C (no activation step); no CUS for Vitamin E
##      (acts stoichiometrically, not as an enzyme cofactor) or Magnesium (no
##      gene set specific enough to score). A system missing CAS or CUS gets no
##      CUG; missing CAS or CPS, no PAC.
##   6. A gene's layer is a property of the SYSTEM it is viewed through, not of
##      the gene. MTRR is CPS in B12 (it restores the cobalamin cofactor) and
##      CUS in folate (the reaction where the methyl group is spent); GSR and
##      TXNRD1 are CUS in B2/Selenium and CRS in Vitamin C (ascorbate
##      regeneration). Shared genes are listed in the Shared_Gene_Audit sheet.
##   7. The v2.6 hand-maintained change log is removed: it described a
##      dictionary two curations ago. The workbook itself is now the record.
##
## REQUIREMENT: run the cohort's main AIPA/TAO pipeline first
##   (logcpm_full, final_df, full_annot; optional analysis_df).
##   final_df$Group must contain "Control" and DISEASE_LABEL;
##   final_df$ImmuneState must be "Control" or "<DISEASE_LABEL>_<Subtype>".
################################################################################

## ============================================================================
## COHORT CONFIGURATION -- the ONLY block edited between cohorts
## ============================================================================
setwd("~/Desktop/TAO/Cofactors")

COHORT_ID      <- "GSE141631_GPL17586"    # used in folder / file names
PLATFORM       <- "GPL17586"              # used in figure subtitles
DISEASE_LABEL  <- "Allergy"               # final_df$Group after the input adapter below

VITAMIN_GENE_WORKBOOK <- "Vitamin_Gene_Project.xlsx"

## Freeze the BIOLOGICAL CONTENT of the workbook, not the binary .xlsx file:
## Excel rewrites container metadata on every save, so a file hash changes even
## when no gene changed. Run once with NA_character_, then paste the printed
## CONTENT MD5 here and use that same value for every cohort.
EXPECTED_WORKBOOK_CONTENT_MD5 <- NA_character_

## Cross-cohort replication (Section 18d). NA = no reference.
## Different disease from the ASD reference cohorts, so there is no same-disease
## replication target here: cross-disease comparison is done in the meta-analysis,
## not by Section 18d. If a reference is ever set, it must be a v5.0 run -- a
## v4.0 output was scored under the old layer assignment (ALAS1/PPOX in iron CPS,
## PANK4 and MTF1 unscored, RBP1/LRAT/DGAT1 in Vitamin A CRS).
REPLICATION_REFERENCE <- NA_character_
REFERENCE_LABEL       <- "none"

FRAMEWORK_VERSION <- "v5.0-frozen"
## ============================================================================


## ============================================================================
## COHORT INPUT ADAPTER -- GSE141631 / GPL17586 (part of the configuration block)
## ============================================================================
## Input-format harmonization only; no statistic below this block is changed.
## Brings the Allergy main-pipeline objects into the format v4.0 expects:
##
##  1. Expression matrix: the pre-normalized array pipeline names it
##     "expr_full", not "logcpm_full" -> aliased, with a console note.
##
##  2. Comorbidity category: GSE141631 final_df$Group is Control /
##     Asthma_only / Dermatitis_only / Rhinitis_only / Multimorbid, and
##     ImmuneState is "<Category>_<Subtype>" (e.g. Multimorbid_TH2).
##     v4.0 expects Group = "Allergy" and ImmuneState = "Allergy_<Subtype>".
##     Categories are pooled exactly as in the Allergy v2.7 run (pole defined
##     by CD4 suffix only). The categories are non-ordered (not a severity
##     gradient). The category is NOT discarded: it is kept as
##     final_df$Activity_Tier (column name shared with SLE/Dementia/Sepsis
##     so cross-cohort code can use one name) and carried through
##     cof_analysis for a later single-condition vs multimorbid follow-up.
##     The unmodified object is kept as final_df_original.
## ============================================================================

if (!exists("logcpm_full")) {
  alt_expr_names <- c("expr_full", "logcpm", "expr_matrix", "expr_norm")
  found_alt <- alt_expr_names[vapply(alt_expr_names, exists, logical(1))]
  if (length(found_alt) > 0) {
    logcpm_full <- get(found_alt[1])
    cat("\nNOTE: 'logcpm_full' not found; using '", found_alt[1], "' (",
        nrow(logcpm_full), " genes x ", ncol(logcpm_full), " samples).\n", sep = "")
  }
}

## stale-object guard: logcpm_full must belong to THIS cohort's samples
## (protects against a logcpm_full left over from an earlier cohort's session)
if (exists("logcpm_full") && exists("final_df")) {
  if (!all(as.character(final_df$Sample) %in% colnames(logcpm_full))) {
    stop("logcpm_full does not contain the final_df samples -- it is probably left over ",
         "from another cohort. Run rm(logcpm_full) and re-run this script, or restart R ",
         "and run the Allergy main pipeline first.")
  }
}

if (exists("final_df")) {
  STAGE_REGEX <- "^(Asthma_only|Dermatitis_only|Rhinitis_only|Multimorbid)"   # category prefixes
  grp_chr <- as.character(final_df$Group)

  ALLERGY_CATS <- c("Asthma_only", "Dermatitis_only", "Rhinitis_only", "Multimorbid")
  if (any(grp_chr %in% ALLERGY_CATS)) {
    bad_grp <- setdiff(unique(grp_chr), c("Control", ALLERGY_CATS))
    if (length(bad_grp) > 0) stop("Allergy input adapter: unexpected Group values: ", paste(bad_grp, collapse = ", "))
    final_df_original <- final_df
    st_chr <- as.character(final_df$ImmuneState)

    final_df$Activity_Tier <- ifelse(grp_chr == "Control", "Control", grp_chr)
    final_df$Group         <- ifelse(grp_chr == "Control", "Control", DISEASE_LABEL)
    final_df$ImmuneState   <- ifelse(
      st_chr == "Control", "Control",
      sub(paste0(STAGE_REGEX, "_"), paste0(DISEASE_LABEL, "_"), st_chr)
    )

    cat("\nAllergy input adapter: comorbidity categories pooled for the pole analysis.\n")
    cat("Comorbidity category (Activity_Tier) x Group:\n"); print(table(final_df$Activity_Tier, final_df$Group))
    cat("ImmuneState after pooling:\n"); print(table(final_df$ImmuneState, useNA = "ifany"))

    unmapped <- setdiff(unique(final_df$ImmuneState[!is.na(final_df$ImmuneState)]),
                        c("Control", paste0(DISEASE_LABEL, "_",
                          c("TH1", "TH2", "TH17", "Tfh", "FOXP3_Treg", "Tr1_like"))))
    if (length(unmapped) > 0) {
      stop("Allergy input adapter: unexpected ImmuneState labels after pooling: ",
           paste(unmapped, collapse = ", "))
    }
  } else if (DISEASE_LABEL %in% grp_chr) {
    cat("\nAllergy input adapter: final_df already in pooled format (re-run) -- left unchanged.\n")
  }
}
## ============================================================================


## ============================================================================
## 0. PACKAGES
## ============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(limma)
  library(effsize)
  library(writexl)
  library(patchwork)
  library(readxl)
})


## ============================================================================
## 1. OUTPUT DIRECTORY
## ============================================================================

COF_OUTDIR <- paste0("Cofactor_Architecture_", COHORT_ID, "_v5_0")
dir.create(COF_OUTDIR, showWarnings = FALSE, recursive = TRUE)

cat("\n============================================================\n")
cat("COFACTOR ARCHITECTURE ACROSS IMMUNE POLARIZATION -", COHORT_ID, "|", PLATFORM, "|", DISEASE_LABEL, "|", FRAMEWORK_VERSION, "\n")
cat("============================================================\n\n")





## ============================================================================
## 1b. POLE NOMENCLATURE FOR OUTPUT  (v3.1)
## ============================================================================
## Internally the script keeps the short codes "Adaptive" and "Effector"
## (they are used as factor levels and inside column names such as
## CAS_Adaptive_g). Everything written to Excel and every saved figure is
## relabelled to the explicit, composition-based pole names below, so no
## output uses the terms "Adaptive pole" / "Effector pole".
## Change the labels here only.
## ============================================================================

POLE_A_LABEL <- "TH1/Tfh/FOXP3-Treg/Tr1-like"   # internal code: Adaptive
POLE_B_LABEL <- "TH2/TH17"                       # internal code: Effector
POLE_A_SHORT <- "TH1-Tfh-Treg-Tr1"              # used inside column names
POLE_B_SHORT <- "TH2-TH17"

pole_display <- function(x, short = FALSE) {
  if (!is.character(x)) return(x)
  A <- if (short) POLE_A_SHORT else POLE_A_LABEL
  B <- if (short) POLE_B_SHORT else POLE_B_LABEL
  sep_vs <- if (short) "_vs_" else " vs "
  x <- gsub("Adaptive[_ ]vs[_ ]Effector", paste0(A, sep_vs, B), x, perl = TRUE)
  x <- gsub("Adaptive[_ ]vs[_ ]Control",  paste0(A, sep_vs, "Control"), x, perl = TRUE)
  x <- gsub("Effector[_ ]vs[_ ]Control",  paste0(B, sep_vs, "Control"), x, perl = TRUE)
  x <- gsub("Adaptive - Effector", paste0(A, " - ", B), x, fixed = TRUE)
  x <- gsub("Adaptive-pole", paste0(A, " pole"), x, fixed = TRUE)
  x <- gsub("Effector-pole", paste0(B, " pole"), x, fixed = TRUE)
  x <- gsub("(?<![A-Za-z])Adaptive(?![A-Za-z])", A, x, perl = TRUE)
  x <- gsub("(?<![A-Za-z])Effector(?![A-Za-z])", B, x, perl = TRUE)
  x <- gsub("(?<![A-Za-z])AvE(?![A-Za-z])", paste0(if (short) "AvB" else "A vs B"), x, perl = TRUE)
  x <- gsub("(?<![A-Za-z])Disease(?![A-Za-z])", DISEASE_LABEL, x, perl = TRUE)
  x
}

relabel_df <- function(df) {
  if (!is.data.frame(df)) return(df)
  for (cl in colnames(df)) {
    v <- df[[cl]]
    if (is.factor(v)) {
      levels(v) <- pole_display(levels(v))
      df[[cl]] <- v
    } else if (is.character(v)) {
      df[[cl]] <- pole_display(v)
    }
  }
  colnames(df) <- pole_display(colnames(df), short = TRUE)
  df
}

relabel_sheets <- function(sheet_list) lapply(sheet_list, function(d) relabel_df(as.data.frame(d)))

## Figures: relabel plot data values (not column names, so aes() mappings
## still resolve) and titles/axis labels just before saving. Wrapped in
## tryCatch -- if a ggplot2 version change breaks this, the figure is saved
## unchanged rather than stopping the run.
relabel_plot <- function(p) {
  if (!inherits(p, "ggplot")) return(p)
  tryCatch({
    relabel_values <- function(d) {
      if (!is.data.frame(d)) return(d)
      for (cl in colnames(d)) {
        v <- d[[cl]]
        if (is.factor(v)) { levels(v) <- pole_display(levels(v)); d[[cl]] <- v }
        else if (is.character(v)) d[[cl]] <- pole_display(v)
      }
      d
    }
    if (is.data.frame(p$data)) p <- p %+% relabel_values(p$data)
    labs_now <- if (exists("get_labs", asNamespace("ggplot2"))) ggplot2::get_labs(p) else p$labels
    lab_fields <- intersect(c("title", "subtitle", "x", "y", "caption", "fill", "colour", "color"), names(labs_now))
    new_labs <- lapply(labs_now[lab_fields], function(l) if (is.character(l)) pole_display(l) else l)
    new_labs <- new_labs[!vapply(new_labs, is.null, logical(1))]
    if (length(new_labs) > 0) p <- p + do.call(ggplot2::labs, new_labs)
    p
  }, error = function(e) {
    message("Pole relabel skipped for one figure: ", conditionMessage(e))
    p
  })
}

ggsave <- function(filename, plot = ggplot2::last_plot(), ...) {
  ggplot2::ggsave(filename = filename, plot = relabel_plot(plot), ...)
}

## ============================================================================
## GLOBAL BIOLOGICAL DISPLAY ORDER FOR COFACTOR FIGURES
## B vitamins -> fat-soluble vitamins (A/D/E/K) -> Vitamin C / lipoic acid
## -> trace elements / minerals
## ============================================================================

cofactor_display_order <- c(
  "Vitamin B1 (Thiamine)",
  "Vitamin B2 (Riboflavin)",
  "Vitamin B3 / NAD",
  "Vitamin B5 / CoA",
  "Vitamin B6",
  "Vitamin B7 (Biotin)",
  "Vitamin B9 (Folate)",
  "Vitamin B12",
  "Vitamin A",
  "Vitamin D",
  "Vitamin E",
  "Vitamin K1/K2",
  "Vitamin C",
  "Iron",
  "Copper",
  "Zinc",
  "Magnesium",
  "Manganese",
  "Selenium"
)

## ============================================================================
## 2. BASIC OBJECT CHECK
## ============================================================================

required_objects <- c("logcpm_full", "final_df", "full_annot")

missing_objects <- required_objects[!vapply(required_objects, exists, logical(1))]

if (length(missing_objects) > 0) {
  stop(
    paste0("Run the main ", PLATFORM, " pipeline first. Missing objects: "),
    paste(missing_objects, collapse = ", ")
  )
}

HAVE_GLOBAL_GAP <- exists("analysis_df") && "Global_Gap" %in% colnames(analysis_df)
HAVE_CYTOSOLIC_GAP <- exists("analysis_df") && "Cytosolic_Gap" %in% colnames(analysis_df)

if (!HAVE_GLOBAL_GAP) {
  cat(
    "\nNOTE: 'analysis_df' with a Global_Gap column was not found.\n",
    "Global_Gap associations will be skipped.\n"
  )
}

if (!HAVE_CYTOSOLIC_GAP) {
  cat(
    "\nNOTE: 'analysis_df' with a Cytosolic_Gap column was not found.\n",
    "Cytosolic_Gap associations will be skipped.\n"
  )
}

cat("\nMetabolic reference framework for v2.2:\n")
cat("  TAO-1 = sample-level tau_z associations with cofactor architecture\n")
cat("  TAO-2 = pole displacement of tau_z (Adaptive - Effector; cohort-level)\n")
cat("  GAP-1 = Global_Gap\n")
cat("  GAP-2 = Cytosolic_Gap\n\n")


## ============================================================================
## 3. GENE DICTIONARY -- READ DIRECTLY FROM Vitamin_Gene_Project.xlsx
## ============================================================================
##
## The curated Vitamin_Gene_Project workbook is the single source of truth:
## GeneSymbol, Layer (-> RawLayer), Functional Layer Code (-> HarmonizedLayer),
## Submodule, Tier and Function are taken as written there. Only whitespace is
## cleaned. v5.0: the layer code is read from the workbook rather than derived
## from the Layer text, so stray spacing in a label can no longer affect scoring.
##
## Columns produced:
##   System, RawLayer (= workbook "Layer"), Submodule, HarmonizedLayer,
##   Compartment (parsed from the RawLayer text only, audit column, not scored),
##   Tier, Status, GeneSymbol, Function, SourceFile
## ============================================================================


if (!file.exists(VITAMIN_GENE_WORKBOOK)) {
  stop("Gene workbook not found: ", VITAMIN_GENE_WORKBOOK,
       "\nSet VITAMIN_GENE_WORKBOOK to the path of Vitamin_Gene_Project.xlsx")
}

clean_label <- function(x) {
  x <- trimws(as.character(x))
  x <- gsub("\\s+", " ", x)
  x[x %in% c("", "NA")] <- NA_character_
  x
}

wb_raw <- readxl::read_excel(VITAMIN_GENE_WORKBOOK, sheet = 1)
colnames(wb_raw) <- clean_label(colnames(wb_raw))

expected_cols <- c("Cofactor/System", "Gene", "Layer", "Functional Layer Code",
                   "Submodule", "Tier", "Function / rationale")
if (!all(expected_cols %in% colnames(wb_raw))) {
  stop("Workbook columns not as expected. Found: ", paste(colnames(wb_raw), collapse = " | "))
}

EXPECTED_WORKBOOK_ROWS <- 328                       # v5.0 frozen dictionary
EXPECTED_SYSTEMS <- cofactor_display_order          # the 19 frozen systems
ALLOWED_TIERS <- c("Core", "Extended", "Core/Extended")
HARMONIZED_LAYERS <- c("CAS", "CPS", "CUS", "CRS")  # the only valid layer codes

## CONTENT-BASED WORKBOOK LOCK (v5.0)
## Hash the curated table text, not the binary XLSX container: Excel can change
## internal file metadata on save without any gene changing. Column names,
## column order and row order are all part of the fingerprint.
wb_for_hash <- wb_raw %>%
  mutate(across(everything(), ~ {
    x <- as.character(.x)
    x <- trimws(x)
    x <- gsub("\\s+", " ", x)
    x[is.na(x)] <- "<NA>"
    x
  }))

hash_lines <- c(
  paste(colnames(wb_for_hash), collapse = "\t"),
  apply(wb_for_hash, 1, paste, collapse = "\t")
)
tmp_hash_file <- tempfile(fileext = ".txt")
writeLines(paste(hash_lines, collapse = "\n"), tmp_hash_file, useBytes = TRUE)
WORKBOOK_CONTENT_MD5 <- unname(tools::md5sum(tmp_hash_file))
unlink(tmp_hash_file)

cat("Workbook CONTENT MD5:", WORKBOOK_CONTENT_MD5, "\n")
if (!is.na(EXPECTED_WORKBOOK_CONTENT_MD5) &&
    !identical(WORKBOOK_CONTENT_MD5, EXPECTED_WORKBOOK_CONTENT_MD5)) {
  stop("Workbook biological content does not match EXPECTED_WORKBOOK_CONTENT_MD5 -- ",
       "the frozen gene dictionary has changed.")
}

cofactor_workbook_raw <- wb_raw %>%
  transmute(
    Excel_row  = dplyr::row_number() + 1L,
    System     = clean_label(`Cofactor/System`),
    RawLayer   = clean_label(Layer),
    HarmonizedLayer = toupper(clean_label(`Functional Layer Code`)),
    Submodule  = clean_label(Submodule),
    Tier       = clean_label(Tier),
    GeneSymbol = toupper(clean_label(Gene)),
    Function   = clean_label(`Function / rationale`)
  ) %>%
  filter(!(is.na(System) & is.na(GeneSymbol) & is.na(RawLayer) &
           is.na(HarmonizedLayer) & is.na(Tier) & is.na(Function)))

## OPEN DECISIONS: audited on the RAW rows, before anything is removed.
## Any row with a missing System, Gene, Layer, layer code or Tier -- or with a
## layer code or Tier outside the allowed set -- is an unresolved curation
## decision and stops the run. v5.0: this is the ONLY gate on layer assignment,
## so a blank cell or a dual code such as "CPS / CRS" is caught here rather
## than being silently resolved later.
open_decisions <- cofactor_workbook_raw %>%
  mutate(Issue = dplyr::case_when(
    is.na(System)     ~ "Missing System",
    is.na(GeneSymbol) ~ "Missing Gene",
    is.na(RawLayer)   ~ "Missing Layer",
    is.na(HarmonizedLayer) ~ "Missing Functional Layer Code",
    !HarmonizedLayer %in% HARMONIZED_LAYERS ~
      paste0("Unrecognised Functional Layer Code: ", HarmonizedLayer),
    is.na(Tier)       ~ "Missing Tier",
    !Tier %in% ALLOWED_TIERS ~ paste0("Unrecognised Tier: ", Tier),
    TRUE ~ NA_character_)) %>%
  filter(!is.na(Issue)) %>%
  relocate(Excel_row, Issue)

cat("\n============================================================\n")
cat("OPEN DECISIONS (raw workbook audit)\n")
cat("============================================================\n")
if (nrow(open_decisions) > 0) {
  print(open_decisions, n = Inf, width = Inf)
  stop("Unresolved workbook rows (see above). The frozen framework does not score incomplete rows.")
} else {
  cat("(none -- every workbook row has System, Gene, Layer, a valid Functional Layer Code and a valid Tier)\n")
}

cofactor_workbook <- cofactor_workbook_raw %>%
  filter(!is.na(System), !is.na(GeneSymbol)) %>%
  dplyr::select(-Excel_row)

## HARD INTEGRITY CHECKS (frozen dictionary)
wb_systems <- unique(cofactor_workbook$System)
missing_systems <- setdiff(EXPECTED_SYSTEMS, wb_systems)
extra_systems   <- setdiff(wb_systems, EXPECTED_SYSTEMS)
if (nrow(cofactor_workbook) != EXPECTED_WORKBOOK_ROWS) {
  stop("Workbook has ", nrow(cofactor_workbook), " gene rows; the frozen dictionary has ",
       EXPECTED_WORKBOOK_ROWS, ".")
}
if (length(missing_systems) > 0) stop("Frozen systems missing from workbook: ", paste(missing_systems, collapse = ", "))
if (length(extra_systems) > 0)   stop("Systems not in the frozen set: ", paste(extra_systems, collapse = ", "))
if (length(wb_systems) != 19)     stop("Expected 19 systems, found ", length(wb_systems))
cat("Integrity: ", nrow(cofactor_workbook), " rows | ", length(wb_systems),
    " systems | all frozen systems present\n", sep = "")

dup_rows <- cofactor_workbook %>% count(System, GeneSymbol) %>% filter(n > 1)
if (nrow(dup_rows) > 0) {
  print(dup_rows)
  stop("Duplicate System x GeneSymbol rows in workbook -- resolve before scoring.")
}

unknown_systems <- setdiff(unique(cofactor_workbook$System), cofactor_display_order)
if (length(unknown_systems) > 0) {
  stop("Workbook systems not in cofactor_display_order: ", paste(unknown_systems, collapse = ", "))
}

cat("Workbook loaded:", nrow(cofactor_workbook), "gene rows,",
    n_distinct(cofactor_workbook$System), "systems\n")
cat("Tier values:", paste(names(table(cofactor_workbook$Tier)),
                          table(cofactor_workbook$Tier), sep = "=", collapse = ", "), "\n")


## ============================================================================
## 3b. FUNCTIONAL LAYER -- READ DIRECTLY FROM THE WORKBOOK
## ============================================================================
## v5.0: the System x RawLayer -> HarmonizedLayer tribble used through v4.0 is
## REMOVED, together with the gene_layer_overrides tribble. The workbook's own
## "Functional Layer Code" column is the single source of truth, so a curation
## decision made in the Excel is the decision the pipeline scores. There is no
## second mapping to keep in sync, no silent override, and stray whitespace in
## a Layer label can no longer affect which layer a gene is scored in.
##
##   CAS = acquisition / uptake / extracellular delivery / receptor-mediated entry
##   CPS = intracellular processing, activation, chaperoning, assembly,
##         biosynthesis, organelle import/distribution
##   CUS = terminal enzymatic or signaling execution -- the cofactor in use
##   CRS = recycling / storage / export / clearance
##
## The REGULATORY category of v2.6-v4.0 is retired: every dictionary row is
## scored in exactly one of the four layers. Genes previously held outside the
## layers (PANK4, MTF1) are scored as the workbook states them.
##
## Every row must carry exactly one of the four codes. That is enforced in the
## OPEN DECISIONS audit above, which stops the run on a blank cell or a dual
## code such as "CPS / CRS" -- deliberately, because a gene expanded into both
## CAS and CRS within one system would enter that system's CUG and PAC twice.
## RawLayer is retained for the compartment parser and for audit output only.
## ============================================================================

## ----------------------------------------------------------------------------
## Compartment assignment (v3.1)
##   Step 1: parsed from the workbook's own Layer label text.
##           Rule order matters:
##             - any label starting with "Acquisition" = entry compartment
##               (Plasma_Membrane); acquisition transporters never enter the
##               cytosolic / mitochondrial / nuclear scores
##             - "Cytosol" is checked before Golgi/Nuclear, so e.g.
##               "Cytosol Golgi Copper Chaperoning" (ATOX1) = Cytosolic
##   Step 2: gene-level overrides ONLY for genes whose label carries no
##           compartment word (plus SIRT1, whose label is Cytosolic_Nuclear).
##           Assignment = primary subcellular site of the protein.
##           These are proposed by Claude -> REVIEW. Genes with genuinely
##           mixed localisation (FLAD1, ACSL1/3/4/6, SLC41A2, NIPA2) are left
##           Not_specified on purpose and do not enter compartment scores.
## ----------------------------------------------------------------------------
parse_compartment <- function(lbl) {
  l <- tolower(lbl)
  dplyr::case_when(
    grepl("^acquisition", l)                      ~ "Plasma_Membrane",
    grepl("multi compartment", l)                 ~ "Multi_Compartment",
    grepl("mitochondri|mito_", l)                 ~ "Mitochondrial",
    grepl("peroxisom", l)                         ~ "Peroxisomal",
    grepl("cytosol|cytoplasm", l)                 ~ "Cytosolic",
    grepl("golgi", l)                             ~ "Golgi",
    grepl("^er |^er_| er |er_membrane|er lumen", l) ~ "ER",
    grepl("nuclear", l)                           ~ "Nuclear",
    grepl("lysosom|endolysosom|endosom|autophag", l) ~ "Lysosomal_Endosomal",
    grepl("extracellular|secretory", l)           ~ "Extracellular_Secretory",
    grepl("plasma membrane|plasma_membrane|membrane", l) ~ "Plasma_Membrane",
    TRUE                                          ~ "Not_specified"
  )
}

gene_compartment_overrides <- tribble(
  ~GeneSymbol, ~Compartment_Override, ~Compartment_Reason,
  "TPK1",    "Cytosolic",     "Thiamine pyrophosphokinase is cytosolic",
  "RFK",     "Cytosolic",     "Riboflavin kinase, cytosolic",
  "NAMPT",   "Cytosolic",     "Intracellular NAMPT is cytosolic (eNAMPT secreted form not scored separately)",
  "NAPRT",   "Cytosolic",     "Preiss-Handler enzyme, cytosolic",
  "NMRK1",   "Cytosolic",     "NR kinase, cytosolic",
  "NMRK2",   "Cytosolic",     "NR kinase, cytosolic",
  "QPRT",    "Cytosolic",     "De novo NAD entry enzyme, cytosolic",
  "NADSYN1", "Cytosolic",     "NAD synthetase, cytosolic",
  "NMNAT1",  "Nuclear",       "Nuclear NMNAT isoform",
  "NMNAT2",  "Golgi",         "Golgi/cytosolic-vesicle NMNAT isoform",
  "NMNAT3",  "Mitochondrial", "Mitochondrial NMNAT isoform",
  "SIRT1",   "Nuclear",       "Predominantly nuclear deacetylase",
  "TYMS",    "Cytosolic",     "Thymidylate synthase, cytosolic (also nuclear in S phase)",
  "GART",    "Cytosolic",     "De novo purine synthesis, cytosolic",
  "ATIC",    "Cytosolic",     "De novo purine synthesis, cytosolic",
  "TXNRD1",  "Cytosolic",     "Cytosolic thioredoxin reductase",
  "GSR",     "Cytosolic",     "Predominantly cytosolic (minor mitochondrial isoform)",
  "SOD1",    "Cytosolic",     "Cu/Zn SOD, predominantly cytosolic (also IMS)",
  "CAMP",    "Extracellular_Secretory", "Secreted antimicrobial peptide",
  "UBIAD1",  "Golgi",         "Golgi/ER prenyltransferase"
)

cofactor_dictionary <- cofactor_workbook %>%
  mutate(
    Compartment_Parsed = parse_compartment(RawLayer),
    Status          = "Workbook",
    SourceFile      = basename(VITAMIN_GENE_WORKBOOK)
  ) %>%
  left_join(gene_compartment_overrides, by = "GeneSymbol") %>%
  mutate(
    Compartment = dplyr::case_when(
      !is.na(Compartment_Override) & (Compartment_Parsed == "Not_specified" | GeneSymbol == "SIRT1") ~ Compartment_Override,
      TRUE ~ Compartment_Parsed
    ),
    Compartment_Source = ifelse(Compartment == Compartment_Parsed, "Workbook_label", "Gene_override")
  ) %>%
  dplyr::select(System, RawLayer, Submodule, HarmonizedLayer, Compartment, Compartment_Source,
                Tier, Status, GeneSymbol, Function, SourceFile)

## Belt-and-braces: the OPEN DECISIONS audit already rejects any invalid or
## missing layer code, so this can only fire if that gate is edited.
bad_layer <- cofactor_dictionary %>% filter(!HarmonizedLayer %in% HARMONIZED_LAYERS)
if (nrow(bad_layer) > 0) {
  print(bad_layer, n = Inf, width = Inf)
  stop("Rows with an invalid HarmonizedLayer reached the dictionary -- check the OPEN DECISIONS audit.")
}

## Systems excluded from this analysis (not in the workbook; filter kept as a guard)
cofactor_dictionary <- cofactor_dictionary %>%
  dplyr::filter(!System %in% c("Lipoic Acid", "Molybdenum"))

cat("\n============================================================\n")
cat("FUNCTIONAL LAYER CODES IN USE THIS RUN (as read from the workbook)\n")
cat("============================================================\n")
print(
  cofactor_dictionary %>%
    distinct(System, RawLayer, HarmonizedLayer, Compartment) %>%
    arrange(factor(System, levels = cofactor_display_order), HarmonizedLayer, RawLayer),
  n = Inf, width = Inf
)

cat("\nLayers available per system (systems lacking CAS or CUS get no CUG;\n")
cat("systems lacking CAS or CPS get no PAC):\n")
print(
  cofactor_dictionary %>%
    filter(HarmonizedLayer %in% c("CAS", "CPS", "CUS", "CRS")) %>%
    count(System, HarmonizedLayer) %>%
    pivot_wider(names_from = HarmonizedLayer, values_from = n, values_fill = 0) %>%
    arrange(factor(System, levels = cofactor_display_order)),
  n = Inf
)

## HARMONIZED_LAYERS is defined once, with the other frozen constants, above.
##
## Tier note: a "Core/Extended" value is allowed and carried through for audit
## only; Tier does not enter primary scoring, so no silent recoding is done
## here. Tier IS used by the Core-only sensitivity analysis (Section 18b-D).
ambiguous_tier <- cofactor_dictionary %>% filter(!Tier %in% c("Core", "Extended"))
if (nrow(ambiguous_tier) > 0) {
  cat("\nNOTE: non-standard Tier values (kept as written, audit only):\n")
  print(ambiguous_tier %>% dplyr::select(System, GeneSymbol, Tier), n = Inf)
}

## Primary scoring includes every dictionary row: v5.0 has no unscored
## REGULATORY category, and the audit guarantees each row carries one layer.
cofactor_dictionary_scored <- cofactor_dictionary %>%
  filter(!is.na(GeneSymbol), HarmonizedLayer %in% HARMONIZED_LAYERS)


## ============================================================================
## 3c. DICTIONARY AUDIT
## ============================================================================
## v5.0: the hand-maintained v2.6 change log is removed -- it described a
## dictionary two curations ago and could drift from the workbook without
## anything noticing. The workbook is now the record. What is audited here are
## the features that can still affect scoring or interpretation.
## ============================================================================

dictionary_audit <- bind_rows(
  cofactor_dictionary %>%
    filter(Tier %in% c("Core/Extended")) %>%
    transmute(Audit_Type = "Hybrid tier label", System, GeneSymbol, Detail = Tier),
  cofactor_dictionary %>%
    count(System, HarmonizedLayer) %>%
    tidyr::complete(System, HarmonizedLayer = HARMONIZED_LAYERS, fill = list(n = 0L)) %>%
    filter(n <= 1) %>%
    transmute(Audit_Type = ifelse(n == 0, "Layer absent by curation", "Single-gene layer"),
              System, GeneSymbol = NA_character_,
              Detail = paste0(HarmonizedLayer, ": n = ", n))
) %>%
  arrange(Audit_Type, factor(System, levels = cofactor_display_order), GeneSymbol)

cat("\nDictionary audit (hybrid tiers, absent layers, single-gene layers):\n")
if (nrow(dictionary_audit) > 0) {
  print(dictionary_audit, n = Inf, width = Inf)
  cat("\nNOTE: an absent layer is a curation decision, not a gap -- no score is\n")
  cat("computed for it. A single-gene layer is one transcript, not a module:\n")
  cat("interpret it gene-wise rather than as a composite.\n")
} else {
  cat("(none)\n")
}


## ============================================================================
## 4. RESOLVE GENE SYMBOL -> ONE ENSG (per GeneSymbol, highest mean expr)
## ============================================================================
## v3.0: HGNC-alias rescue. The workbook uses current HGNC symbols; older
## platform annotations may carry previous symbols (e.g. MUT vs MMUT, SEPP1
## vs SELENOP). An alias is used ONLY when the workbook symbol itself is absent
## from full_annot; the workbook symbol is kept as the canonical name.
## ============================================================================

symbol_alias_table <- tribble(
  ~Canonical, ~Alias,
  "MUT",      "MMUT",      # workbook uses MUT; current HGNC symbol is MMUT
  "SARS1",    "SARS",
  "SELENOP",  "SEPP1",
  "SELENOS",  "SELS",
  "SELENOS",  "VIMP",
  "SELENOK",  "SELK",
  "SELENOF",  "SEP15",
  "SELENOT",  "SELT",
  "MSRB1",    "SEPX1",
  "SEPSECS",  "TRNP48",
  "PLPBP",    "PROSC",
  "NMRK1",    "NRK1",
  "NMRK1",    "C9orf95",
  "NMRK2",    "ITGB1BP3",
  "NADK2",    "C5orf33",
  "SLC25A51", "MCART1",
  "SLC25A52", "MCART2",
  "FDX2",     "FDX1L",
  "SLC52A1",  "GPR172B",
  "SLC52A2",  "GPR172A",
  "SLC52A3",  "C20orf54",
  "MMADHC",   "C2orf25",
  "TRNAU1AP", "TRSPAP1",
  "PLPBP",    "PLPHP"
)

annot_symbols <- unique(full_annot$GeneSymbol[!is.na(full_annot$GeneSymbol)])

alias_used <- symbol_alias_table %>%
  filter(Canonical %in% cofactor_dictionary_scored$GeneSymbol,
         !Canonical %in% annot_symbols,
         Alias %in% annot_symbols) %>%
  dplyr::distinct(Canonical, .keep_all = TRUE)

if (nrow(alias_used) > 0) {
  cat("\nAlias rescue applied (workbook symbol absent from annotation):\n")
  print(alias_used, n = Inf)
} else {
  cat("\nAlias rescue: none needed.\n")
}

full_annot_cof <- full_annot %>%
  left_join(alias_used, by = c("GeneSymbol" = "Alias")) %>%
  mutate(GeneSymbol = dplyr::coalesce(Canonical, GeneSymbol)) %>%
  dplyr::select(-Canonical)


gene_mean_expression <- rowMeans(logcpm_full, na.rm = TRUE)

gene_mean_df <- tibble(
  ENSG = rownames(logcpm_full),
  MeanExpression = gene_mean_expression
)

cof_mapping_candidates <- full_annot_cof %>%
  filter(
    !is.na(GeneSymbol),
    GeneSymbol %in% cofactor_dictionary_scored$GeneSymbol,
    ENSG %in% rownames(logcpm_full)
  ) %>%
  dplyr::select(ENSG, GeneSymbol) %>%
  distinct() %>%
  left_join(gene_mean_df, by = "ENSG") %>%
  arrange(GeneSymbol, dplyr::desc(MeanExpression))

cof_mapping <- cof_mapping_candidates %>%
  group_by(GeneSymbol) %>%
  slice_max(order_by = MeanExpression, n = 1, with_ties = FALSE) %>%
  ungroup()

cof_map <- cofactor_dictionary_scored %>%
  left_join(cof_mapping, by = "GeneSymbol") %>%
  mutate(Present_Platform = !is.na(ENSG))

cat(paste0("\nFinal ", PLATFORM, " cofactor mapping ("), n_distinct(cof_map$System), " systems, 4 harmonized layers):\n", sep = "")
print(cof_map, n = Inf, width = Inf)


## ============================================================================
## 5. COVERAGE QC  (blueprint 10.1 -- flag below 60-70% threshold)
## ============================================================================
## Coverage is assessed at the HarmonizedLayer level, since that's the level
## actually scored in Section 8. A RawLayer-level detail table is written
## alongside it for auditing the CAS/CPS/CUS/CRS mapping itself.
## ============================================================================

COVERAGE_THRESHOLD <- 60

cof_coverage <- cof_map %>%
  group_by(System, HarmonizedLayer) %>%
  summarise(
    N_defined = n(),
    N_present = sum(Present_Platform),
    Coverage_percent = round(100 * N_present / N_defined, 1),
    Missing_genes = paste(GeneSymbol[!Present_Platform], collapse = ", "),
    Below_threshold = Coverage_percent < COVERAGE_THRESHOLD,
    .groups = "drop"
  ) %>%
  arrange(System, HarmonizedLayer)

cof_coverage_detail <- cof_map %>%
  group_by(System, HarmonizedLayer, RawLayer) %>%
  summarise(
    N_defined = n(),
    N_present = sum(Present_Platform),
    Coverage_percent = round(100 * N_present / N_defined, 1),
    Missing_genes = paste(GeneSymbol[!Present_Platform], collapse = ", "),
    .groups = "drop"
  ) %>%
  arrange(System, HarmonizedLayer, RawLayer)

cat("\nCofactor platform coverage by harmonized layer (threshold =", COVERAGE_THRESHOLD, "%):\n")
print(cof_coverage, n = Inf, width = Inf)

low_coverage <- cof_coverage %>% filter(Below_threshold)
if (nrow(low_coverage) > 0) {
  cat("\nWARNING: harmonized layers below coverage threshold:\n")
  print(low_coverage, width = Inf)
} else {
  cat("\nAll harmonized layers meet the coverage threshold.\n")
}


## ============================================================================
## 6. BUILD EXPRESSION MATRIX + Z-STANDARDIZE (blueprint 10.1)
## ============================================================================

cof_present <- cof_map %>% filter(Present_Platform)

## HARD CHECK: no frozen system may be lost on this platform
platform_system_check <- cof_map %>%
  group_by(System) %>%
  summarise(N_scored_defined = n(), N_present = sum(Present_Platform), .groups = "drop") %>%
  right_join(tibble(System = EXPECTED_SYSTEMS), by = "System") %>%
  mutate(N_present = dplyr::coalesce(N_present, 0L))
lost_systems <- platform_system_check %>% filter(N_present == 0)
if (nrow(lost_systems) > 0) {
  print(lost_systems)
  stop("Frozen systems with no measurable gene on ", PLATFORM, ": ",
       paste(lost_systems$System, collapse = ", "))
}
cat("Platform check: all", length(EXPECTED_SYSTEMS), "systems measurable on", PLATFORM, "\n")

## a gene symbol could in principle be reused across systems (e.g. MTHFR,
## MT2A, SOD1) -- keep one row per unique ENSG for the expression/z matrix,
## then score each System x HarmonizedLayer combination by looking up genes
## from cof_present.
cof_unique_genes <- cof_present %>% distinct(ENSG, GeneSymbol)

cof_expr <- logcpm_full[cof_unique_genes$ENSG, , drop = FALSE]
rownames(cof_expr) <- cof_unique_genes$GeneSymbol

cat(
  "\nCofactor expression matrix:", nrow(cof_expr), "unique genes x",
  ncol(cof_expr), "samples\n"
)

cof_z <- t(scale(t(cof_expr), center = TRUE, scale = TRUE))
cof_z[!is.finite(cof_z)] <- NA_real_

cof_gene_sample <- as.data.frame(t(cof_z)) %>% rownames_to_column("Sample")


## ============================================================================
## 7. GENERIC LAYER SCORING FUNCTION (blueprint 10.1 -- unweighted mean, primary)
## ============================================================================

score_gene_layer <- function(z_matrix, genes) {
  genes_present <- intersect(genes, rownames(z_matrix))
  if (length(genes_present) == 0) return(rep(NA_real_, ncol(z_matrix)))
  colMeans(z_matrix[genes_present, , drop = FALSE], na.rm = TRUE)
}


## ============================================================================
## 8. SAMPLE-LEVEL CAS / CPS / CUS / CRS SCORES PER SYSTEM  (blueprint Section 6)
## ============================================================================
## Not every system has all four layers, by curation rather than by omission:
## Magnesium and Vitamin E have no CUS; B1, B2 and B12 have no CRS; Vitamin C
## has no CPS. A layer is only scored (and only appears as a column) if at least
## one gene for that System x HarmonizedLayer combination is present on the
## current platform. This matches the blueprint's "not every cofactor must
## contain all four layers" principle in Section 6.
## ============================================================================

systems <- unique(cof_present$System)

cof_scores <- tibble(Sample = colnames(cof_z))

layer_score_colname <- function(system, layer_short) paste0(system, "_", layer_short)

for (sys in systems) {
  for (hl in HARMONIZED_LAYERS) {
    genes_hl <- cof_present %>% filter(System == sys, HarmonizedLayer == hl) %>% pull(GeneSymbol)
    if (length(genes_hl) > 0) {
      col <- layer_score_colname(sys, hl)
      cof_scores[[col]] <- score_gene_layer(cof_z, genes_hl)
    }
  }
}

cat("\nSystems scored:", paste(systems, collapse = ", "), "\n")
cat("Harmonized layers scored per system (blank = layer absent for that system):\n")
print(
  cof_present %>%
    distinct(System, HarmonizedLayer) %>%
    mutate(Present = "x") %>%
    pivot_wider(names_from = HarmonizedLayer, values_from = Present, values_fill = "")
)


## ============================================================================
## 9. MISMATCH INDICES  (blueprint Section 7)
##    CUG_c = CAS_c - CUS_c   (Acquisition-Utilization Gap)
##    PAC_c = CPS_c - CAS_c   (Processing-Acquisition Compensation)
## ============================================================================

for (sys in systems) {
  cas_col <- layer_score_colname(sys, "CAS")
  cps_col <- layer_score_colname(sys, "CPS")
  cus_col <- layer_score_colname(sys, "CUS")

  cug_col <- paste0(sys, "_CUG")
  pac_col <- paste0(sys, "_PAC")

  if (all(c(cas_col, cus_col) %in% colnames(cof_scores))) {
    cof_scores[[cug_col]] <- cof_scores[[cas_col]] - cof_scores[[cus_col]]
  }
  if (all(c(cps_col, cas_col) %in% colnames(cof_scores))) {
    cof_scores[[pac_col]] <- cof_scores[[cps_col]] - cof_scores[[cas_col]]
  }
}


## ============================================================================
## 10. MERGE WITH IMMUNE / TAO DATA + AIPA-H
## ============================================================================

normalize_state <- function(x) sub(paste0("^", DISEASE_LABEL, "_"), "Disease_", as.character(x))

if (!DISEASE_LABEL %in% unique(as.character(final_df$Group))) {
  stop("DISEASE_LABEL '", DISEASE_LABEL, "' not found in final_df$Group. Found: ",
       paste(unique(as.character(final_df$Group)), collapse = ", "))
}
if (!any(grepl(paste0("^", DISEASE_LABEL, "_"), as.character(final_df$ImmuneState)))) {
  stop("No ImmuneState values start with '", DISEASE_LABEL, "_'. Check the main pipeline labels.")
}

cof_analysis <- final_df %>%
  mutate(
    Sample = as.character(Sample),
    ImmuneState = normalize_state(ImmuneState)
  ) %>%
  left_join(cof_scores, by = "Sample") %>%
  left_join(cof_gene_sample, by = "Sample")

gap_cols_available <- c(
  if (HAVE_GLOBAL_GAP) "Global_Gap",
  if (HAVE_CYTOSOLIC_GAP) "Cytosolic_Gap"
)

if (length(gap_cols_available) > 0) {
  cof_analysis <- cof_analysis %>%
    left_join(
      analysis_df %>%
        mutate(Sample = as.character(Sample)) %>%
        dplyr::select(Sample, all_of(gap_cols_available)),
      by = "Sample"
    )
}

required_cd4 <- c("TH1_z", "TH2_z", "TH17_z", "Tfh_z", "FOXP3_Treg_z", "Tr1_like_z")

if (all(required_cd4 %in% colnames(cof_analysis))) {
  cof_analysis <- cof_analysis %>%
    mutate(
      AIPA_H = (TH1_z + Tfh_z + FOXP3_Treg_z + Tr1_like_z) / 4 -
        (TH2_z + TH17_z) / 2
    )
} else {
  warning("Not all CD4 z-score columns found. AIPA_H not calculated.")
  cof_analysis$AIPA_H <- NA_real_
}


## ============================================================================
## 11. IMMUNE-STATE ORDER + ADAPTIVE/EFFECTOR POLES  (blueprint Section 4)
## ============================================================================

immune_order <- c(
  "Control", "Disease_TH1", "Disease_TH2", "Disease_TH17",
  "Disease_Tfh", "Disease_FOXP3_Treg", "Disease_Tr1_like"
)
immune_order <- immune_order[immune_order %in% unique(cof_analysis$ImmuneState)]

cof_analysis <- cof_analysis %>%
  mutate(ImmuneState = factor(ImmuneState, levels = immune_order))

cof_analysis <- cof_analysis %>%
  mutate(
    Pole = case_when(
      ImmuneState %in% c("Disease_TH1", "Disease_Tfh", "Disease_FOXP3_Treg", "Disease_Tr1_like") ~ "Adaptive",
      ImmuneState %in% c("Disease_TH2", "Disease_TH17") ~ "Effector",
      ImmuneState == "Control" ~ "Control",
      TRUE ~ NA_character_
    ),
    Pole = factor(Pole, levels = c("Control", "Effector", "Adaptive"))
  )

cat("\nImmune-state counts:\n"); print(table(cof_analysis$ImmuneState))
cat("\nPole counts:\n"); print(table(cof_analysis$Pole))


## ============================================================================
## 12. METRIC LIST (all CAS/CPS/CUS/CRS/CUG/PAC columns actually produced)
## ============================================================================

cof_metrics <- setdiff(colnames(cof_scores), "Sample")
cof_metrics <- cof_metrics[cof_metrics %in% colnames(cof_analysis)]

cat("\nTotal scored metrics (CAS/CPS/CUS/CRS/CUG/PAC across all systems):", length(cof_metrics), "\n")


## ============================================================================
## 13. GROUP SUMMARY
## ============================================================================

cof_group_summary <- cof_analysis %>%
  dplyr::select(Sample, ImmuneState, all_of(cof_metrics)) %>%
  pivot_longer(cols = all_of(cof_metrics), names_to = "Metric", values_to = "Score") %>%
  group_by(ImmuneState, Metric) %>%
  summarise(
    n = sum(!is.na(Score)),
    Mean = mean(Score, na.rm = TRUE),
    SD = sd(Score, na.rm = TRUE),
    SE = SD / sqrt(n),
    Median = median(Score, na.rm = TRUE),
    .groups = "drop"
  )


## ============================================================================
## 14. CONTROL VS EACH CD4 STATE  (blueprint 10.2 -- Wilcoxon + Cliff's delta + BH)
## ============================================================================

compare_to_control <- function(data, metric, state) {
  sub <- data %>% filter(ImmuneState %in% c("Control", state))
  control <- sub %>% filter(ImmuneState == "Control") %>% pull(all_of(metric))
  disease <- sub %>% filter(ImmuneState == state) %>% pull(all_of(metric))
  control <- control[!is.na(control)]
  disease <- disease[!is.na(disease)]

  if (length(control) < 2 || length(disease) < 2) {
    return(tibble(
      Metric = metric, State = state,
      N_Control = length(control), N_State = length(disease),
      Mean_Control = mean(control), Mean_State = mean(disease),
      Delta = NA_real_, p_raw = NA_real_, Cliff = NA_real_
    ))
  }

  tibble(
    Metric = metric, State = state,
    N_Control = length(control), N_State = length(disease),
    Mean_Control = mean(control), Mean_State = mean(disease),
    Delta = mean(disease) - mean(control),
    p_raw = suppressWarnings(wilcox.test(disease, control, exact = FALSE)$p.value),
    Cliff = suppressWarnings(effsize::cliff.delta(disease, control)$estimate)
  )
}

disease_states <- setdiff(immune_order, "Control")

cof_group_comparisons <- bind_rows(
  lapply(cof_metrics, function(metric) {
    bind_rows(lapply(disease_states, function(state) compare_to_control(cof_analysis, metric, state)))
  })
) %>%
  group_by(Metric) %>%
  mutate(p_adj_BH = p.adjust(p_raw, method = "BH")) %>%
  ungroup() %>%
  mutate(
    Signif = case_when(
      p_adj_BH < 0.001 ~ "***",
      p_adj_BH < 0.01  ~ "**",
      p_adj_BH < 0.05  ~ "*",
      TRUE             ~ ""
    )
  )


## ============================================================================
## 15. THREE-STATE POLE ANALYSIS (blueprint Section 4 + 10.5)
## ============================================================================
## The blueprint's three-state model requires three prespecified contrasts,
## not one:
##   1. Effector_vs_Control   -- TH2/TH17-dominant vs Control
##   2. Adaptive_vs_Control   -- TH1/Tfh/Treg/Tr1-like-dominant vs Control
##   3. Adaptive_vs_Effector  -- the direct polarized cofactor effect
##      (principal effect-size contrast)
## All three use the same Hedges g / Wilcoxon approach, computed here in one
## combined long table with a Contrast column, and BH-corrected separately
## within each contrast (so Effector_vs_Control's multiplicity correction
## doesn't borrow strength from Adaptive_vs_Effector's, etc.).
## ============================================================================

compare_groups_hedges <- function(data, metric, group_var, level_hi, level_lo) {
  sub <- data %>% filter(.data[[group_var]] %in% c(level_hi, level_lo))
  hi <- sub %>% filter(.data[[group_var]] == level_hi) %>% pull(all_of(metric))
  lo <- sub %>% filter(.data[[group_var]] == level_lo) %>% pull(all_of(metric))
  hi <- hi[!is.na(hi)]
  lo <- lo[!is.na(lo)]
  if (length(hi) < 2 || length(lo) < 2) return(NULL)

  hedges <- suppressWarnings(effsize::cohen.d(hi, lo, hedges.correction = TRUE, conf.level = 0.95))
  ci <- suppressWarnings(as.numeric(hedges$conf.int))
  if (length(ci) < 2) ci <- c(NA_real_, NA_real_)

  tibble(
    Metric = metric,
    Group_Hi = level_hi, Group_Lo = level_lo,
    N_Lo = length(lo), N_Hi = length(hi),
    Mean_Lo = mean(lo), Mean_Hi = mean(hi),
    Delta_Hi_minus_Lo = mean(hi) - mean(lo),
    Hedges_g = as.numeric(hedges$estimate),
    CI95_Low = ci[1], CI95_High = ci[2],
    Wilcox_p = suppressWarnings(wilcox.test(hi, lo, exact = FALSE)$p.value)
  )
}

pole_contrast_specs <- list(
  list(name = "Effector_vs_Control",  hi = "Effector", lo = "Control"),
  list(name = "Adaptive_vs_Control",  hi = "Adaptive", lo = "Control"),
  list(name = "Adaptive_vs_Effector", hi = "Adaptive", lo = "Effector")
)

cof_pole_results <- bind_rows(
  lapply(pole_contrast_specs, function(cs) {
    bind_rows(
      lapply(cof_metrics, function(m) compare_groups_hedges(cof_analysis, m, "Pole", cs$hi, cs$lo))
    ) %>% mutate(Contrast = cs$name)
  })
) %>%
  group_by(Contrast) %>%
  mutate(p_adj_BH = p.adjust(Wilcox_p, method = "BH")) %>%
  ungroup() %>%
  relocate(Contrast)

cat("\nPole contrasts computed:", paste(unique(cof_pole_results$Contrast), collapse = ", "), "\n")
cat("Rows per contrast:\n")
print(table(cof_pole_results$Contrast))


## ============================================================================
## 15a2. CAS/CUG ACQUISITION-IMBALANCE SCREEN (exploratory, not a formal test)
## ============================================================================
## Purpose: separate two biologically distinct claims that the Adaptive-vs-
## Effector contrast alone cannot distinguish:
##   (a) "cofactor acquisition (CAS) is reduced in ASD generally" -- would show
##       up as CAS significantly BELOW Control in BOTH poles, same direction
##   (b) "acquisition is polarization-linked, not ASD-general" -- would show
##       CAS moving in different directions (or only one pole differing from
##       Control), which is the pattern most systems showed in the
##       Adaptive-vs-Effector forest plots so far
##
## This does NOT test biochemical/serum cofactor deficiency -- no such
## measurement exists in this dataset. It tests whether the ACQUISITION
## (CAS) transcriptional layer is reduced relative to Control, independent of
## which CD4 pole a sample is in, and whether the acquisition-utilization gap
## (CUG) widens relative to Control -- the closest transcriptional proxy this
## pipeline can offer for "supply not keeping pace with demand". Both flags
## below are descriptive heuristics for prioritizing systems to look at, not
## corrected multi-part hypothesis tests -- p-values shown are the same
## per-contrast BH-adjusted values already computed in Section 15, reused
## here, not re-corrected for this specific screen.
## ============================================================================

extract_contrast_index <- function(index_short, contrast_name, g_col, p_col) {
  cof_pole_results %>%
    dplyr::filter(Contrast == contrast_name, grepl(paste0("_", index_short, "$"), Metric)) %>%
    dplyr::mutate(System = sub(paste0("_", index_short, "$"), "", Metric)) %>%
    transmute(System, !!g_col := Hedges_g, !!p_col := p_adj_BH)
}

cas_eff_vs_ctrl <- extract_contrast_index("CAS", "Effector_vs_Control", "CAS_Effector_g", "CAS_Effector_p")
cas_ada_vs_ctrl <- extract_contrast_index("CAS", "Adaptive_vs_Control", "CAS_Adaptive_g", "CAS_Adaptive_p")
cug_eff_vs_ctrl <- extract_contrast_index("CUG", "Effector_vs_Control", "CUG_Effector_g", "CUG_Effector_p")
cug_ada_vs_ctrl <- extract_contrast_index("CUG", "Adaptive_vs_Control", "CUG_Adaptive_g", "CUG_Adaptive_p")

cof_acquisition_screen <- cas_eff_vs_ctrl %>%
  full_join(cas_ada_vs_ctrl, by = "System") %>%
  full_join(cug_eff_vs_ctrl, by = "System") %>%
  full_join(cug_ada_vs_ctrl, by = "System") %>%
  dplyr::mutate(
    CAS_sign_consistent_across_poles = sign(CAS_Effector_g) == sign(CAS_Adaptive_g),
    CAS_reduced_in_both_poles = CAS_Effector_g < 0 & CAS_Adaptive_g < 0,
    CAS_reduced_both_poles_candidate =
      CAS_reduced_in_both_poles & (CAS_Effector_p < 0.05 | CAS_Adaptive_p < 0.05),
    CUG_widened_in_effector = CUG_Effector_g < 0 & CUG_Effector_p < 0.05,
    CUG_widened_in_adaptive = CUG_Adaptive_g < 0 & CUG_Adaptive_p < 0.05,
    CUG_imbalance_candidate = CUG_widened_in_effector | CUG_widened_in_adaptive
  ) %>%
  dplyr::arrange(dplyr::desc(CAS_reduced_both_poles_candidate), dplyr::desc(CUG_imbalance_candidate), System)

cat("\n============================================================\n")
cat("CAS/CUG ACQUISITION-IMBALANCE SCREEN (exploratory heuristic, see Section 15a2 comment)\n")
cat("============================================================\n")
cat("\nSystems where CAS is reduced vs Control in BOTH poles (candidate disease-wide acquisition-layer reduction):\n")
print(
  cof_acquisition_screen %>% dplyr::filter(CAS_reduced_both_poles_candidate) %>%
    dplyr::select(System, CAS_Effector_g, CAS_Effector_p, CAS_Adaptive_g, CAS_Adaptive_p),
  n = Inf
)
if (!any(cof_acquisition_screen$CAS_reduced_both_poles_candidate, na.rm = TRUE)) {
  cat("(none -- no system shows a consistent disease-general CAS reduction across both poles)\n")
}
cat("\nSystems with a widened acquisition-utilization gap (CUG) vs Control in either pole:\n")
print(
  cof_acquisition_screen %>% dplyr::filter(CUG_imbalance_candidate) %>%
    dplyr::select(System, CUG_Effector_g, CUG_Effector_p, CUG_Adaptive_g, CUG_Adaptive_p),
  n = Inf
)
if (!any(cof_acquisition_screen$CUG_imbalance_candidate, na.rm = TRUE)) {
  cat("(none -- no system shows a significantly widened CUG vs Control in either pole)\n")
}


## ============================================================================
## 15a3. PER-SAMPLE SUBGROUP SCREEN (individual heterogeneity within ASD)
## ============================================================================
## Rationale: group-level Hedges g (Section 15/15a2) tests whether ASD's MEAN
## differs from Control's mean. It cannot detect a scenario where most ASD
## children resemble Control but a distinguishable subset sits well below the
## Control range -- which is the more clinically relevant question behind
## "why do only some children respond to B12/folinic acid supplementation".
## This looks at individual-sample spread, not group means, for every system
## whose CAS layer showed a significant pole-vs-Control effect in Section
## 15a2 (data-driven target list, not hand-picked names).
##
## Method (descriptive, not a formal clustering/bimodality test):
##   - threshold = mean(Control) - 1.5 * SD(Control) for that system's CAS score
##   - an ASD sample below threshold is flagged Low_Acquisition
##   - Fligner-Killeen test (robust, base R, no new dependency) checks whether
##     ASD's variance exceeds Control's -- evidence of a subgroup rather than
##     a uniform shift, without asserting a specific number of clusters
##   - AIPA-H is compared between the Low_Acquisition subset and the rest of
##     ASD, to see whether the low-scoring subset concentrates in one pole
##
## This does NOT identify treatment responders and cannot -- this dataset has
## no treatment arm or outcome variable. It identifies ASD samples whose CAS
## transcript signature falls outside where Control samples fall: a
## mechanistic-consistency check for individual heterogeneity, not a
## response prediction.
## ============================================================================

cof_asd <- cof_analysis %>% dplyr::filter(Group == DISEASE_LABEL)  # needed here; also (re)defined in Section 16

# Direction matters here, not just significance: this screen is specifically about
# REDUCED acquisition-layer expression, so a significant INCREASE (e.g. Zinc
# CAS_Adaptive_g > 0) must not qualify -- it is a different biological pattern and
# the Control-mean-minus-1.5SD threshold below is meaningless for it (almost no
# samples would ever fall under a threshold on the wrong side of the shift).
subgroup_target_systems <- cof_acquisition_screen %>%
  dplyr::filter(
    (CAS_Effector_p < 0.05 & CAS_Effector_g < 0) |
    (CAS_Adaptive_p < 0.05 & CAS_Adaptive_g < 0)
  ) %>%
  dplyr::pull(System) %>% unique()

cof_control <- cof_analysis %>% dplyr::filter(Pole == "Control")

analyze_subgroup <- function(system) {
  col <- paste0(system, "_CAS")
  if (!col %in% colnames(cof_analysis)) return(NULL)

  control_vals <- cof_control[[col]]
  control_vals <- control_vals[!is.na(control_vals)]
  asd_vals_df <- cof_asd %>%
    dplyr::mutate(Score = .data[[col]]) %>%
    dplyr::select(Sample, Pole, AIPA_H, Score) %>%
    dplyr::filter(!is.na(Score))

  if (length(control_vals) < 3 || nrow(asd_vals_df) < 3) return(NULL)

  ctrl_mean <- mean(control_vals); ctrl_sd <- sd(control_vals)
  threshold <- ctrl_mean - 1.5 * ctrl_sd

  asd_vals_df <- asd_vals_df %>% dplyr::mutate(Low_Acquisition = Score < threshold)

  var_test_p <- tryCatch({
    grp <- factor(c(rep("Control", length(control_vals)), rep("Disease", nrow(asd_vals_df))))
    val <- c(control_vals, asd_vals_df$Score)
    fligner.test(val, grp)$p.value
  }, error = function(e) NA_real_)

  aipa_test_p <- tryCatch({
    if (length(unique(asd_vals_df$Low_Acquisition)) == 2 &&
        sum(asd_vals_df$Low_Acquisition) >= 2 && sum(!asd_vals_df$Low_Acquisition) >= 2) {
      wilcox.test(AIPA_H ~ Low_Acquisition, data = asd_vals_df)$p.value
    } else {
      NA_real_
    }
  }, error = function(e) NA_real_)

  tibble(
    System = system,
    N_Control = length(control_vals),
    N_Case = nrow(asd_vals_df),
    Control_Mean = ctrl_mean, Control_SD = ctrl_sd,
    Threshold_Low = threshold,
    N_Low_Acquisition = sum(asd_vals_df$Low_Acquisition),
    Pct_Low_Acquisition = round(100 * sum(asd_vals_df$Low_Acquisition) / nrow(asd_vals_df), 1),
    N_Low_in_Effector = sum(asd_vals_df$Low_Acquisition & asd_vals_df$Pole == "Effector", na.rm = TRUE),
    N_Low_in_Adaptive = sum(asd_vals_df$Low_Acquisition & asd_vals_df$Pole == "Adaptive", na.rm = TRUE),
    Variance_Ratio_Case_over_Control = var(asd_vals_df$Score) / var(control_vals),
    FlignerKilleen_p = var_test_p,
    AIPAH_LowVsRest_Wilcox_p = aipa_test_p
  )
}

cof_subgroup_screen <- bind_rows(lapply(subgroup_target_systems, analyze_subgroup))

cat("\n============================================================\n")
cat("PER-SAMPLE SUBGROUP SCREEN (individual heterogeneity within Disease)\n")
cat("============================================================\n")
if (nrow(cof_subgroup_screen) > 0) {
  print(cof_subgroup_screen, width = Inf)
} else {
  cat("(no systems qualified -- none had a significant CAS pole-vs-Control effect in Section 15a2)\n")
}



## ============================================================================
## 15b. METABOLIC REFERENCE TRAJECTORIES: TWO TAO VIEWS + TWO GAP VIEWS
## ============================================================================
## TAO-1 is the individual-sample tau_z value used in continuous associations.
## TAO-2 is the cohort-level polarized displacement of tau_z between Adaptive
## and Effector poles. It is NOT a second sample-level variable.
## GAP-1 = Global_Gap; GAP-2 = Cytosolic_Gap.
## These outputs are designed for later cross-disease comparison, where each
## cohort contributes its own Adaptive-vs-Effector metabolic displacement.
## ============================================================================

metabolic_reference_vars <- c("tau_z")
if (HAVE_GLOBAL_GAP) metabolic_reference_vars <- c(metabolic_reference_vars, "Global_Gap")
if (HAVE_CYTOSOLIC_GAP) metabolic_reference_vars <- c(metabolic_reference_vars, "Cytosolic_Gap")

metabolic_reference_summary <- cof_analysis %>%
  filter(!is.na(Pole)) %>%
  group_by(Pole) %>%
  summarise(
    across(
      all_of(metabolic_reference_vars),
      list(Mean = ~mean(.x, na.rm = TRUE), SD = ~sd(.x, na.rm = TRUE), N = ~sum(!is.na(.x))),
      .names = "{.col}_{.fn}"
    ),
    .groups = "drop"
  )

metabolic_reference_poles <- bind_rows(
  lapply(pole_contrast_specs, function(cs) {
    bind_rows(lapply(metabolic_reference_vars, function(m) {
      compare_groups_hedges(cof_analysis, m, "Pole", cs$hi, cs$lo)
    })) %>% mutate(Contrast = cs$name)
  })
) %>%
  group_by(Contrast) %>%
  mutate(p_adj_BH = p.adjust(Wilcox_p, method = "BH")) %>%
  ungroup() %>%
  relocate(Contrast)

metabolic_delta_Adaptive_vs_Effector <- metabolic_reference_poles %>%
  filter(Contrast == "Adaptive_vs_Effector") %>%
  mutate(
    Reference = case_when(
      Metric == "tau_z" ~ "TAO-2: Delta TAO (Adaptive - Effector)",
      Metric == "Global_Gap" ~ "GAP-1: Delta Global Gap (Adaptive - Effector)",
      Metric == "Cytosolic_Gap" ~ "GAP-2: Delta Cytosolic Gap (Adaptive - Effector)",
      TRUE ~ Metric
    )
  ) %>%
  transmute(
    Reference, Metric,
    N_Effector = N_Lo,
    N_Adaptive = N_Hi,
    Mean_Effector = Mean_Lo,
    Mean_Adaptive = Mean_Hi,
    Delta_Mean = Delta_Hi_minus_Lo,
    Hedges_g, CI95_Low, CI95_High, Wilcox_p, p_adj_BH
  )

TAO_delta_Adaptive_vs_Effector <- metabolic_delta_Adaptive_vs_Effector %>%
  filter(Metric == "tau_z")

cat("\nMetabolic reference pole effects (TAO + two gaps):\n")
print(metabolic_reference_poles, n = Inf, width = Inf)


## ============================================================================
## 16. CONTINUOUS ASSOCIATIONS (blueprint 10.3 -- Spearman primary, Pearson sensitivity)
## ============================================================================

continuous_targets <- c("tau_z", "AIPA_H")
if (HAVE_GLOBAL_GAP) continuous_targets <- c(continuous_targets, "Global_Gap")
if (HAVE_CYTOSOLIC_GAP) continuous_targets <- c(continuous_targets, "Cytosolic_Gap")

safe_cor <- function(data, x, y, method) {
  sub <- data %>% dplyr::select(all_of(c(x, y))) %>% drop_na()
  if (nrow(sub) < 3) {
    return(tibble(X = x, Y = y, Method = method, n = nrow(sub), rho = NA_real_, p_raw = NA_real_))
  }
  test <- suppressWarnings(cor.test(sub[[x]], sub[[y]], method = method, exact = FALSE))
  tibble(X = x, Y = y, Method = method, n = nrow(sub), rho = unname(test$estimate), p_raw = test$p.value)
}

## ASD only for biological association analysis
cof_asd <- cof_analysis %>% filter(Group == DISEASE_LABEL)

cof_correlations <- bind_rows(
  lapply(cof_metrics, function(metric) {
    bind_rows(
      lapply(continuous_targets, function(target) {
        bind_rows(
          safe_cor(cof_asd, target, metric, "spearman"),
          safe_cor(cof_asd, target, metric, "pearson")
        )
      })
    )
  })
) %>%
  group_by(X, Method) %>%
  mutate(p_adj_BH = p.adjust(p_raw, method = "BH")) %>%
  ungroup()


## ============================================================================
## 16b. POLE-SPECIFIC METABOLIC ASSOCIATIONS
##     Primary correction for cross-disease work:
##       1) Effector-pole TAO associations
##       2) Adaptive-pole TAO associations
##       3) Effector-pole Global Gap associations
##       4) Adaptive-pole Global Gap associations
##
## Rationale: pooling all ASD samples can mix two biologically distinct CD4-pole
## states and obscure state-specific coupling between metabolic demand/mismatch
## and cofactor architecture. AIPA-H remains analyzed across ASD as the continuous
## polarization coordinate, while TAO and Global Gap are additionally analyzed
## WITHIN each pole.
## ============================================================================

pole_specific_targets <- c("tau_z")
if (HAVE_GLOBAL_GAP) pole_specific_targets <- c(pole_specific_targets, "Global_Gap")

pole_specific_levels <- c("Effector", "Adaptive")

cof_pole_specific_correlations <- bind_rows(
  lapply(pole_specific_levels, function(pole_i) {
    dat_i <- cof_analysis %>% filter(Group == DISEASE_LABEL, Pole == pole_i)

    bind_rows(
      lapply(cof_metrics, function(metric) {
        bind_rows(
          lapply(pole_specific_targets, function(target) {
            bind_rows(
              safe_cor(dat_i, target, metric, "spearman"),
              safe_cor(dat_i, target, metric, "pearson")
            ) %>% mutate(Pole = pole_i)
          })
        )
      })
    )
  })
) %>%
  group_by(Pole, X, Method) %>%
  mutate(p_adj_BH = p.adjust(p_raw, method = "BH")) %>%
  ungroup() %>%
  relocate(Pole)

cat("\nPole-specific metabolic correlations computed for:\n")
print(table(cof_pole_specific_correlations$Pole, cof_pole_specific_correlations$X))


## ============================================================================
## 17. STAGED REGRESSION MODELS (blueprint 10.4)
##   Model 1:  Y_c = b0 + b1(AIPA-H) + b2(TAO) + b3(AIPA-H x TAO)
##   Model 2a: Y_c = b0 + b1(AIPA-H) + b2(Global_Gap) + b3(AIPA-H x Global_Gap)
##   Model 2b: Y_c = b0 + b1(AIPA-H) + b2(Cytosolic_Gap) + b3(AIPA-H x Cytosolic_Gap)
## Model 3 (restricted to selected primary modules + collinearity diagnostics)
## is intentionally NOT run automatically here -- blueprint 10.4 requires it
## to be restricted to a hand-picked set of primary modules, which is a
## decision for you to make once cross-cohort results are in, not something
## to auto-generate across all 20 systems.
## ============================================================================

run_interaction <- function(metric, moderator) {
  dat <- cof_asd %>% dplyr::select(all_of(c(metric, "AIPA_H", moderator))) %>% drop_na()
  if (nrow(dat) < 5) return(NULL)

  formula_text <- paste0("`", metric, "` ~ AIPA_H * ", moderator)
  fit <- lm(as.formula(formula_text), data = dat)

  coef_df <- summary(fit)$coefficients %>% as.data.frame() %>% rownames_to_column("Term")
  colnames(coef_df) <- c("Term", "Estimate", "SE", "t_value", "p_raw")

  coef_df %>% mutate(Metric = metric, Moderator = moderator, N = nrow(dat)) %>% relocate(Metric, Moderator, N)
}

cof_interactions_tao <- bind_rows(lapply(cof_metrics, run_interaction, moderator = "tau_z"))

cof_interactions_global_gap <- if (HAVE_GLOBAL_GAP) {
  bind_rows(lapply(cof_metrics, run_interaction, moderator = "Global_Gap"))
} else {
  tibble()
}

cof_interactions_cytosolic_gap <- if (HAVE_CYTOSOLIC_GAP) {
  bind_rows(lapply(cof_metrics, run_interaction, moderator = "Cytosolic_Gap"))
} else {
  tibble()
}

cof_interactions <- bind_rows(
  cof_interactions_tao,
  cof_interactions_global_gap,
  cof_interactions_cytosolic_gap
)

if (nrow(cof_interactions) > 0) {
  cof_interactions <- cof_interactions %>%
    group_by(Term, Moderator) %>%
    mutate(p_adj_BH = p.adjust(p_raw, method = "BH")) %>%
    ungroup()
}


## ============================================================================
## 17b. AIPA / TAO / GLOBAL-GAP GENE-OVERLAP AUDIT + EXCLUSION SENSITIVITY
## ============================================================================
## Purpose:
##   identify cofactor genes that are also embedded in the construction of
##   AIPA/CD4, TAO, or Global-Gap-related metabolic modules. Primary results use
##   the full frozen modules. This section generates a second, overlap-excluded
##   sensitivity analysis to test whether the same architecture survives after
##   removing mathematically shared genes.
##
## The detector uses (1) common gene-set object names if they exist in the active
## R session, (2) gene-like columns in those objects, and (3) annotation columns
## in full_annot whose names contain the prespecified keywords. Manual gene
## vectors can be added below if the main pipeline uses different object names.
## ============================================================================

AIPA_GENES_MANUAL <- character(0)
TAO_GENES_MANUAL  <- character(0)
GAP_GENES_MANUAL  <- character(0)

normalize_symbols <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x <- x[!is.na(x) & nzchar(x)]
  unique(x)
}

collect_symbols_from_object <- function(obj_name) {
  if (!exists(obj_name, inherits = TRUE)) return(character(0))
  obj <- get(obj_name, inherits = TRUE)
  out <- character(0)

  if (is.character(obj)) out <- c(out, obj, names(obj))

  if (is.list(obj) && !is.data.frame(obj)) {
    out <- c(out, unlist(lapply(obj, function(z) {
      if (is.character(z)) c(z, names(z)) else character(0)
    }), use.names = FALSE))
  }

  if (is.data.frame(obj)) {
    gene_cols <- grep("gene|symbol", names(obj), ignore.case = TRUE, value = TRUE)
    if (length(gene_cols) > 0) {
      out <- c(out, unlist(obj[gene_cols], use.names = FALSE))
    }
  }

  normalize_symbols(out)
}

collect_from_object_names <- function(object_names) {
  normalize_symbols(unlist(lapply(object_names, collect_symbols_from_object), use.names = FALSE))
}

collect_from_annotation <- function(df, keyword_regex) {
  if (!"GeneSymbol" %in% names(df)) return(character(0))
  candidate_cols <- grep(keyword_regex, names(df), ignore.case = TRUE, value = TRUE)
  candidate_cols <- setdiff(candidate_cols, "GeneSymbol")
  if (length(candidate_cols) == 0) return(character(0))

  keep <- rep(FALSE, nrow(df))
  for (cc in candidate_cols) {
    v <- df[[cc]]
    if (is.logical(v)) {
      keep <- keep | (!is.na(v) & v)
    } else if (is.numeric(v)) {
      keep <- keep | (!is.na(v) & v != 0)
    } else {
      vv <- trimws(as.character(v))
      keep <- keep | (!is.na(vv) & nzchar(vv) & !tolower(vv) %in% c("0", "false", "no", "none", "na"))
    }
  }
  normalize_symbols(df$GeneSymbol[keep])
}

AIPA_OBJECT_NAMES <- c(
  "AIPA_genes", "CD4_genes", "cd4_genes", "TH1_genes", "TH2_genes",
  "TH17_genes", "Tfh_genes", "FOXP3_Treg_genes", "Treg_genes",
  "Tr1_like_genes", "Tr1_genes"
)
TAO_OBJECT_NAMES <- c(
  "TAO_genes", "tao_genes", "tau_genes", "TAO_gene_set", "tau_gene_set",
  "Warburg_genes", "OXPHOS_genes", "TCA_genes", "FAO_genes", "mSLP_genes",
  "PSA_genes", "Acute_Inflammation_genes"
)
GAP_OBJECT_NAMES <- c(
  "Global_Gap_genes", "global_gap_genes", "CECR_genes", "MECR_genes",
  "Cytosolic_Gap_genes", "Warburg_Gap_genes", "execution_genes"
)

AIPA_OVERLAP_GENES <- unique(c(
  AIPA_GENES_MANUAL,
  collect_from_object_names(AIPA_OBJECT_NAMES),
  collect_from_annotation(full_annot, "AIPA|CD4|TH1|TH2|TH17|Tfh|Treg|Tr1")
))
TAO_OVERLAP_GENES <- unique(c(
  TAO_GENES_MANUAL,
  collect_from_object_names(TAO_OBJECT_NAMES),
  collect_from_annotation(full_annot, "TAO|tau|Warburg|OXPHOS|TCA|FAO|mSLP|PSA|Acute")
))
GAP_OVERLAP_GENES <- unique(c(
  GAP_GENES_MANUAL,
  collect_from_object_names(GAP_OBJECT_NAMES),
  collect_from_annotation(full_annot, "Global.?Gap|Cytosolic.?Gap|Warburg.?Gap|CECR|MECR|execution")
))

cofactor_overlap_audit <- cof_map %>%
  mutate(
    AIPA_overlap = GeneSymbol %in% AIPA_OVERLAP_GENES,
    TAO_overlap = GeneSymbol %in% TAO_OVERLAP_GENES,
    GlobalGap_overlap = GeneSymbol %in% GAP_OVERLAP_GENES,
    Any_model_overlap = AIPA_overlap | TAO_overlap | GlobalGap_overlap
  )

cat("\nGene-overlap audit:\n")
cat("  AIPA/CD4 overlap genes detected:", sum(cofactor_overlap_audit$AIPA_overlap, na.rm = TRUE), "\n")
cat("  TAO overlap genes detected:", sum(cofactor_overlap_audit$TAO_overlap, na.rm = TRUE), "\n")
cat("  Global-Gap component overlap genes detected:", sum(cofactor_overlap_audit$GlobalGap_overlap, na.rm = TRUE), "\n")
cat("  Any overlap:", sum(cofactor_overlap_audit$Any_model_overlap, na.rm = TRUE), "\n")
if (length(AIPA_OVERLAP_GENES) == 0) warning("No AIPA gene-set source detected automatically; populate AIPA_GENES_MANUAL if needed.")
if (length(TAO_OVERLAP_GENES) == 0) warning("No TAO gene-set source detected automatically; populate TAO_GENES_MANUAL if needed.")
if (HAVE_GLOBAL_GAP && length(GAP_OVERLAP_GENES) == 0) warning("No Global-Gap component gene-set source detected automatically; populate GAP_GENES_MANUAL if needed.")

## Build overlap-excluded modules. These are sensitivity scores only; they do not
## replace the frozen primary modules.
cof_present_noov <- cofactor_overlap_audit %>%
  filter(Present_Platform, !Any_model_overlap)

cof_noov_coverage <- cof_map %>%
  left_join(
    cofactor_overlap_audit %>% dplyr::select(System, RawLayer, HarmonizedLayer, GeneSymbol, Any_model_overlap),
    by = c("System", "RawLayer", "HarmonizedLayer", "GeneSymbol")
  ) %>%
  group_by(System, HarmonizedLayer) %>%
  summarise(
    N_primary_present = sum(Present_Platform),
    N_nonoverlap_present = sum(Present_Platform & !Any_model_overlap, na.rm = TRUE),
    Retained_percent = ifelse(N_primary_present > 0, 100 * N_nonoverlap_present / N_primary_present, NA_real_),
    .groups = "drop"
  )

cof_scores_noov <- tibble(Sample = colnames(cof_z))
for (sys in unique(cof_present_noov$System)) {
  for (hl in HARMONIZED_LAYERS) {
    genes_hl <- cof_present_noov %>% filter(System == sys, HarmonizedLayer == hl) %>% pull(GeneSymbol)
    if (length(genes_hl) > 0) {
      cof_scores_noov[[layer_score_colname(sys, hl)]] <- score_gene_layer(cof_z, genes_hl)
    }
  }
}
for (sys in unique(cof_present_noov$System)) {
  cas_col <- layer_score_colname(sys, "CAS")
  cps_col <- layer_score_colname(sys, "CPS")
  cus_col <- layer_score_colname(sys, "CUS")
  if (all(c(cas_col, cus_col) %in% colnames(cof_scores_noov))) {
    cof_scores_noov[[paste0(sys, "_CUG")]] <- cof_scores_noov[[cas_col]] - cof_scores_noov[[cus_col]]
  }
  if (all(c(cps_col, cas_col) %in% colnames(cof_scores_noov))) {
    cof_scores_noov[[paste0(sys, "_PAC")]] <- cof_scores_noov[[cps_col]] - cof_scores_noov[[cas_col]]
  }
}

cof_analysis_noov <- final_df %>%
  mutate(Sample = as.character(Sample), ImmuneState = normalize_state(ImmuneState)) %>%
  left_join(cof_scores_noov, by = "Sample")
if (length(gap_cols_available) > 0) {
  cof_analysis_noov <- cof_analysis_noov %>%
    left_join(
      analysis_df %>%
        mutate(Sample = as.character(Sample)) %>%
        dplyr::select(Sample, all_of(gap_cols_available)),
      by = "Sample"
    )
}
if (all(required_cd4 %in% colnames(cof_analysis_noov))) {
  cof_analysis_noov <- cof_analysis_noov %>%
    mutate(AIPA_H = (TH1_z + Tfh_z + FOXP3_Treg_z + Tr1_like_z) / 4 - (TH2_z + TH17_z) / 2)
} else {
  cof_analysis_noov$AIPA_H <- NA_real_
}
cof_analysis_noov <- cof_analysis_noov %>%
  mutate(
    ImmuneState = factor(ImmuneState, levels = immune_order),
    Pole = case_when(
      ImmuneState %in% c("Disease_TH1", "Disease_Tfh", "Disease_FOXP3_Treg", "Disease_Tr1_like") ~ "Adaptive",
      ImmuneState %in% c("Disease_TH2", "Disease_TH17") ~ "Effector",
      ImmuneState == "Control" ~ "Control",
      TRUE ~ NA_character_
    ),
    Pole = factor(Pole, levels = c("Control", "Effector", "Adaptive"))
  )

cof_metrics_noov <- setdiff(colnames(cof_scores_noov), "Sample")

overlap_sensitivity_poles <- bind_rows(
  lapply(pole_contrast_specs, function(cs) {
    bind_rows(lapply(cof_metrics_noov, function(m) {
      compare_groups_hedges(cof_analysis_noov, m, "Pole", cs$hi, cs$lo)
    })) %>% mutate(Contrast = cs$name)
  })
) %>%
  group_by(Contrast) %>%
  mutate(p_adj_BH = p.adjust(Wilcox_p, method = "BH")) %>%
  ungroup() %>%
  relocate(Contrast)

cof_asd_noov <- cof_analysis_noov %>% filter(Group == DISEASE_LABEL)
overlap_sensitivity_correlations <- bind_rows(
  lapply(cof_metrics_noov, function(metric) {
    bind_rows(lapply(continuous_targets, function(target) {
      bind_rows(
        safe_cor(cof_asd_noov, target, metric, "spearman"),
        safe_cor(cof_asd_noov, target, metric, "pearson")
      )
    }))
  })
) %>%
  group_by(X, Method) %>%
  mutate(p_adj_BH = p.adjust(p_raw, method = "BH")) %>%
  ungroup()

## Direct primary-vs-sensitivity directional check for the principal contrast.
overlap_direction_check <- cof_pole_results %>%
  filter(Contrast == "Adaptive_vs_Effector") %>%
  dplyr::select(Metric, Primary_g = Hedges_g, Primary_FDR = p_adj_BH) %>%
  inner_join(
    overlap_sensitivity_poles %>%
      filter(Contrast == "Adaptive_vs_Effector") %>%
      dplyr::select(Metric, NoOverlap_g = Hedges_g, NoOverlap_FDR = p_adj_BH),
    by = "Metric"
  ) %>%
  mutate(
    Direction_preserved = sign(Primary_g) == sign(NoOverlap_g),
    Delta_g = NoOverlap_g - Primary_g
  )

cat("\nOverlap-excluded sensitivity: principal Adaptive-vs-Effector direction preserved in ",
    sum(overlap_direction_check$Direction_preserved, na.rm = TRUE), "/",
    nrow(overlap_direction_check), " available metrics.\n", sep = "")


## ============================================================================
## 18. FIGURE THEME
## ============================================================================

theme_cof <- theme_minimal(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 40, hjust = 1),
    plot.title = element_text(face = "bold"),
    strip.text = element_text(face = "bold"),
    legend.position = "top"
  )


## ============================================================================
## FIGURE 1: coverage heatmap by System x HarmonizedLayer (blueprint Figure 1)
## ============================================================================

p_coverage <- ggplot(cof_coverage, aes(x = HarmonizedLayer, y = System, fill = Coverage_percent)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = paste0(Coverage_percent, "%")), size = 3.2) +
  scale_fill_gradient2(
    low = "#B2182B", mid = "white", high = "#2166AC",
    midpoint = COVERAGE_THRESHOLD, limits = c(0, 100), name = "Coverage %"
  ) +
  labs(
    title = "Platform gene coverage by cofactor system and harmonized layer",
    subtitle = paste0(paste0(PLATFORM, " | threshold = "), COVERAGE_THRESHOLD, "%"),
    x = NULL, y = NULL
  ) +
  theme_cof

ggsave(file.path(COF_OUTDIR, "Figure1_Coverage_Heatmap.png"), p_coverage,
       width = 8, height = 7, dpi = 350, bg = "white")


## ============================================================================
## FIGURE 2 (blueprint numbering): three-state trajectory by primary layer
## IMPORTANT: derived indices CUG/PAC are NOT averaged back into the system score.
## Each harmonized layer is shown separately to avoid mathematical double-counting.
## ============================================================================

if (nrow(cof_pole_results) > 0) {

  trajectory_layers <- cof_pole_results %>%
    filter(grepl("_(CAS|CPS|CUS|CRS)$", Metric)) %>%
    mutate(
      System = sub("_(CAS|CPS|CUS|CRS)$", "", Metric),
      Layer = sub("^.*_(CAS|CPS|CUS|CRS)$", "\\1", Metric),
      Contrast = factor(Contrast, levels = c("Effector_vs_Control", "Adaptive_vs_Control", "Adaptive_vs_Effector"))
    )

  p_trajectory <- ggplot(trajectory_layers, aes(x = Contrast, y = System, fill = Hedges_g)) +
    geom_tile(color = "white", linewidth = 0.35) +
    geom_text(aes(label = sprintf("%.2f", Hedges_g)), size = 2.5) +
    facet_wrap(~Layer, nrow = 1) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, name = "Hedges g") +
    labs(
      title = "Three-state cofactor trajectory by harmonized layer",
      subtitle = paste0(PLATFORM, " | CAS/CPS/CUS/CRS shown separately; CUG/PAC excluded from averaging"),
      x = NULL, y = NULL
    ) +
    theme_cof +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8))

  ggsave(file.path(COF_OUTDIR, "Figure2_ThreeState_Trajectory_ByLayer.png"), p_trajectory,
         width = 13, height = 7.5, dpi = 350, bg = "white")
}


## ============================================================================
## FIGURE 3 (blueprint numbering): forest plots, one per pole contrast
## (Effector vs Control, Adaptive vs Control, Adaptive vs Effector)
## ============================================================================

make_forest_plot <- function(contrast_name, x_label, file_suffix) {
  fdf <- cof_pole_results %>%
    filter(Contrast == contrast_name) %>%
    mutate(Signif = p_adj_BH < 0.05) %>%
    arrange(Hedges_g)

  if (nrow(fdf) == 0) return(invisible(NULL))

  fdf$Metric <- factor(fdf$Metric, levels = fdf$Metric)

  p <- ggplot(fdf, aes(x = Hedges_g, y = Metric, color = Signif)) +
    geom_vline(xintercept = 0, linetype = 2) +
    geom_segment(aes(x = CI95_Low, xend = CI95_High, yend = Metric), linewidth = 0.55, na.rm = TRUE) +
    geom_point(size = 2.2) +
    scale_color_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "grey50"),
                        name = "FDR < 0.05") +
    labs(
      title = paste0(gsub("_", " ", contrast_name), ": Hedges g across all cofactor metrics"),
      subtitle = paste0(PLATFORM),
      x = x_label, y = NULL
    ) +
    theme_cof +
    theme(axis.text.y = element_text(size = 6))

  ggsave(file.path(COF_OUTDIR, paste0("Figure3", file_suffix, ".png")), p,
         width = 8.5, height = max(6, 0.16 * nrow(fdf)), dpi = 350, bg = "white")
}

make_forest_plot("Effector_vs_Control",  "Hedges g (Effector - Control)",  "a_Forest_Effector_vs_Control")
make_forest_plot("Adaptive_vs_Control",  "Hedges g (Adaptive - Control)",  "b_Forest_Adaptive_vs_Control")
make_forest_plot("Adaptive_vs_Effector", "Hedges g (Adaptive - Effector)", "c_Forest_Adaptive_vs_Effector")


## ============================================================================
## FIGURE 4 (blueprint numbering): CUG/PAC cross-metric map, one per contrast
## ============================================================================

make_cug_pac_map <- function(contrast_name, subtitle_label, file_suffix) {
  cug_pac_df <- cof_pole_results %>%
    filter(Contrast == contrast_name, grepl("_(CUG|PAC)$", Metric)) %>%
    mutate(
      System = sub("_(CUG|PAC)$", "", Metric),
      Index  = sub("^.*_", "", Metric)
    )

  if (nrow(cug_pac_df) == 0) return(invisible(NULL))

  p <- ggplot(cug_pac_df, aes(x = Index, y = System, fill = Hedges_g)) +
    geom_tile(color = "white", linewidth = 0.4) +
    geom_text(aes(label = ifelse(p_adj_BH < 0.05, sprintf("%.2f*", Hedges_g), sprintf("%.2f", Hedges_g))), size = 3) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, name = "Hedges g") +
    labs(
      title = paste0("CUG / PAC cross-system map (", subtitle_label, ")"),
      subtitle = paste0(PLATFORM, " | * = FDR < 0.05"),
      x = NULL, y = NULL
    ) +
    theme_cof

  ggsave(file.path(COF_OUTDIR, paste0("Figure4", file_suffix, ".png")), p,
         width = 6.5, height = 7, dpi = 350, bg = "white")
}

make_cug_pac_map("Effector_vs_Control",  "Effector vs Control",  "a_CUG_PAC_Effector_vs_Control")
make_cug_pac_map("Adaptive_vs_Control",  "Adaptive vs Control",  "b_CUG_PAC_Adaptive_vs_Control")
make_cug_pac_map("Adaptive_vs_Effector", "Adaptive vs Effector", "c_CUG_PAC_Adaptive_vs_Effector")


## ============================================================================
## FIGURE 5-8: continuous and pole-specific metabolic associations
##
## Figure 5: AIPA-H across all ASD samples (continuous polarization coordinate)
## Figure 6a: Effector-pole TAO associations
## Figure 6b: Adaptive-pole TAO associations
## Figure 7a: Effector-pole Global Gap associations
## Figure 7b: Adaptive-pole Global Gap associations
## Figure 8: Cytosolic Gap across all ASD samples (exploratory secondary gap)
## ============================================================================

make_corr_heatmap <- function(target, title_label, subtitle_extra, file_name) {
  plot_df <- cof_correlations %>%
    filter(X == target, Method == "spearman") %>%
    mutate(
      System = sub("_(CAS|CPS|CUS|CRS|CUG|PAC)$", "", Y),
      Layer  = sub("^.*_", "", Y)
    )

  if (nrow(plot_df) == 0) return(invisible(NULL))

  p <- ggplot(plot_df, aes(x = Layer, y = System, fill = rho)) +
    geom_tile(color = "white", linewidth = 0.4) +
    geom_text(aes(label = ifelse(p_adj_BH < 0.05, sprintf("%.2f*", rho), sprintf("%.2f", rho))), size = 3) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, name = "Spearman rho") +
    labs(
      title = title_label,
      subtitle = paste0(paste0("Disease samples | ", PLATFORM, " | * = FDR < 0.05"), subtitle_extra),
      x = NULL, y = NULL
    ) +
    theme_cof

  ggsave(filename = file.path(COF_OUTDIR, file_name), plot = p,
         width = 8, height = 7, dpi = 350, bg = "white")
}

make_pole_corr_heatmap <- function(pole_name, target, title_label, file_name) {
  plot_df <- cof_pole_specific_correlations %>%
    filter(Pole == pole_name, X == target, Method == "spearman") %>%
    mutate(
      System = sub("_(CAS|CPS|CUS|CRS|CUG|PAC)$", "", Y),
      Layer  = sub("^.*_", "", Y)
    )

  if (nrow(plot_df) == 0) return(invisible(NULL))

  p <- ggplot(plot_df, aes(x = Layer, y = System, fill = rho)) +
    geom_tile(color = "white", linewidth = 0.4) +
    geom_text(
      aes(label = ifelse(p_adj_BH < 0.05, sprintf("%.2f*", rho), sprintf("%.2f", rho))),
      size = 3
    ) +
    scale_fill_gradient2(
      low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
      limits = c(-1, 1), name = "Spearman rho"
    ) +
    labs(
      title = title_label,
      subtitle = paste0(paste0("Disease samples | ", PLATFORM, " | "), pole_name, " pole only | * = FDR < 0.05"),
      x = NULL, y = NULL
    ) +
    theme_cof

  ggsave(filename = file.path(COF_OUTDIR, file_name), plot = p,
         width = 8, height = 7, dpi = 350, bg = "white")
}

## AIPA-H remains a whole-ASD continuous polarization analysis.
make_corr_heatmap(
  "AIPA_H",
  "AIPA-H associations with cofactor architecture",
  "",
  "Figure5_AIPAH_Associations.png"
)

## PRIMARY TAO analyses -- separated by CD4 pole.
make_pole_corr_heatmap(
  "Effector", "tau_z",
  "Effector-pole TAO associations with cofactor architecture",
  "Figure6a_Effector_TAO_Associations.png"
)
make_pole_corr_heatmap(
  "Adaptive", "tau_z",
  "Adaptive-pole TAO associations with cofactor architecture",
  "Figure6b_Adaptive_TAO_Associations.png"
)

## PRIMARY GLOBAL GAP analyses -- separated by CD4 pole.
if (HAVE_GLOBAL_GAP) {
  make_pole_corr_heatmap(
    "Effector", "Global_Gap",
    "Effector-pole Global Gap associations with cofactor architecture",
    "Figure7a_Effector_GlobalGap_Associations.png"
  )
  make_pole_corr_heatmap(
    "Adaptive", "Global_Gap",
    "Adaptive-pole Global Gap associations with cofactor architecture",
    "Figure7b_Adaptive_GlobalGap_Associations.png"
  )
}

## Cytosolic Gap retained as a secondary whole-ASD analysis.
if (HAVE_CYTOSOLIC_GAP) {
  make_corr_heatmap(
    "Cytosolic_Gap",
    "Cytosolic Gap associations with cofactor architecture",
    "",
    "Figure8_CytosolicGap_Associations.png"
  )
}

## Metabolic-reference trajectory figure: TAO + the two prespecified gaps.
met_ref_long <- cof_analysis %>%
  filter(!is.na(Pole)) %>%
  dplyr::select(Pole, all_of(metabolic_reference_vars)) %>%
  pivot_longer(-Pole, names_to = "Metric", values_to = "Value") %>%
  group_by(Metric, Pole) %>%
  summarise(
    Mean = mean(Value, na.rm = TRUE),
    SE = sd(Value, na.rm = TRUE) / sqrt(sum(!is.na(Value))),
    .groups = "drop"
  )

p_metabolic_reference <- ggplot(
  met_ref_long,
  aes(x = Pole, y = Mean, group = Metric, linetype = Metric, shape = Metric)
) +
  geom_hline(yintercept = 0, linetype = 3) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 2.5) +
  geom_errorbar(aes(ymin = Mean - 1.96 * SE, ymax = Mean + 1.96 * SE), width = 0.08) +
  labs(
    title = "Metabolic reference trajectories across CD4-pole states",
    subtitle = paste0(PLATFORM, " | TAO-1 (tau_z), Global Gap, Cytosolic Gap"),
    x = NULL, y = "Mean standardized score", linetype = NULL, shape = NULL
  ) +
  theme_cof

ggsave(
  filename = file.path(COF_OUTDIR, "Figure9_Metabolic_Reference_Trajectories.png"),
  plot = p_metabolic_reference, width = 8, height = 6, dpi = 350, bg = "white"
)


## ============================================================================
## FIGURE 10: CAS/CUG acquisition-imbalance screen (Section 15a2)
## Four columns: CAS vs Control in each pole, CUG vs Control in each pole.
## Positive = higher than Control. Negative CAS = reduced acquisition.
## Negative CUG = wider acquisition-utilization gap (execution outrunning
## acquisition) relative to Control.
## ============================================================================

if (nrow(cof_acquisition_screen) > 0) {

  acq_plot_df <- cof_acquisition_screen %>%
    dplyr::select(System,
                   CAS_Effector_g, CAS_Adaptive_g,
                   CUG_Effector_g, CUG_Adaptive_g,
                   CAS_Effector_p, CAS_Adaptive_p,
                   CUG_Effector_p, CUG_Adaptive_p) %>%
    pivot_longer(
      cols = -System,
      names_to = c("Index", "Pole", ".value"),
      names_pattern = "(CAS|CUG)_(Effector|Adaptive)_(g|p)"
    ) %>%
    dplyr::mutate(
      Panel = factor(paste0(Index, "_vs_Control"),
                     levels = c("CAS_vs_Control", "CUG_vs_Control")),
      Pole = factor(Pole, levels = c("Effector", "Adaptive")),
      System = factor(System, levels = cofactor_display_order)
    )

  p_acq_screen <- ggplot(acq_plot_df, aes(x = Pole, y = System, fill = g)) +
    geom_tile(color = "white", linewidth = 0.35) +
    geom_text(aes(label = ifelse(p < 0.05, sprintf("%.2f*", g), sprintf("%.2f", g))), size = 2.8) +
    facet_wrap(~Panel) +
    scale_y_discrete(limits = rev(cofactor_display_order), drop = FALSE) +
    scale_fill_gradient2(low = "#B2182B", mid = "white", high = "#2166AC", midpoint = 0,
                          name = "Hedges g\n(vs Control)") +
    labs(
      title = "CAS/CUG acquisition-imbalance screen",
      subtitle = paste0(PLATFORM, " | negative CAS = reduced acquisition vs Control | negative CUG = wider gap vs Control | * = FDR < 0.05"),
      x = NULL, y = NULL
    ) +
    theme_cof

  ggsave(file.path(COF_OUTDIR, "Figure10_Acquisition_Imbalance_Screen.png"), p_acq_screen,
         width = 9, height = 7, dpi = 350, bg = "white")
}


## ============================================================================
## FIGURE 11: per-sample CAS distributions, Control vs ASD (Section 15a3)
## Shows the individual-level spread behind the subgroup screen -- whether
## ASD looks like a shifted-but-uniform group, or Control-like-majority plus
## a distinguishable low-scoring subset.
## ============================================================================

if (nrow(cof_subgroup_screen) > 0) {

  subgroup_plot_df <- bind_rows(lapply(subgroup_target_systems, function(system) {
    col <- paste0(system, "_CAS")
    if (!col %in% colnames(cof_analysis)) return(NULL)
    cof_analysis %>%
      dplyr::filter(!is.na(.data[[col]]), Pole %in% c("Control", "Effector", "Adaptive")) %>%
      transmute(
        Sample, System = system, Score = .data[[col]],
        Group2 = ifelse(Pole == "Control", "Control", DISEASE_LABEL)
      )
  })) %>%
    dplyr::mutate(
      System = factor(System, levels = cofactor_display_order)
    )

  if (nrow(subgroup_plot_df) > 0) {

    threshold_df <- cof_subgroup_screen %>%
      dplyr::select(System, Threshold_Low) %>%
      dplyr::mutate(
        System = factor(System, levels = cofactor_display_order)
      )

    p_subgroup <- ggplot(subgroup_plot_df, aes(x = Score, fill = Group2)) +
      geom_density(alpha = 0.45, color = NA) +
      geom_rug(aes(color = Group2), alpha = 0.6, sides = "b") +
      geom_vline(data = threshold_df, aes(xintercept = Threshold_Low), linetype = 2) +
      facet_wrap(~System, scales = "free", ncol = 2) +
      scale_fill_manual(values = setNames(c("grey60", "#B2182B"), c("Control", DISEASE_LABEL))) +
      scale_color_manual(values = setNames(c("grey60", "#B2182B"), c("Control", DISEASE_LABEL)), guide = "none") +
      labs(
        title = "Per-sample CAS distributions: Control vs Disease",
        subtitle = paste0(PLATFORM, " | dashed line = Control mean - 1.5 SD | systems with significant CAS pole-vs-Control effect only"),
        x = "CAS score (z-standardized)", y = "Density", fill = NULL
      ) +
      theme_cof

    ggsave(
      file.path(COF_OUTDIR, "Figure11_Subgroup_Distributions.png"), p_subgroup,
      width = 9, height = max(4, 2.2 * ceiling(length(subgroup_target_systems) / 2)),
      dpi = 350, bg = "white"
    )
  }
}




## ============================================================================
## 18b. v3.1 ADDITIONS
##   A. Per-gene ASD vs Control (means, SD, log2 difference, limma, Wilcoxon,
##      Hedges g, BH)
##   B. Per-gene pole contrasts (TH1/Tfh/FOXP3-Treg/Tr1-like, TH2/TH17, Control)
##   C. Compartment-resolved scores (Cytosolic / Mitochondrial / Nuclear) per
##      system and across systems, a Mito-minus-Cyto balance index, pole
##      contrasts and AIPA-H associations
##   D. Core-only sensitivity (Tier == Core) for the primary layer scores
##   E. Shared-gene audit (genes scored in >1 system)
## ============================================================================

cat("\n============================================================\n")
cat("v3.1 ADDITIONS: per-gene statistics, compartments, sensitivity\n")
cat("============================================================\n")

cof_analysis <- cof_analysis %>%
  mutate(Group2 = factor(ifelse(ImmuneState == "Control", "Control", "Disease"),
                         levels = c("Control", "Disease")))

pole_samples <- cof_analysis %>%
  filter(!is.na(Pole)) %>%
  mutate(Sample = as.character(Sample)) %>%
  filter(Sample %in% colnames(logcpm_full))

cat("Samples used for per-gene tests:", nrow(pole_samples),
    "(Control =", sum(pole_samples$Group2 == "Control"),
    ", Disease =", sum(pole_samples$Group2 == "Disease"), ")\n")

## gene -> system membership, collapsed (a gene can belong to several systems)
gene_membership <- cof_present %>%
  group_by(GeneSymbol, ENSG) %>%
  summarise(
    N_systems = n_distinct(System),
    Systems = paste(unique(System), collapse = "; "),
    Layers = paste(unique(paste0(System, ":", HarmonizedLayer)), collapse = "; "),
    Compartments = paste(unique(Compartment), collapse = "; "),
    Tiers = paste(unique(Tier), collapse = "; "),
    .groups = "drop"
  )

## ---------------------------------------------------------------------------
## A + B. limma fitted on the FULL expression matrix (genome-wide variance
## moderation), then the cofactor genes are extracted. Two FDRs are reported:
##   FDR_genome   = BH across all genes on the platform
##   FDR_cofactor = BH across the cofactor gene set only (hypothesis-driven)
## Expression values are those in logcpm_full (log2 scale), so
## Diff = mean(ASD) - mean(Control) is a log2 fold change.
## ---------------------------------------------------------------------------

expr_all <- logcpm_full[, pole_samples$Sample, drop = FALSE]

## A. ASD vs Control
design_grp <- model.matrix(~ Group2, data = pole_samples)
fit_grp <- limma::eBayes(limma::lmFit(expr_all, design_grp))
tt_grp <- limma::topTable(fit_grp, coef = "Group2Disease", number = Inf, sort.by = "none") %>%
  rownames_to_column("ENSG") %>%
  dplyr::select(ENSG, limma_log2FC = logFC, limma_t = t, limma_p = P.Value, FDR_genome = adj.P.Val)

## B. three pole contrasts
pole_fac <- factor(as.character(pole_samples$Pole), levels = c("Control", "Effector", "Adaptive"))
design_pole <- model.matrix(~ 0 + pole_fac)
colnames(design_pole) <- levels(pole_fac)
fit_pole <- limma::lmFit(expr_all, design_pole)
cmat <- limma::makeContrasts(
  Effector_vs_Control  = Effector - Control,
  Adaptive_vs_Control  = Adaptive - Control,
  Adaptive_vs_Effector = Adaptive - Effector,
  levels = design_pole
)
fit_pole2 <- limma::eBayes(limma::contrasts.fit(fit_pole, cmat))

gene_group_stats <- function(ensg, hi_samples, lo_samples) {
  hi <- as.numeric(logcpm_full[ensg, hi_samples]); lo <- as.numeric(logcpm_full[ensg, lo_samples])
  hi <- hi[is.finite(hi)]; lo <- lo[is.finite(lo)]
  if (length(hi) < 2 || length(lo) < 2 || sd(c(hi, lo)) == 0) {
    return(tibble(N_Lo = length(lo), N_Hi = length(hi),
                  Mean_Lo = mean(lo), SD_Lo = sd(lo), Mean_Hi = mean(hi), SD_Hi = sd(hi),
                  Diff_log2 = mean(hi) - mean(lo), Hedges_g = NA_real_,
                  g_CI95_Low = NA_real_, g_CI95_High = NA_real_, Wilcox_p = NA_real_))
  }
  hg <- suppressWarnings(effsize::cohen.d(hi, lo, hedges.correction = TRUE))
  ci <- suppressWarnings(as.numeric(hg$conf.int)); if (length(ci) < 2) ci <- c(NA_real_, NA_real_)
  tibble(N_Lo = length(lo), N_Hi = length(hi),
         Mean_Lo = mean(lo), SD_Lo = sd(lo), Mean_Hi = mean(hi), SD_Hi = sd(hi),
         Diff_log2 = mean(hi) - mean(lo),
         Hedges_g = as.numeric(hg$estimate), g_CI95_Low = ci[1], g_CI95_High = ci[2],
         Wilcox_p = suppressWarnings(wilcox.test(hi, lo, exact = FALSE)$p.value))
}

samp_ctrl <- pole_samples$Sample[pole_samples$Group2 == "Control"]
samp_asd  <- pole_samples$Sample[pole_samples$Group2 == "Disease"]
samp_eff  <- pole_samples$Sample[pole_samples$Pole == "Effector"]
samp_ada  <- pole_samples$Sample[pole_samples$Pole == "Adaptive"]

## A. per-gene ASD vs Control table
gene_asd_vs_control <- bind_rows(lapply(gene_membership$ENSG, function(e) {
  gene_group_stats(e, samp_asd, samp_ctrl) %>% mutate(ENSG = e)
})) %>%
  dplyr::rename(N_Control = N_Lo, N_Disease = N_Hi, Mean_Control = Mean_Lo, SD_Control = SD_Lo,
                Mean_Disease = Mean_Hi, SD_Disease = SD_Hi, Diff_log2_Disease_minus_Control = Diff_log2) %>%
  left_join(tt_grp, by = "ENSG") %>%
  mutate(
    FoldChange = 2^Diff_log2_Disease_minus_Control,
    FDR_cofactor_limma  = p.adjust(limma_p, method = "BH"),
    FDR_cofactor_wilcox = p.adjust(Wilcox_p, method = "BH"),
    Direction = ifelse(Diff_log2_Disease_minus_Control > 0, "Up in Disease", "Down in Disease")
  ) %>%
  left_join(gene_membership, by = "ENSG") %>%
  relocate(GeneSymbol, Systems, Layers, Compartments, Tiers, N_systems, ENSG) %>%
  arrange(limma_p)

cat("\nPer-gene Disease vs Control: ", nrow(gene_asd_vs_control), " genes; FDR_cofactor(limma) < 0.05: ",
    sum(gene_asd_vs_control$FDR_cofactor_limma < 0.05, na.rm = TRUE), "\n", sep = "")

## B. per-gene pole contrasts
pole_gene_specs <- list(
  list(name = "Effector_vs_Control",  hi = samp_eff, lo = samp_ctrl),
  list(name = "Adaptive_vs_Control",  hi = samp_ada, lo = samp_ctrl),
  list(name = "Adaptive_vs_Effector", hi = samp_ada, lo = samp_eff)
)

gene_pole_contrasts <- bind_rows(lapply(pole_gene_specs, function(cs) {
  tt <- limma::topTable(fit_pole2, coef = cs$name, number = Inf, sort.by = "none") %>%
    rownames_to_column("ENSG") %>%
    dplyr::select(ENSG, limma_log2FC = logFC, limma_t = t, limma_p = P.Value, FDR_genome = adj.P.Val)
  bind_rows(lapply(gene_membership$ENSG, function(e) gene_group_stats(e, cs$hi, cs$lo) %>% mutate(ENSG = e))) %>%
    left_join(tt, by = "ENSG") %>%
    mutate(Contrast = cs$name,
           FDR_cofactor_limma  = p.adjust(limma_p, method = "BH"),
           FDR_cofactor_wilcox = p.adjust(Wilcox_p, method = "BH"))
})) %>%
  left_join(gene_membership, by = "ENSG") %>%
  relocate(Contrast, GeneSymbol, Systems, Layers, Compartments, Tiers) %>%
  arrange(Contrast, limma_p)

## wide per-gene overview: one row per gene, g and p for every contrast
gene_overview_wide <- gene_asd_vs_control %>%
  dplyr::select(GeneSymbol, Systems, Layers, Compartments, Tiers,
                Mean_Control, Mean_Disease, Diff_log2_Disease_minus_Control,
                Disease_vs_Ctrl_g = Hedges_g, Disease_vs_Ctrl_p = limma_p, Disease_vs_Ctrl_FDR = FDR_cofactor_limma) %>%
  left_join(
    gene_pole_contrasts %>%
      dplyr::select(GeneSymbol, Contrast, Hedges_g, limma_p, FDR_cofactor_limma) %>%
      pivot_wider(names_from = Contrast, values_from = c(Hedges_g, limma_p, FDR_cofactor_limma),
                  names_glue = "{Contrast}_{.value}"),
    by = "GeneSymbol"
  )


## ---------------------------------------------------------------------------
## C. Compartment-resolved scores
## Genes counted = scored genes (CAS/CPS/CUS/CRS) present on the platform
## whose Compartment is Cytosolic, Mitochondrial or Nuclear. Acquisition
## transporters are Plasma_Membrane by rule and never enter these scores.
## Score = unweighted mean z (same z matrix as the layer scores).
## Per-system scores AND cross-system (union of unique genes) scores.
## MCB = Mito - Cyto balance (positive = mitochondrial side of the cofactor
## programme relatively higher than the cytosolic side).
## ---------------------------------------------------------------------------

TARGET_COMPARTMENTS <- c("Cytosolic", "Mitochondrial", "Nuclear")
comp_short <- c(Cytosolic = "CYTO", Mitochondrial = "MITO", Nuclear = "NUC")

comp_genes <- cof_present %>% filter(Compartment %in% TARGET_COMPARTMENTS)

compartment_gene_map <- comp_genes %>%
  dplyr::select(System, Compartment, HarmonizedLayer, RawLayer, GeneSymbol, Tier) %>%
  arrange(factor(System, levels = cofactor_display_order), Compartment, GeneSymbol)

compartment_coverage <- cof_map %>%
  filter(Compartment %in% TARGET_COMPARTMENTS) %>%
  group_by(System, Compartment) %>%
  summarise(N_defined = n(), N_present = sum(Present_Platform),
            Genes_present = paste(GeneSymbol[Present_Platform], collapse = ", "),
            Genes_missing = paste(GeneSymbol[!Present_Platform], collapse = ", "),
            .groups = "drop") %>%
  mutate(Single_gene_score = N_present == 1)

comp_scores <- tibble(Sample = colnames(cof_z))
for (sys in unique(comp_genes$System)) {
  for (cp in TARGET_COMPARTMENTS) {
    g <- comp_genes %>% filter(System == sys, Compartment == cp) %>% pull(GeneSymbol) %>% unique()
    if (length(g) > 0) comp_scores[[paste0(sys, "_", comp_short[[cp]])]] <- score_gene_layer(cof_z, g)
  }
  mito_c <- paste0(sys, "_MITO"); cyto_c <- paste0(sys, "_CYTO")
  if (all(c(mito_c, cyto_c) %in% colnames(comp_scores))) {
    comp_scores[[paste0(sys, "_MCB")]] <- comp_scores[[mito_c]] - comp_scores[[cyto_c]]
  }
}
for (cp in TARGET_COMPARTMENTS) {
  g <- comp_genes %>% filter(Compartment == cp) %>% pull(GeneSymbol) %>% unique()
  if (length(g) > 0) comp_scores[[paste0("AllCofactors_", comp_short[[cp]])]] <- score_gene_layer(cof_z, g)
}
if (all(c("AllCofactors_MITO", "AllCofactors_CYTO") %in% colnames(comp_scores))) {
  comp_scores$AllCofactors_MCB <- comp_scores$AllCofactors_MITO - comp_scores$AllCofactors_CYTO
}

comp_metrics <- setdiff(colnames(comp_scores), "Sample")
comp_analysis <- cof_analysis %>%
  dplyr::select(Sample, ImmuneState, Group2, Pole, AIPA_H,
                any_of(c("tau_z", "Global_Gap", "Cytosolic_Gap"))) %>%
  mutate(Sample = as.character(Sample)) %>%
  left_join(comp_scores, by = "Sample")

cat("Compartment metrics scored:", length(comp_metrics), "\n")

comp_contrast_specs <- c(
  pole_contrast_specs,
  list(list(name = "Disease_vs_Control", hi = "Disease", lo = "Control", var = "Group2"))
)

compartment_pole_results <- bind_rows(lapply(comp_contrast_specs, function(cs) {
  gv <- if (!is.null(cs$var)) cs$var else "Pole"
  bind_rows(lapply(comp_metrics, function(m) compare_groups_hedges(comp_analysis, m, gv, cs$hi, cs$lo))) %>%
    mutate(Contrast = cs$name)
})) %>%
  group_by(Contrast) %>%
  mutate(p_adj_BH = p.adjust(Wilcox_p, method = "BH")) %>%
  ungroup() %>%
  mutate(
    System = sub("_(CYTO|MITO|NUC|MCB)$", "", Metric),
    Compartment_Metric = sub("^.*_(CYTO|MITO|NUC|MCB)$", "\\1", Metric)
  ) %>%
  relocate(Contrast, System, Compartment_Metric)

## continuous association with AIPA-H (and TAO / Gaps when present), ASD only
comp_targets <- intersect(c("AIPA_H", "tau_z", "Global_Gap", "Cytosolic_Gap"), colnames(comp_analysis))
comp_asd <- comp_analysis %>% filter(Group2 == "Disease")
compartment_correlations <- bind_rows(lapply(comp_targets, function(tg) {
  bind_rows(lapply(comp_metrics, function(m) {
    ok <- is.finite(comp_asd[[m]]) & is.finite(comp_asd[[tg]])
    if (sum(ok) < 5) return(NULL)
    ct <- suppressWarnings(cor.test(comp_asd[[m]][ok], comp_asd[[tg]][ok], method = "spearman", exact = FALSE))
    tibble(Target = tg, Metric = m, N = sum(ok), Spearman_rho = unname(ct$estimate), p = ct$p.value)
  }))
})) %>%
  group_by(Target) %>% mutate(p_adj_BH = p.adjust(p, method = "BH")) %>% ungroup() %>%
  mutate(System = sub("_(CYTO|MITO|NUC|MCB)$", "", Metric),
         Compartment_Metric = sub("^.*_(CYTO|MITO|NUC|MCB)$", "\\1", Metric)) %>%
  relocate(Target, System, Compartment_Metric) %>%
  arrange(Target, p)

cat("\nCompartment x pole results with FDR < 0.05:\n")
print(compartment_pole_results %>% filter(p_adj_BH < 0.05) %>%
        dplyr::select(Contrast, System, Compartment_Metric, Hedges_g, Wilcox_p, p_adj_BH) %>%
        arrange(Contrast, p_adj_BH), n = Inf, width = Inf)

## Figure 12: compartment x pole heatmap
fig12_df <- compartment_pole_results %>%
  filter(Contrast != "Disease_vs_Control") %>%
  mutate(
    System = factor(System, levels = rev(c(cofactor_display_order, "AllCofactors"))),
    Compartment_Metric = factor(Compartment_Metric, levels = c("CYTO", "MITO", "NUC", "MCB")),
    Contrast = factor(Contrast, levels = c("Effector_vs_Control", "Adaptive_vs_Control", "Adaptive_vs_Effector")),
    Star = case_when(p_adj_BH < 0.001 ~ "***", p_adj_BH < 0.01 ~ "**", p_adj_BH < 0.05 ~ "*", TRUE ~ "")
  ) %>%
  filter(!is.na(System))

if (nrow(fig12_df) > 0) {
  p_fig12 <- ggplot(fig12_df, aes(x = Compartment_Metric, y = System, fill = Hedges_g)) +
    geom_tile(color = "white") +
    geom_text(aes(label = Star), size = 3) +
    facet_wrap(~ Contrast, nrow = 1) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0) +
    labs(title = "Compartment-resolved cofactor programmes across CD4 polarization poles",
         subtitle = "CYTO / MITO / NUC = mean z of compartment genes; MCB = MITO - CYTO; * BH-FDR within contrast",
         x = NULL, y = NULL, fill = "Hedges g") +
    theme_minimal(base_size = 10)
  ggsave(file.path(COF_OUTDIR, "Figure12_Compartment_Pole_Heatmap.png"), p_fig12,
         width = 13, height = 7, dpi = 300, bg = "white")
}

## Figure 13: per-gene volcano, ASD vs Control
## Labels: every gene with |log2 difference| >= VOLCANO_LFC_LABEL (default 0.175,
## i.e. ~13% expression difference). Colour separates the evidence levels, so
## a labelled gene is NOT automatically a significant gene.
VOLCANO_LFC_LABEL <- 0.175
HAVE_GGREPEL <- requireNamespace("ggrepel", quietly = TRUE)
if (!HAVE_GGREPEL) cat("NOTE: install.packages('ggrepel') for non-overlapping volcano labels.\n")

volcano_class <- function(lfc, p, fdr) {
  dplyr::case_when(
    fdr < 0.05                                   ~ "FDR < 0.05",
    abs(lfc) >= VOLCANO_LFC_LABEL & p < 0.05     ~ "|log2FC| >= cut & nominal p < 0.05",
    abs(lfc) >= VOLCANO_LFC_LABEL                ~ "|log2FC| >= cut only",
    TRUE                                         ~ "Below cut"
  )
}
volcano_colors <- c("FDR < 0.05" = "#B2182B",
                    "|log2FC| >= cut & nominal p < 0.05" = "#EF8A62",
                    "|log2FC| >= cut only" = "#4393C3",
                    "Below cut" = "grey75")

make_volcano <- function(df, x, p, fdr, title, subtitle, xlab, file_name, label_rule) {
  df <- df %>%
    filter(is.finite(.data[[p]])) %>%
    mutate(Class = factor(volcano_class(.data[[x]], .data[[p]], .data[[fdr]]), levels = names(volcano_colors)),
           Label = ifelse(label_rule(.data[[x]], .data[[fdr]]), GeneSymbol, NA_character_))
  pl <- ggplot(df, aes(x = .data[[x]], y = -log10(.data[[p]]), color = Class)) +
    geom_vline(xintercept = c(-VOLCANO_LFC_LABEL, VOLCANO_LFC_LABEL), linetype = "dotted", color = "grey50") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey70") +
    geom_hline(yintercept = -log10(0.05), linetype = "dotted", color = "grey50") +
    geom_point(alpha = 0.8, size = 1.7) +
    scale_color_manual(values = volcano_colors, drop = FALSE) +
    labs(title = title, subtitle = subtitle, x = xlab, y = "-log10 p (limma)", color = NULL) +
    theme_minimal(base_size = 10) + theme(legend.position = "bottom")
  lab_df <- df %>% filter(!is.na(Label))
  if (nrow(lab_df) > 0) {
    if (HAVE_GGREPEL) {
      pl <- pl + ggrepel::geom_text_repel(data = lab_df, aes(label = Label), size = 2.6,
                                          max.overlaps = Inf, min.segment.length = 0,
                                          segment.color = "grey60", show.legend = FALSE)
    } else {
      pl <- pl + geom_text(data = lab_df, aes(label = Label), size = 2.5, vjust = -0.7, show.legend = FALSE)
    }
  }
  ggsave(file.path(COF_OUTDIR, file_name), pl, width = 9, height = 7, dpi = 300, bg = "white")
  invisible(df)
}

make_volcano(
  gene_asd_vs_control, "Diff_log2_Disease_minus_Control", "limma_p", "FDR_cofactor_limma",
  "Cofactor genes: Disease vs Control",
  paste0("Labelled: |log2 difference| >= ", VOLCANO_LFC_LABEL, " | dotted lines = cut-off and p = 0.05"),
  "log2 difference (Disease - Control)",
  paste0("Figure13_Gene_Volcano_", DISEASE_LABEL, "_vs_Control.png"),
  label_rule = function(lfc, fdr) abs(lfc) >= VOLCANO_LFC_LABEL
)

## Figure 13b: same plot for the direct pole contrast. Because many genes pass
## the fold-change cut here, only genes that ALSO reach FDR < 0.05 are labelled.
pole_ab_genes <- gene_pole_contrasts %>% filter(Contrast == "Adaptive_vs_Effector")
make_volcano(
  pole_ab_genes, "Diff_log2", "limma_p", "FDR_cofactor_limma",
  "Cofactor genes: Adaptive_vs_Effector",
  paste0("Labelled: |log2 difference| >= ", VOLCANO_LFC_LABEL, " AND FDR < 0.05"),
  "log2 difference (Adaptive - Effector)",
  "Figure13b_Gene_Volcano_Adaptive_vs_Effector.png",
  label_rule = function(lfc, fdr) abs(lfc) >= VOLCANO_LFC_LABEL & fdr < 0.05
)

## Table of the labelled ASD-vs-Control genes with the context needed to judge
## them: effect size, p/FDR, system/layer/compartment, and which pole drives it.
volcano_labeled_genes <- gene_asd_vs_control %>%
  filter(abs(Diff_log2_Disease_minus_Control) >= VOLCANO_LFC_LABEL) %>%
  mutate(Evidence = volcano_class(Diff_log2_Disease_minus_Control, limma_p, FDR_cofactor_limma)) %>%
  dplyr::select(GeneSymbol, Systems, Layers, Compartments, Tiers, Evidence,
                Mean_Control, Mean_Disease, Diff_log2_Disease_minus_Control, FoldChange,
                Hedges_g, limma_p, FDR_cofactor_limma, Wilcox_p) %>%
  left_join(
    gene_pole_contrasts %>%
      dplyr::select(GeneSymbol, Contrast, Hedges_g, limma_p) %>%
      pivot_wider(names_from = Contrast, values_from = c(Hedges_g, limma_p),
                  names_glue = "{Contrast}_{.value}"),
    by = "GeneSymbol"
  ) %>%
  arrange(limma_p)

cat("\nVolcano-labelled genes (|log2FC| >= ", VOLCANO_LFC_LABEL, "): ", nrow(volcano_labeled_genes), "\n", sep = "")
print(volcano_labeled_genes %>% dplyr::select(GeneSymbol, Systems, Diff_log2_Disease_minus_Control,
                                              Hedges_g, limma_p, FDR_cofactor_limma, Evidence), n = Inf, width = Inf)


## ---------------------------------------------------------------------------
## D. Core-only sensitivity: rescore CAS/CPS/CUS/CRS (+CUG/PAC) using Core
## genes only ("Core/Extended" is counted as Core), rerun the three pole
## contrasts, and check sign concordance with the primary (Core+Extended)
## results. Robust findings should not depend on Extended genes.
## ---------------------------------------------------------------------------

cof_present_core <- cof_present %>% filter(Tier %in% c("Core", "Core/Extended"))

cof_scores_core <- tibble(Sample = colnames(cof_z))
for (sys in unique(cof_present_core$System)) {
  for (hl in HARMONIZED_LAYERS) {
    g <- cof_present_core %>% filter(System == sys, HarmonizedLayer == hl) %>% pull(GeneSymbol)
    if (length(g) > 0) cof_scores_core[[layer_score_colname(sys, hl)]] <- score_gene_layer(cof_z, g)
  }
  cas <- layer_score_colname(sys, "CAS"); cps <- layer_score_colname(sys, "CPS"); cus <- layer_score_colname(sys, "CUS")
  if (all(c(cas, cus) %in% colnames(cof_scores_core))) cof_scores_core[[paste0(sys, "_CUG")]] <- cof_scores_core[[cas]] - cof_scores_core[[cus]]
  if (all(c(cps, cas) %in% colnames(cof_scores_core))) cof_scores_core[[paste0(sys, "_PAC")]] <- cof_scores_core[[cps]] - cof_scores_core[[cas]]
}
core_metrics <- setdiff(colnames(cof_scores_core), "Sample")
core_analysis <- cof_analysis %>%
  dplyr::select(Sample, Pole) %>% mutate(Sample = as.character(Sample)) %>%
  left_join(cof_scores_core, by = "Sample")

core_pole_results <- bind_rows(lapply(pole_contrast_specs, function(cs) {
  bind_rows(lapply(core_metrics, function(m) compare_groups_hedges(core_analysis, m, "Pole", cs$hi, cs$lo))) %>%
    mutate(Contrast = cs$name)
})) %>%
  group_by(Contrast) %>% mutate(p_adj_BH = p.adjust(Wilcox_p, method = "BH")) %>% ungroup()

core_vs_primary <- cof_pole_results %>%
  dplyr::select(Contrast, Metric, Primary_g = Hedges_g, Primary_FDR = p_adj_BH) %>%
  left_join(core_pole_results %>% dplyr::select(Contrast, Metric, CoreOnly_g = Hedges_g, CoreOnly_FDR = p_adj_BH),
            by = c("Contrast", "Metric")) %>%
  mutate(
    Same_sign = sign(Primary_g) == sign(CoreOnly_g),
    Primary_sig_retained = ifelse(Primary_FDR < 0.05, CoreOnly_FDR < 0.05 & Same_sign, NA)
  ) %>%
  arrange(Contrast, Primary_FDR)

n_prim_sig <- sum(core_vs_primary$Primary_FDR < 0.05, na.rm = TRUE)
n_retained <- sum(core_vs_primary$Primary_sig_retained, na.rm = TRUE)
cat("\nCore-only sensitivity: ", n_retained, " of ", n_prim_sig,
    " FDR-significant primary pole results remain significant with the same sign.\n", sep = "")


## ---------------------------------------------------------------------------
## E. Shared-gene audit: genes scored in more than one system inflate the
## correlation between those systems' module scores. Listed here so shared
## signal is not read as independent cross-system agreement.
## ---------------------------------------------------------------------------
shared_gene_audit <- gene_membership %>%
  filter(N_systems > 1) %>%
  left_join(gene_asd_vs_control %>% dplyr::select(GeneSymbol, Diff_log2_Disease_minus_Control, limma_p),
            by = "GeneSymbol") %>%
  arrange(dplyr::desc(N_systems), GeneSymbol)

cat("Shared genes scored in >1 system:", nrow(shared_gene_audit), "\n")


## ============================================================================
## 18c. BACKGROUND ENRICHMENT AND ROBUSTNESS BEYOND THE MITOCHONDRIAL
##      TRANSCRIPTIONAL PROGRAM
##   A. Background rate: is the pole signal in cofactor genes larger than in
##      all genes on the platform? (Fisher enrichment, median |t|)
##   B. Competitive gene-set tests:
##        B1. limma::camera per System, System x Layer, System x Compartment
##            (fixed inter-gene correlation 0.01 AND estimated correlation)
##        B2. Expression-matched random-set null (sets drawn from the same
##            mean-expression deciles as the real set)
##   C. OXPHOS / mitochondrial-content adjustment:
##        covariate = nuclear-encoded OXPHOS subunits (cofactor genes removed);
##        sensitivity covariate = OXPHOS + mitoribosome (Mito_program_score).
##        Layer, CUG/PAC and compartment metrics re-tested with
##        lm(metric ~ group + covariate); gene-level limma with covariate.
## Interpretation rule: a cofactor finding is called SPECIFIC when it
##   (i) beats the platform background / matched null, and
##   (ii) survives OXPHOS adjustment with the same sign.
## ============================================================================

cat("\n============================================================\n")
cat("BACKGROUND ENRICHMENT + ROBUSTNESS BEYOND THE MITOCHONDRIAL TRANSCRIPTIONAL PROGRAM\n")
cat("============================================================\n")

set.seed(20260929)
N_PERM_MATCHED <- 1000

expr_cam <- expr_all[rowSums(!is.finite(expr_all)) == 0, , drop = FALSE]
cof_ensg <- intersect(unique(cof_present$ENSG), rownames(expr_cam))

pole_contrast_names <- c("Effector_vs_Control", "Adaptive_vs_Control", "Adaptive_vs_Effector")

get_tt <- function(fit, coef) {
  limma::topTable(fit, coef = coef, number = Inf, sort.by = "none")
}

## ---------------------------------------------------------------------------
## C0. Build mitochondrial covariates first (needed for the adjusted
##     background rate as well)
## ---------------------------------------------------------------------------
dict_symbols <- unique(cofactor_dictionary$GeneSymbol)

pick_covariate_genes <- function(pattern) {
  full_annot %>%
    filter(!is.na(GeneSymbol), grepl(pattern, GeneSymbol),
           !GeneSymbol %in% dict_symbols,
           ENSG %in% rownames(logcpm_full), !ENSG %in% cof_present$ENSG) %>%
    distinct(ENSG, GeneSymbol) %>%
    left_join(gene_mean_df, by = "ENSG") %>%
    group_by(GeneSymbol) %>%
    dplyr::slice_max(order_by = MeanExpression, n = 1, with_ties = FALSE) %>%
    ungroup()
}

OXPHOS_PATTERN    <- "^(NDUF[ABSCV][0-9]+|NDUFAB1|SDH[BCD]$|UQCR|COX[4-8][A-Z0-9]*$|ATP5)"
MITORIBO_PATTERN  <- "^MRP[LS][0-9]+"

oxphos_genes   <- pick_covariate_genes(OXPHOS_PATTERN)   %>% mutate(Covariate = "OXPHOS")
mitoribo_genes <- pick_covariate_genes(MITORIBO_PATTERN) %>% mutate(Covariate = "MitoRibosome")
mito_covariate_genes <- bind_rows(oxphos_genes, mitoribo_genes)

cat("OXPHOS covariate genes:", nrow(oxphos_genes),
    "| mitoribosome genes:", nrow(mitoribo_genes),
    "(cofactor dictionary genes excluded)\n")
if (nrow(oxphos_genes) < 20) warning("Fewer than 20 OXPHOS genes matched -- check full_annot symbols.")

score_from_ensg <- function(ensg) {
  z <- t(scale(t(logcpm_full[ensg, , drop = FALSE])))
  z[!is.finite(z)] <- NA_real_
  colMeans(z, na.rm = TRUE)
}

mito_cov <- tibble(
  Sample = colnames(logcpm_full),
  OXPHOS_score   = score_from_ensg(oxphos_genes$ENSG),
  MitoRibo_score = score_from_ensg(mitoribo_genes$ENSG)
) %>%
  mutate(Mito_program_score = (OXPHOS_score + MitoRibo_score) / 2)

pole_samples <- pole_samples %>%
  dplyr::select(-any_of(c("OXPHOS_score", "MitoRibo_score", "Mito_program_score"))) %>%
  left_join(mito_cov, by = "Sample")

## how much do the covariates themselves differ between poles?
covariate_pole_diff <- bind_rows(lapply(comp_contrast_specs, function(cs) {
  gv <- if (!is.null(cs$var)) cs$var else "Pole"
  bind_rows(lapply(c("OXPHOS_score", "MitoRibo_score", "Mito_program_score"), function(m)
    compare_groups_hedges(pole_samples, m, gv, cs$hi, cs$lo))) %>% mutate(Contrast = cs$name)
})) %>% relocate(Contrast)
cat("\nMitochondrial covariates across poles (Hedges g):\n")
print(covariate_pole_diff %>% dplyr::select(Contrast, Metric, Hedges_g, Wilcox_p), n = Inf)


## ---------------------------------------------------------------------------
## A. Background rate (unadjusted and OXPHOS-adjusted models)
## ---------------------------------------------------------------------------
design_pole_ox <- model.matrix(~ 0 + pole_fac + pole_samples$OXPHOS_score)
colnames(design_pole_ox) <- c(levels(pole_fac), "OXPHOS_score")
cmat_ox <- limma::makeContrasts(
  Effector_vs_Control  = Effector - Control,
  Adaptive_vs_Control  = Adaptive - Control,
  Adaptive_vs_Effector = Adaptive - Effector,
  levels = design_pole_ox
)
fit_pole_ox <- limma::eBayes(limma::contrasts.fit(limma::lmFit(expr_all, design_pole_ox), cmat_ox))

design_grp_ox <- model.matrix(~ Group2 + OXPHOS_score, data = pole_samples)
fit_grp_ox <- limma::eBayes(limma::lmFit(expr_all, design_grp_ox))

tt_models <- list(
  Unadjusted = c(list(Disease_vs_Control = get_tt(fit_grp, "Group2Disease")),
                 setNames(lapply(pole_contrast_names, function(cn) get_tt(fit_pole2, cn)), pole_contrast_names)),
  OXPHOS_adjusted = c(list(Disease_vs_Control = get_tt(fit_grp_ox, "Group2Disease")),
                      setNames(lapply(pole_contrast_names, function(cn) get_tt(fit_pole_ox, cn)), pole_contrast_names))
)

background_rate <- bind_rows(lapply(names(tt_models), function(model) {
  bind_rows(lapply(names(tt_models[[model]]), function(cn) {
    tt <- tt_models[[model]][[cn]]
    tt <- tt[is.finite(tt$P.Value), , drop = FALSE]
    is_cof <- rownames(tt) %in% cof_ensg
    sig <- tt$adj.P.Val < 0.05
    tab <- table(factor(is_cof, c(TRUE, FALSE)), factor(sig, c(TRUE, FALSE)))
    ft <- fisher.test(tab)
    tibble(
      Model = model, Contrast = cn,
      N_genes_platform = nrow(tt), N_sig_platform = sum(sig),
      Pct_sig_platform = round(100 * mean(sig), 1),
      N_cofactor = sum(is_cof), N_sig_cofactor = sum(sig & is_cof),
      Pct_sig_cofactor = round(100 * mean(sig[is_cof]), 1),
      Pct_sig_noncofactor = round(100 * mean(sig[!is_cof]), 1),
      Enrichment_ratio = mean(sig[is_cof]) / mean(sig[!is_cof]),
      Fisher_OR = unname(ft$estimate), Fisher_p = ft$p.value,
      Median_abs_t_platform = median(abs(tt$t)),
      Median_abs_t_cofactor = median(abs(tt$t[is_cof])),
      Wilcox_abs_t_p = suppressWarnings(wilcox.test(abs(tt$t[is_cof]), abs(tt$t[!is_cof]))$p.value)
    )
  }))
}))

cat("\nBACKGROUND RATE (percent of genes at FDR < 0.05):\n")
print(background_rate %>% dplyr::select(Model, Contrast, Pct_sig_platform, Pct_sig_cofactor,
                                        Enrichment_ratio, Fisher_p), n = Inf, width = Inf)


## ---------------------------------------------------------------------------
## B1. camera (competitive; accounts for inter-gene correlation)
## ---------------------------------------------------------------------------
split_sets <- function(df, key_vec) {
  s <- lapply(split(df$ENSG, key_vec), function(x) unique(intersect(x, rownames(expr_cam))))
  Filter(function(x) length(x) >= 3, s)
}

camera_sets <- list(
  System      = split_sets(cof_present, cof_present$System),
  Layer       = split_sets(cof_present, paste0(cof_present$System, "_", cof_present$HarmonizedLayer)),
  Compartment = c(
    split_sets(comp_genes, paste0(comp_genes$System, "_", comp_short[comp_genes$Compartment])),
    split_sets(comp_genes, paste0("AllCofactors_", comp_short[comp_genes$Compartment]))
  ),
  AllCofactors = list(AllCofactors = cof_ensg)
)

camera_specs <- c(
  list(list(name = "Disease_vs_Control", design = design_grp, contrast = which(colnames(design_grp) == "Group2Disease"))),
  lapply(pole_contrast_names, function(cn) list(name = cn, design = design_pole, contrast = cmat[, cn]))
)

run_camera <- function(sets, spec, cor_mode) {
  idx <- limma::ids2indices(sets, rownames(expr_cam))
  idx <- idx[lengths(idx) >= 3]
  if (length(idx) == 0) return(NULL)
  igc <- if (cor_mode == "fixed_0.01") 0.01 else NA
  res <- limma::camera(expr_cam, idx, design = spec$design, contrast = spec$contrast,
                       inter.gene.cor = igc, sort = FALSE)
  res %>% as.data.frame() %>% rownames_to_column("GeneSet") %>%
    mutate(Contrast = spec$name, Correlation_mode = cor_mode)
}

camera_results <- bind_rows(lapply(names(camera_sets), function(level) {
  bind_rows(lapply(camera_specs, function(spec) {
    bind_rows(lapply(c("fixed_0.01", "estimated"), function(cm) run_camera(camera_sets[[level]], spec, cm)))
  })) %>% mutate(Level = level)
})) %>%
  group_by(Level, Contrast, Correlation_mode) %>%
  mutate(FDR_within_level = p.adjust(PValue, method = "BH")) %>%
  ungroup() %>%
  relocate(Level, Contrast, Correlation_mode, GeneSet, NGenes, Direction, PValue, FDR_within_level)

cat("\ncamera, System level, estimated correlation (conservative), FDR < 0.05:\n")
print(camera_results %>% filter(Level %in% c("System", "AllCofactors"), Correlation_mode == "estimated",
                                FDR_within_level < 0.05) %>%
        dplyr::select(Contrast, GeneSet, NGenes, Direction, PValue, FDR_within_level) %>%
        arrange(Contrast, PValue), n = Inf, width = Inf)


## ---------------------------------------------------------------------------
## B2. Expression-matched random-set null
## Statistic = mean |moderated t| of the set (direction-free) and mean t
## (directional). Null sets are drawn from the same mean-expression deciles,
## excluding the set's own genes.
## ---------------------------------------------------------------------------
ave_expr <- rowMeans(expr_cam)
expr_decile <- setNames(dplyr::ntile(ave_expr, 10), rownames(expr_cam))

matched_null <- function(set_ensg, tvec, n_perm = N_PERM_MATCHED) {
  set_ensg <- intersect(set_ensg, names(tvec))
  if (length(set_ensg) < 3) return(NULL)
  pool <- setdiff(names(tvec), set_ensg)
  pool_by_dec <- split(pool, expr_decile[pool])
  need <- table(expr_decile[set_ensg])
  obs_abs <- mean(abs(tvec[set_ensg])); obs_sig <- mean(tvec[set_ensg])
  null_abs <- numeric(n_perm); null_sig <- numeric(n_perm)
  for (i in seq_len(n_perm)) {
    g <- unlist(lapply(names(need), function(d) sample(pool_by_dec[[d]], need[[d]])), use.names = FALSE)
    null_abs[i] <- mean(abs(tvec[g])); null_sig[i] <- mean(tvec[g])
  }
  tibble(
    N_genes = length(set_ensg),
    Obs_mean_abs_t = obs_abs, Null_mean_abs_t = mean(null_abs),
    Emp_p_abs = (1 + sum(null_abs >= obs_abs)) / (1 + n_perm),
    Obs_mean_t = obs_sig, Null_mean_t = mean(null_sig),
    Emp_p_signed_two_sided = (1 + sum(abs(null_sig - mean(null_sig)) >= abs(obs_sig - mean(null_sig)))) / (1 + n_perm)
  )
}

matched_sets <- c(camera_sets$System, camera_sets$AllCofactors)
matched_null_results <- bind_rows(lapply(names(tt_models$Unadjusted), function(cn) {
  tt <- tt_models$Unadjusted[[cn]]
  tvec <- setNames(tt$t, rownames(tt))[rownames(expr_cam)]
  bind_rows(lapply(names(matched_sets), function(sn) {
    r <- matched_null(matched_sets[[sn]], tvec)
    if (is.null(r)) NULL else r %>% mutate(Contrast = cn, GeneSet = sn)
  }))
})) %>%
  group_by(Contrast) %>%
  mutate(FDR_abs = p.adjust(Emp_p_abs, method = "BH"),
         FDR_signed = p.adjust(Emp_p_signed_two_sided, method = "BH")) %>%
  ungroup() %>%
  relocate(Contrast, GeneSet)

cat("\nExpression-matched null (", N_PERM_MATCHED, " random sets per test), FDR_abs < 0.05:\n", sep = "")
print(matched_null_results %>% filter(FDR_abs < 0.05) %>%
        dplyr::select(Contrast, GeneSet, N_genes, Obs_mean_abs_t, Null_mean_abs_t, Emp_p_abs, FDR_abs),
      n = Inf, width = Inf)


## ---------------------------------------------------------------------------
## C. OXPHOS-adjusted pole tests for all layer / CUG / PAC / compartment metrics
## ---------------------------------------------------------------------------
adj_metrics <- c(cof_metrics, comp_metrics)

adj_data <- cof_analysis %>%
  mutate(Sample = as.character(Sample)) %>%
  dplyr::select(Sample, Pole, Group2, all_of(cof_metrics)) %>%
  left_join(comp_scores, by = "Sample") %>%
  left_join(mito_cov, by = "Sample") %>%
  filter(!is.na(Pole))

## Standardized adjusted effect (ANCOVA-type):
##   d_adj = J * beta_group(adjusted for covariate) / SD_pooled_within_group(y)
##   d_unadj uses the same formula without the covariate, so the two share one
##   denominator and differ only in the group mean difference. J = Hedges
##   small-sample correction. 95% CI from the regression SE of beta.
adjusted_pole_test <- function(metric, cov, cs) {
  gv <- if (!is.null(cs$var)) cs$var else "Pole"
  d <- adj_data %>%
    filter(as.character(.data[[gv]]) %in% c(cs$hi, cs$lo)) %>%
    transmute(y = .data[[metric]], x = .data[[cov]],
              grp = factor(as.character(.data[[gv]]), levels = c(cs$lo, cs$hi))) %>%
    filter(is.finite(y), is.finite(x))
  if (nrow(d) < 8 || nlevels(droplevels(d$grp)) < 2) return(NULL)
  y_hi <- d$y[d$grp == cs$hi]; y_lo <- d$y[d$grp == cs$lo]
  n_hi <- length(y_hi); n_lo <- length(y_lo)
  if (n_hi < 2 || n_lo < 2) return(NULL)
  sd_pooled <- sqrt(((n_hi - 1) * var(y_hi) + (n_lo - 1) * var(y_lo)) / (n_hi + n_lo - 2))
  if (!is.finite(sd_pooled) || sd_pooled == 0) return(NULL)
  J <- 1 - 3 / (4 * (n_hi + n_lo) - 9)
  fit0 <- lm(y ~ grp, data = d);     co0 <- summary(fit0)$coefficients
  fit1 <- lm(y ~ grp + x, data = d); co1 <- summary(fit1)$coefficients
  tq0 <- qt(0.975, fit0$df.residual); tq1 <- qt(0.975, fit1$df.residual)
  tibble(
    Contrast = cs$name, Metric = metric, Covariate = cov,
    N_hi = n_hi, N_lo = n_lo,
    Std_effect_unadjusted = J * co0[2, 1] / sd_pooled,
    Std_effect_unadjusted_CI_low  = J * (co0[2, 1] - tq0 * co0[2, 2]) / sd_pooled,
    Std_effect_unadjusted_CI_high = J * (co0[2, 1] + tq0 * co0[2, 2]) / sd_pooled,
    Std_effect_adjusted = J * co1[2, 1] / sd_pooled,
    Std_effect_adjusted_CI_low  = J * (co1[2, 1] - tq1 * co1[2, 2]) / sd_pooled,
    Std_effect_adjusted_CI_high = J * (co1[2, 1] + tq1 * co1[2, 2]) / sd_pooled,
    Beta_unadjusted = co0[2, 1], p_unadjusted = co0[2, 4],
    Beta_adjusted = co1[2, 1], p_adjusted = co1[2, 4],
    Covariate_beta = co1[3, 1], Covariate_p = co1[3, 4],
    Pct_attenuation = 100 * (1 - co1[2, 1] / co0[2, 1])
  )
}

oxphos_adjusted_tests <- bind_rows(lapply(c("OXPHOS_score", "Mito_program_score"), function(cov) {
  bind_rows(lapply(comp_contrast_specs, function(cs) {
    bind_rows(lapply(adj_metrics, function(m) adjusted_pole_test(m, cov, cs)))
  }))
})) %>%
  group_by(Contrast, Covariate) %>%
  mutate(FDR_unadjusted = p.adjust(p_unadjusted, method = "BH"),
         FDR_adjusted   = p.adjust(p_adjusted, method = "BH")) %>%
  ungroup() %>%
  mutate(
    Metric_type = ifelse(grepl("_(CYTO|MITO|NUC|MCB)$", Metric), "Compartment", "Layer/Index"),
    Mito_robustness_call = case_when(
      FDR_unadjusted >= 0.05 ~ "Not significant before adjustment",
      FDR_adjusted < 0.05 & sign(Beta_adjusted) == sign(Beta_unadjusted) ~ "Robust beyond mitochondrial program",
      sign(Beta_adjusted) == sign(Beta_unadjusted) ~ "Attenuated (same sign, FDR >= 0.05)",
      TRUE ~ "Reversed after adjustment"
    )
  ) %>%
  relocate(Contrast, Covariate, Metric_type, Metric, Mito_robustness_call)

cat("\nRobustness beyond the mitochondrial transcriptional program (metrics FDR < 0.05 before adjustment):\n")
print(oxphos_adjusted_tests %>% filter(FDR_unadjusted < 0.05) %>%
        count(Covariate, Contrast, Mito_robustness_call) %>%
        pivot_wider(names_from = Mito_robustness_call, values_from = n, values_fill = 0), width = Inf)

## gene-level: pole contrasts with OXPHOS in the limma design
gene_pole_oxphos_adjusted <- bind_rows(lapply(pole_contrast_names, function(cn) {
  un <- tt_models$Unadjusted[[cn]]; ad <- tt_models$OXPHOS_adjusted[[cn]]
  tibble(ENSG = cof_ensg) %>%
    mutate(Contrast = cn,
           log2FC_unadjusted = un[ENSG, "logFC"], p_unadjusted = un[ENSG, "P.Value"],
           log2FC_adjusted = ad[ENSG, "logFC"], p_adjusted = ad[ENSG, "P.Value"]) %>%
    mutate(FDR_cofactor_unadjusted = p.adjust(p_unadjusted, method = "BH"),
           FDR_cofactor_adjusted = p.adjust(p_adjusted, method = "BH"),
           Pct_attenuation = 100 * (1 - log2FC_adjusted / log2FC_unadjusted))
})) %>%
  left_join(gene_membership %>% dplyr::select(ENSG, GeneSymbol, Systems, Compartments, Tiers), by = "ENSG") %>%
  relocate(Contrast, GeneSymbol, Systems, Compartments) %>%
  arrange(Contrast, p_adjusted)

cat("\nGene-level pole contrasts, cofactor genes at FDR < 0.05 (unadjusted -> OXPHOS-adjusted):\n")
print(gene_pole_oxphos_adjusted %>% group_by(Contrast) %>%
        summarise(Unadjusted = sum(FDR_cofactor_unadjusted < 0.05, na.rm = TRUE),
                  OXPHOS_adjusted = sum(FDR_cofactor_adjusted < 0.05, na.rm = TRUE), .groups = "drop"))


## ---------------------------------------------------------------------------
## Figures 14-15
## ---------------------------------------------------------------------------
fig14_df <- oxphos_adjusted_tests %>%
  filter(Covariate == "OXPHOS_score", Contrast == "Adaptive_vs_Effector") %>%
  mutate(Sig_after = FDR_adjusted < 0.05)
if (nrow(fig14_df) > 0) {
  p_fig14 <- ggplot(fig14_df, aes(x = Std_effect_unadjusted, y = Std_effect_adjusted, color = Sig_after, shape = Metric_type)) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey50") +
    geom_hline(yintercept = 0, color = "grey80") + geom_vline(xintercept = 0, color = "grey80") +
    geom_point(size = 2, alpha = 0.8) +
    geom_text(data = fig14_df %>% filter(abs(Std_effect_unadjusted) > 1 | abs(Std_effect_adjusted) > 1),
              aes(label = Metric), size = 2.2, vjust = -0.7, check_overlap = TRUE, show.legend = FALSE) +
    scale_color_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "grey55")) +
    labs(title = "Adaptive_vs_Effector effects: robustness beyond the mitochondrial transcriptional program",
         subtitle = "Regression-derived standardized effects | diagonal = unaffected by the OXPHOS program score; toward 0 = shared with it",
         x = "Standardized effect (unadjusted)", y = "Standardized effect (adjusted for OXPHOS program score)",
         color = "FDR < 0.05 after adjustment", shape = NULL) +
    theme_cof
  ggsave(file.path(COF_OUTDIR, "Figure14_Robustness_Beyond_Mito_Program.png"), p_fig14,
         width = 9, height = 7.5, dpi = 300, bg = "white")
}

fig15_df <- camera_results %>%
  filter(Level %in% c("System", "AllCofactors"), Correlation_mode == "estimated") %>%
  mutate(
    Signed_logFDR = ifelse(Direction == "Up", 1, -1) * -log10(FDR_within_level),
    GeneSet = factor(GeneSet, levels = rev(c(cofactor_display_order, "AllCofactors"))),
    Contrast = factor(Contrast, levels = c("Disease_vs_Control", pole_contrast_names)),
    Star = case_when(FDR_within_level < 0.001 ~ "***", FDR_within_level < 0.01 ~ "**",
                     FDR_within_level < 0.05 ~ "*", TRUE ~ "")
  ) %>% filter(!is.na(GeneSet))
if (nrow(fig15_df) > 0) {
  p_fig15 <- ggplot(fig15_df, aes(x = Contrast, y = GeneSet, fill = Signed_logFDR)) +
    geom_tile(color = "white") +
    geom_text(aes(label = Star), size = 3.2) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                         name = "signed\n-log10 FDR") +
    labs(title = "Competitive gene-set test (camera, estimated inter-gene correlation)",
         subtitle = "Red = set more up than the rest of the platform; blue = more down",
         x = NULL, y = NULL) +
    theme_cof
  ggsave(file.path(COF_OUTDIR, "Figure15_Camera_System_Level.png"), p_fig15,
         width = 9, height = 7.5, dpi = 300, bg = "white")
}


## ============================================================================
## 18d. CROSS-COHORT REPLICATION AGAINST AN OPTIONAL REFERENCE RUN
## ============================================================================
## If REPLICATION_REFERENCE is supplied, reads that prior cohort's Excel output
## and asks, for every result that was FDR-significant there: does the current
## cohort show the same sign, and is it at least nominally significant
## (p < 0.05)? Three result types are compared:
##   A. metric level  -- layer/index + compartment pole contrasts (Hedges g)
##   B. camera        -- gene-set level (fixed and estimated correlation)
##   C. signed matched-null test
## Replication rule (prespecified): same sign AND p < 0.05 in the current cohort.
## Also reported: sign concordance across all reference-significant results
## (binomial test vs 50%) and the correlation of effect sizes.
## NOTE: the prespecified target list below was fixed from the first reference
## run. Reference outputs written before v5.0 used the older layer assignment,
## so a target can fail to match purely because the gene set behind a layer
## changed -- compare like with like before reading a non-replication.
## ============================================================================

HAVE_REF <- !is.na(REPLICATION_REFERENCE) && file.exists(REPLICATION_REFERENCE)

cat("\n============================================================\n")
cat(paste0("CROSS-PLATFORM REPLICATION vs ", REFERENCE_LABEL, "\n"))
cat("============================================================\n")

empty_note <- tibble(Note = paste("No replication reference used:", REPLICATION_REFERENCE))
replication_metrics <- replication_camera <- replication_null <- empty_note
replication_summary <- replication_targets <- empty_note

if (!HAVE_REF) {
  cat("No replication reference set (REPLICATION_REFERENCE = NA or file missing). Section skipped.\n")
} else {
  read_ref <- function(sheet) readxl::read_excel(REPLICATION_REFERENCE, sheet = sheet)
  to_label <- function(df) df %>% mutate(Contrast = pole_display(as.character(Contrast)))
  AvsB <- pole_display("Adaptive_vs_Effector")

  ## A. metric level
  ref_metric <- bind_rows(
    read_ref("Pole_Comparisons") %>% transmute(Contrast, Metric, Ref_g = Hedges_g, Ref_FDR = p_adj_BH, Type = "Layer/Index"),
    read_ref("Compartment_Pole_Tests") %>% transmute(Contrast, Metric, Ref_g = Hedges_g, Ref_FDR = p_adj_BH, Type = "Compartment")
  )
  cur_metric <- bind_rows(
    cof_pole_results %>% transmute(Contrast, Metric, Rep_g = Hedges_g, Rep_N_hi = N_Hi, Rep_N_lo = N_Lo, Rep_p = Wilcox_p, Rep_FDR = p_adj_BH),
    compartment_pole_results %>% transmute(Contrast, Metric, Rep_g = Hedges_g, Rep_N_hi = N_Hi, Rep_N_lo = N_Lo, Rep_p = Wilcox_p, Rep_FDR = p_adj_BH)
  ) %>% to_label()

  replication_metrics <- ref_metric %>%
    inner_join(cur_metric, by = c("Contrast", "Metric")) %>%
    mutate(Ref_significant = Ref_FDR < 0.05,
           Same_sign = sign(Ref_g) == sign(Rep_g),
           Replicated_nominal = Ref_significant & Same_sign & Rep_p < 0.05,
           Replicated_FDR = Ref_significant & Same_sign & Rep_FDR < 0.05) %>%
    arrange(Contrast, dplyr::desc(Ref_significant), Ref_FDR)

  ## B. camera
  replication_camera <- read_ref("Camera_Results") %>%
    transmute(Level, Contrast, Correlation_mode, GeneSet, Ref_Direction = Direction, Ref_FDR = FDR_within_level) %>%
    inner_join(camera_results %>%
                 transmute(Level, Contrast, Correlation_mode, GeneSet, NGenes,
                           Rep_Direction = Direction, Rep_p = PValue, Rep_FDR = FDR_within_level) %>% to_label(),
               by = c("Level", "Contrast", "Correlation_mode", "GeneSet")) %>%
    mutate(Ref_significant = Ref_FDR < 0.05,
           Same_sign = Ref_Direction == Rep_Direction,
           Replicated_nominal = Ref_significant & Same_sign & Rep_p < 0.05,
           Replicated_FDR = Ref_significant & Same_sign & Rep_FDR < 0.05) %>%
    arrange(Level, Correlation_mode, Contrast, Ref_FDR)

  ## C. signed matched null
  replication_null <- read_ref("Matched_Null_Test") %>%
    transmute(Contrast, GeneSet, Ref_shift = Obs_mean_t - Null_mean_t, Ref_FDR = FDR_signed) %>%
    inner_join(matched_null_results %>%
                 transmute(Contrast, GeneSet, Rep_shift = Obs_mean_t - Null_mean_t,
                           Rep_p = Emp_p_signed_two_sided, Rep_FDR = FDR_signed) %>% to_label(),
               by = c("Contrast", "GeneSet")) %>%
    mutate(Ref_significant = Ref_FDR < 0.05,
           Same_sign = sign(Ref_shift) == sign(Rep_shift),
           Replicated_nominal = Ref_significant & Same_sign & Rep_p < 0.05,
           Replicated_FDR = Ref_significant & Same_sign & Rep_FDR < 0.05) %>%
    arrange(Contrast, Ref_FDR)

  ## summary
  summarise_rep <- function(df, test_label, effect_ref = NULL, effect_rep = NULL) {
    df %>% group_by(Contrast) %>%
      summarise(
        Test = test_label,
        N_compared = n(),
        N_ref_significant = sum(Ref_significant, na.rm = TRUE),
        N_same_sign = sum(Ref_significant & Same_sign, na.rm = TRUE),
        Pct_same_sign = ifelse(N_ref_significant > 0, round(100 * N_same_sign / N_ref_significant, 1), NA_real_),
        Sign_binomial_p = if (N_ref_significant > 0)
          binom.test(N_same_sign, N_ref_significant, 0.5, alternative = "greater")$p.value else NA_real_,
        N_replicated_nominal = sum(Replicated_nominal, na.rm = TRUE),
        N_replicated_FDR = sum(Replicated_FDR, na.rm = TRUE),
        Effect_spearman_all = if (!is.null(effect_ref))
          suppressWarnings(cor(.data[[effect_ref]], .data[[effect_rep]], method = "spearman", use = "complete.obs")) else NA_real_,
        .groups = "drop"
      )
  }
  replication_summary <- bind_rows(
    summarise_rep(replication_metrics %>% filter(Type == "Layer/Index"), "Metric: layer/index", "Ref_g", "Rep_g"),
    summarise_rep(replication_metrics %>% filter(Type == "Compartment"), "Metric: compartment", "Ref_g", "Rep_g"),
    summarise_rep(replication_camera %>% filter(Correlation_mode == "fixed_0.01", Level == "Layer"), "camera layer (fixed)"),
    summarise_rep(replication_camera %>% filter(Correlation_mode == "fixed_0.01", Level == "System"), "camera system (fixed)"),
    summarise_rep(replication_null, "Signed matched null", "Ref_shift", "Rep_shift")
  ) %>% relocate(Test)

  cat(paste0("\nReplication summary (reference = ", REFERENCE_LABEL, " FDR < 0.05; replicated = same sign & p < 0.05):\n"))
  print(replication_summary, n = Inf, width = Inf)

  ## prespecified targets
  replication_targets <- bind_rows(
    replication_camera %>%
      filter(Contrast == AvsB, Level == "Layer", Correlation_mode == "fixed_0.01",
             GeneSet %in% c("Vitamin B9 (Folate)_CUS", "Vitamin B12_CUS", "Vitamin B5 / CoA_CUS")) %>%
      transmute(Target_type = "camera layer (fixed)", Target = GeneSet, Ref_FDR,
                Ref_effect = Ref_Direction, Rep_effect = Rep_Direction, Rep_p, Rep_FDR, Same_sign, Replicated_nominal),
    replication_null %>%
      filter(Contrast == AvsB, GeneSet %in% c("Magnesium", "Zinc", "Vitamin B5 / CoA", "Vitamin B9 (Folate)")) %>%
      transmute(Target_type = "signed matched null", Target = GeneSet, Ref_FDR,
                Ref_effect = sprintf("%.2f", Ref_shift), Rep_effect = sprintf("%.2f", Rep_shift),
                Rep_p, Rep_FDR, Same_sign, Replicated_nominal),
    replication_metrics %>%
      filter(Contrast == AvsB, Metric %in% c("Magnesium_CPS", "Vitamin B9 (Folate)_MITO",
                                            "Vitamin B12_CUS", "Vitamin B9 (Folate)_CUS")) %>%
      transmute(Target_type = paste("metric:", Type), Target = Metric, Ref_FDR,
                Ref_effect = sprintf("g = %.2f", Ref_g), Rep_effect = sprintf("g = %.2f", Rep_g),
                Rep_p, Rep_FDR, Same_sign, Replicated_nominal)
  )
  cat("\nPRESPECIFIED PRIMARY TARGETS (pole A vs pole B):\n")
  print(replication_targets, n = Inf, width = Inf)
  cat("Primary targets replicated (same sign & p < 0.05): ",
      sum(replication_targets$Replicated_nominal, na.rm = TRUE), " / ", nrow(replication_targets), "\n", sep = "")

  ## Figure 16: effect-size agreement, pole A vs pole B
  fig16_df <- replication_metrics %>% filter(Contrast == AvsB) %>%
    mutate(Status = case_when(Replicated_nominal ~ "Replicated (same sign, p < 0.05)",
                              Ref_significant & Same_sign ~ "Same sign, not significant",
                              Ref_significant ~ "Opposite sign",
                              TRUE ~ paste0("Not significant in ", REFERENCE_LABEL)))
  if (nrow(fig16_df) > 0) {
    rho16 <- suppressWarnings(cor(fig16_df$Ref_g, fig16_df$Rep_g, method = "spearman", use = "complete.obs"))
    p_fig16 <- ggplot(fig16_df, aes(x = Ref_g, y = Rep_g, color = Status, shape = Type)) +
      geom_hline(yintercept = 0, color = "grey80") + geom_vline(xintercept = 0, color = "grey80") +
      geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey50") +
      geom_point(size = 2, alpha = 0.85) +
      geom_text(data = fig16_df %>% filter(Replicated_nominal & abs(Rep_g) > 0.8),
                aes(label = Metric), size = 2.2, vjust = -0.7, check_overlap = TRUE, show.legend = FALSE) +
      scale_color_manual(values = setNames(
        c("#B2182B", "#EF8A62", "#2166AC", "grey70"),
        c("Replicated (same sign, p < 0.05)", "Same sign, not significant",
          "Opposite sign", paste0("Not significant in ", REFERENCE_LABEL)))) +
      labs(title = paste0("Cross-platform replication: ", AvsB),
           subtitle = sprintf(paste0("x = ", REFERENCE_LABEL, " (reference), y = ", PLATFORM, " | Spearman rho of Hedges g = %.2f"), rho16),
           x = paste0("Hedges g, ", REFERENCE_LABEL), y = paste0("Hedges g, ", PLATFORM), color = NULL, shape = NULL) +
      theme_cof + theme(legend.position = "bottom", legend.box = "vertical")
    ggsave(file.path(COF_OUTDIR, "Figure16_CrossPlatform_Replication.png"), p_fig16,
           width = 9, height = 8, dpi = 300, bg = "white")
  }
}


## ============================================================================
## 19. EXCEL OUTPUT
## ============================================================================

output_file <- file.path(COF_OUTDIR, paste0("Cofactor_Architecture_", COHORT_ID, "_v5_0.xlsx"))

pkg_versions <- vapply(c("dplyr", "tidyr", "limma", "effsize", "ggplot2", "writexl", "readxl"),
                       function(p) as.character(utils::packageVersion(p)), character(1))
run_metadata <- tibble(
  Field = c("Framework_version", "Cohort_ID", "Platform", "Case_group_label", "Run_date",
            "Workbook_file", "Workbook_content_MD5", "Workbook_rows", "Systems",
            "N_Control", "N_Disease", "N_TH2_TH17_pole", "N_TH1_Tfh_Treg_Tr1_pole",
            "Replication_reference", "R_version", paste0("pkg_", names(pkg_versions))),
  Value = c(FRAMEWORK_VERSION, COHORT_ID, PLATFORM, DISEASE_LABEL, format(Sys.time(), "%Y-%m-%d %H:%M"),
            basename(VITAMIN_GENE_WORKBOOK), WORKBOOK_CONTENT_MD5, nrow(cofactor_workbook), n_distinct(cofactor_workbook$System),
            sum(cof_analysis$Pole == "Control", na.rm = TRUE), sum(cof_analysis$Pole != "Control", na.rm = TRUE),
            sum(cof_analysis$Pole == "Effector", na.rm = TRUE), sum(cof_analysis$Pole == "Adaptive", na.rm = TRUE),
            ifelse(is.na(REPLICATION_REFERENCE), "none", REPLICATION_REFERENCE),
            R.version.string, unname(pkg_versions))
)

write_xlsx(
  relabel_sheets(list(
    Run_Metadata           = run_metadata,
    Platform_System_Check  = platform_system_check,
    Open_Decisions         = open_decisions,
    Replication_Summary    = replication_summary,
    Replication_Targets    = replication_targets,
    Replication_Metrics    = replication_metrics,
    Replication_Camera     = replication_camera,
    Replication_MatchedNull = replication_null,
    Volcano_Labeled_Genes  = volcano_labeled_genes,
    Background_Rate        = background_rate,
    Camera_Results         = camera_results,
    Matched_Null_Test      = matched_null_results,
    OXPHOS_Adjusted_Tests  = oxphos_adjusted_tests,
    Gene_Pole_OXPHOS_Adj   = gene_pole_oxphos_adjusted,
    Mito_Covariate_Genes   = mito_covariate_genes,
    Mito_Covariate_Scores  = mito_cov,
    Mito_Covariate_by_Pole = covariate_pole_diff,
    Gene_Disease_vs_Control    = gene_asd_vs_control,
    Gene_Pole_Contrasts    = gene_pole_contrasts,
    Gene_Overview_Wide     = gene_overview_wide,
    Compartment_Gene_Map   = compartment_gene_map,
    Compartment_Coverage   = compartment_coverage,
    Compartment_Scores     = comp_analysis,
    Compartment_Pole_Tests = compartment_pole_results,
    Compartment_Correlations = compartment_correlations,
    CoreOnly_vs_Primary    = core_vs_primary,
    Shared_Gene_Audit      = shared_gene_audit,
    Layer_Codes_Used       = cofactor_dictionary %>% distinct(System, RawLayer, HarmonizedLayer, Compartment, Compartment_Source) %>%
      arrange(System, HarmonizedLayer, RawLayer),
    Dictionary_Audit       = dictionary_audit,
    Alias_Rescue           = alias_used,
    Gene_Dictionary_Full   = cofactor_dictionary,
    Gene_Dictionary_Scored = cof_map,
    Platform_Coverage      = cof_coverage,
    Platform_Coverage_Detail = cof_coverage_detail,
    Sample_Cofactor_Scores = cof_analysis,
    Metabolic_Ref_Summary  = metabolic_reference_summary,
    Metabolic_Ref_Poles    = metabolic_reference_poles,
    Metabolic_Delta_AvE     = metabolic_delta_Adaptive_vs_Effector,
    Delta_TAO_AvE           = TAO_delta_Adaptive_vs_Effector,
    Group_Summary          = cof_group_summary,
    Control_vs_Subtypes    = cof_group_comparisons,
    Pole_Comparisons        = cof_pole_results,
    Acquisition_Imbalance   = cof_acquisition_screen,
    Subgroup_Screen         = cof_subgroup_screen,
    Continuous_Correlations = cof_correlations,
    PoleSpecific_Correlations = cof_pole_specific_correlations,
    Gene_Overlap_Audit      = cofactor_overlap_audit,
    NoOverlap_Coverage      = cof_noov_coverage,
    NoOverlap_Pole_Results  = overlap_sensitivity_poles,
    NoOverlap_Correlations  = overlap_sensitivity_correlations,
    NoOverlap_Direction     = overlap_direction_check,
    Staged_Regressions      = cof_interactions
  )),
  output_file
)


## ============================================================================
## 20. CONSOLE SUMMARY
## ============================================================================

cat("\n============================================================\n")
cat("COFACTOR ARCHITECTURE ANALYSIS COMPLETE --", COHORT_ID, "|", FRAMEWORK_VERSION, "\n")
cat("============================================================\n")
cat("\nOutput workbook:\n"); cat(output_file, "\n")

cat("\n\nOpen decisions still needed before this module set can be frozen:\n")
if (nrow(open_decisions) == 0) {
  cat("(none)\n")
} else {
  print(open_decisions, width = Inf)
}

for (cs in c("Effector_vs_Control", "Adaptive_vs_Control", "Adaptive_vs_Effector")) {
  cat("\n\nStrongest", cs, "effects (by |Hedges g|):\n")
  print(
    cof_pole_results %>% filter(Contrast == cs) %>% arrange(dplyr::desc(abs(Hedges_g))) %>%
      dplyr::select(Metric, N_Lo, N_Hi, Hedges_g, Wilcox_p, p_adj_BH) %>%
      head(15)
  )
}

cat("\n\nCAS/CUG acquisition-imbalance screen -- disease-general acquisition candidates:\n")
if (any(cof_acquisition_screen$CAS_reduced_both_poles_candidate, na.rm = TRUE)) {
  print(
    cof_acquisition_screen %>% filter(CAS_reduced_both_poles_candidate) %>%
      dplyr::select(System, CAS_Effector_g, CAS_Effector_p, CAS_Adaptive_g, CAS_Adaptive_p)
  )
} else {
  cat("(none)\n")
}

cat("\n\nPer-sample subgroup screen -- Low_Acquisition prevalence and pole concentration:\n")
if (nrow(cof_subgroup_screen) > 0) {
  print(
    cof_subgroup_screen %>%
      dplyr::select(System, N_Case, N_Low_Acquisition, Pct_Low_Acquisition,
                     N_Low_in_Effector, N_Low_in_Adaptive,
                     FlignerKilleen_p, AIPAH_LowVsRest_Wilcox_p)
  )
} else {
  cat("(none)\n")
}

for (tgt in c(
  "AIPA_H",
  "tau_z",
  if (HAVE_GLOBAL_GAP) "Global_Gap",
  if (HAVE_CYTOSOLIC_GAP) "Cytosolic_Gap"
)) {
  cat("\n\nStrongest", tgt, "associations (Spearman, Disease only):\n")
  print(
    cof_correlations %>% filter(X == tgt, Method == "spearman") %>%
      arrange(p_adj_BH) %>%
      dplyr::select(Y, n, rho, p_raw, p_adj_BH) %>%
      head(15)
  )
}

cat("\n\nSignificant AIPA-H x tau_z interaction terms (FDR < 0.05):\n")
if (nrow(cof_interactions) > 0) {
  print(
    cof_interactions %>% filter(Term == "AIPA_H:tau_z", Moderator == "tau_z", p_adj_BH < 0.05) %>%
      arrange(p_adj_BH)
  )
} else {
  cat("(none -- no interaction models were fit; check sample sizes)\n")
}

if (HAVE_GLOBAL_GAP) {
  cat("\n\nSignificant AIPA-H x Global_Gap interaction terms (FDR < 0.05):\n")
  print(
    cof_interactions %>% filter(Term == "AIPA_H:Global_Gap", Moderator == "Global_Gap", p_adj_BH < 0.05) %>%
      arrange(p_adj_BH)
  )
}

if (HAVE_CYTOSOLIC_GAP) {
  cat("\n\nSignificant AIPA-H x Cytosolic_Gap interaction terms (FDR < 0.05):\n")
  print(
    cof_interactions %>% filter(Term == "AIPA_H:Cytosolic_Gap", Moderator == "Cytosolic_Gap", p_adj_BH < 0.05) %>%
      arrange(p_adj_BH)
  )
}

cat("\n\nTAO-2 + two Gap polarized displacements (Adaptive - Effector):\n")
print(metabolic_delta_Adaptive_vs_Effector, width = Inf)

cat("\n============================================================\n")
cat("STILL NOT IMPLEMENTED THIS RUN (see header comment for detail):\n")
cat(" - Cross-platform replication / meta-analysis vs the other 6 cohorts\n")
cat(" - Inflammation / leukocyte-composition covariates (OXPHOS program adjustment IS implemented)\n")
cat(" - Leave-one-gene-out sensitivity (Core-only IS implemented in v3.1, Section 18b-D)\n")
cat(" - Overlap exclusion only works if AIPA/TAO/Gap gene sets are in the session\n   or filled in AIPA_/TAO_/GAP_GENES_MANUAL (Section 17b)\n")
cat(" - Model 3 (restricted, collinearity-checked regression) -- needs manual\n")
cat("   selection of primary modules once cross-cohort results are available\n")
cat("============================================================\n")
cat("DICTIONARY FREEZE CHECK:\n")
cat(" - CAS/CPS/CUS/CRS are read directly from the workbook Functional Layer Code column\n")
cat(" - One code per gene; no script-side layer map, no gene-level override, no REGULATORY category\n")
cat(" - Workbook integrity is locked by EXPECTED_WORKBOOK_CONTENT_MD5 (table content, not file bytes)\n")
cat(" - Layers absent by curation: CRS for B1/B2/B12, CPS for Vitamin C, CUS for Vitamin E/Magnesium\n")
cat(" - Single-gene layers are listed in the Dictionary_Audit sheet: report them gene-wise\n")
cat("============================================================\n")
cat("Figures saved in:\n"); cat(COF_OUTDIR, "\n")
cat("  Figure1  Coverage heatmap\n")
cat("  Figure2  Three-state trajectory by primary harmonized layer (CAS/CPS/CUS/CRS)\n")
cat("  Figure3a/b/c  Forest plots: Effector-vs-Control / Adaptive-vs-Control / Adaptive-vs-Effector\n")
cat("  Figure4a/b/c  CUG/PAC maps for the same three contrasts\n")
cat("  Figure5  AIPA-H associations | Figure6  TAO associations",
    if (HAVE_GLOBAL_GAP) "| Figure7  Global Gap associations" else "",
    if (HAVE_CYTOSOLIC_GAP) "| Figure8  Cytosolic Gap associations" else "", "\n")
cat("  Figure9  Metabolic reference trajectories: TAO + Global Gap + Cytosolic Gap\n")
cat("  Figure10 CAS/CUG acquisition-imbalance screen\n")
cat("  Figure11 Per-sample CAS subgroup distributions (Control vs Disease)\n")
cat("  Figure12 Compartment (CYTO/MITO/NUC/MCB) x pole heatmap\n")
cat("  Figure13 Per-gene volcano, Disease vs Control (labels |log2FC| >= 0.175) | Figure13b pole volcano\n")
cat("  Figure14 OXPHOS adjustment scatter | Figure15 camera system-level heatmap\n")
cat(paste0("  Figure16 Cross-platform replication vs ", REFERENCE_LABEL, "\n"))
cat(" - Review gene_compartment_overrides (Section 3) before freezing\n")
cat("============================================================\n")


