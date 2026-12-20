## Cofactor_DeltaAIPA_Figures_v2.R (v1 + dplyr::select fix, smaller max triangle, c/d moved right)
## Companion to Cofactor_FigureGroup_Dual_Compact_v7.R (v7 is not modified).
##
## Purpose: show the gene-level Disease - Control shift (Delta) together with each
## gene's association with AIPA-H in one view.
##   Delta = Diff_log2_<Disease>_minus_Control, read from "Volcano_Labeled_Genes" first and
##           filled from "Gene_Disease_vs_Control" for genes not in the Volcano sheet
##           (column found by regex per cohort, e.g. Diff_log2_ASD_minus_Control).
##           Genes present in both sheets must have the same Delta, otherwise the script stops.
##   AIPA  = Spearman rho(gene, AIPA-H) within disease samples only (controls excluded),
##           BH-FDR across unique cofactor genes per cohort -- identical to v7 AIPA mode.
##
## Outputs (OUT_DIR):
##   1. FigX_DeltaAIPA_compact.pdf/png   gene x cohort grid per figure group
##        triangle up/down = Delta > 0 / < 0 (disease higher / lower than control)
##        triangle size    = |Delta| (squished at DELTA_CAP)
##        fill             = Spearman rho with AIPA-H
##        black outline    = AIPA FDR < FDR_CUT
##        right counts c/d = AIPA-significant cohorts where sign(Delta) agrees / disagrees
##                           with sign(rho)
##   2. DeltaAIPA_Quadrants_AllCohorts.pdf/png
##        per cohort: x = Delta, y = rho; quadrants show whether the disease shift of a
##        gene points toward (+/+, -/-) or away from (+/-, -/+) the AIPA-H-associated pattern.
##   3. DeltaAIPA_SystemAlignment.pdf/png
##        cofactor system x cohort: Spearman correlation across genes between Delta and rho
##        (descriptive; genes are not independent, so no inferential p-value is plotted).
##   4. DeltaAIPA_Results.xlsx + CSVs     all cell-level values, counts, alignment table, audit.
##
## This script does not calculate or change CAS/CPS/CUS/CRS or CUGS.

DEFAULT_IN_DIR <- path.expand("~/Desktop/TAO/Cofactors/Chat GPT Cofactors /Data_Excel_v5")
suppressPackageStartupMessages({
  library(readxl); library(dplyr); library(tidyr)
  library(ggplot2); library(patchwork)
})
HAS_REPEL <- requireNamespace("ggrepel", quietly = TRUE)
HAS_WRITEXL <- requireNamespace("writexl", quietly = TRUE)

IN_DIR  <- Sys.getenv("COFACTOR_INPUT_DIR", unset = DEFAULT_IN_DIR)
OUT_DIR <- file.path(IN_DIR, "Figures_DeltaAIPA_v2")
if (!dir.exists(IN_DIR)) stop("Input folder not found: ", IN_DIR)
WORKBOOK_OVERRIDES <- character(0)
DUPLICATE_WORKBOOK_POLICY <- "error"

## ---- Delta options -----------------------------------------------------------
## Delta source sheets, in priority order. The first sheet found supplies Delta; later
## sheets fill genes that are missing (overlapping genes must agree within DELTA_AGREE_TOL).
## Set DELTA_SHEETS <- "Volcano_Labeled_Genes" to use the Volcano sheet only.
DELTA_SHEETS       <- c("Volcano_Labeled_Genes", "Gene_Disease_vs_Control")
DELTA_AGREE_TOL    <- 1e-6
DELTA_CONTRAST_OVERRIDE <- NULL   # exact Contrast value if a Delta sheet holds several contrasts
DELTA_COL_REGEX    <- "^Diff_log2_.*_minus_Control$"
DELTA_COL_OVERRIDES <- character(0)   # e.g. c(GSE65391="Diff_log2_SLE_minus_Control")
DELTA_CAP          <- NA              # NA = automatic (95th percentile of |Delta|, all cohorts)
## Rows: "volcano_any" = genes with Delta in any cohort (from any DELTA_SHEETS); "all" = every scored gene
ROW_SELECTION      <- "volcano_any"

## ---- AIPA options (same as v7) ----------------------------------------------------
AIPA_COLUMN    <- "AIPA_H"
GROUP_COLUMN   <- NULL
DISEASE_LABELS <- NULL
CONTROL_LABELS <- c("Control", "Controls", "Healthy", "HC", "Ctrl")
MIN_AIPA_N     <- 10L
GENE_COLUMN_OVERRIDES <- character(0)
FDR_CUT   <- 0.05
RHO_LIMIT <- 0.6
MIN_GENES_ALIGN <- 5L     # minimum genes per system x cohort for the alignment correlation
N_LABEL_QUAD    <- 8L     # labelled genes per cohort in the quadrant figure
SHOW_FIGURE_SUBTITLE <- FALSE  # grid figures: subtitle off (panel is integrated into the main figure)
SIG_STROKE      <- 1.0    # outline width of triangles with AIPA FDR < FDR_CUT
TRI_MAX_SIZE    <- 3.3    # max triangle size (was 4.3); keeps the largest triangles inside their row
CD_X            <- 7.85   # x position of c/d counts (was 7.6); clears the Sepsis column

## ---- Typography (matches v7) -------------------------------------------------------
FONT_GENE_MM <- 3.20; FONT_LAYER_MM <- 2.90; FONT_COUNT_MM <- 2.55
FONT_COHORT_PT <- 9.0; FONT_PANEL_PT <- 13.5; FONT_LEGEND_PT <- 8.0; FONT_CAPTION_PT <- 7.3
FIG_WIDTH_4_IN <- 12.2; FIG_ROW_HEIGHT_IN <- 0.205

COHORTS <- c(
 "GSE18123_GPL6244"="ASD 6244", "GSE18123_GPL570"="ASD 570",
 "GSE141631"="Allergy", "GSE65391"="SLE",
 "GSE3365"="IBD", "GSE140829"="Dementia", "GSE185263"="Sepsis")
FIGURES <- list(
 Fig1_B5_B7_B9_B12=c("Vitamin B5 / CoA","Vitamin B7 (Biotin)","Vitamin B9 (Folate)","Vitamin B12"),
 Fig2_B1_B2_B3_B6=c("Vitamin B1 (Thiamine)","Vitamin B2 (Riboflavin)","Vitamin B3 / NAD","Vitamin B6"),
 Fig3_A_D_E_K=c("Vitamin A","Vitamin D","Vitamin E","Vitamin K1/K2"),
 Fig4_C_Zn_Cu_Fe=c("Vitamin C","Zinc","Copper","Iron"),
 Fig5_Se_Mn_Mg=c("Selenium","Manganese","Magnesium"))
SHORT_NAMES <- c("Vitamin B5 / CoA"="B5 (CoA)", "Vitamin B7 (Biotin)"="B7 (Biotin)",
 "Vitamin B9 (Folate)"="B9 (Folate)","Vitamin B12"="B12",
 "Vitamin B1 (Thiamine)"="B1", "Vitamin B2 (Riboflavin)"="B2",
 "Vitamin B3 / NAD"="B3 (NAD)", "Vitamin B6"="B6")
LAYER_ORDER  <- c("CAS","CPS","CUS","CRS")
LAYER_ABBREV <- c(CAS="A",CPS="P",CUS="U",CRS="R")
RHO_COLOURS  <- c("#2166AC","#77ADD2","#F2F2F2","#E99878","#B2182B")

## ---- helpers -------------------------------------------------------------------
SHEET_CACHE <- new.env(parent = emptyenv())
AUDIT <- list(); INPUT_AUDIT <- list()
num <- function(x) suppressWarnings(as.numeric(x))
pick_col <- function(df, candidates, purpose, mandatory=TRUE) {
  hit <- candidates[candidates %in% names(df)]
  if (length(hit)) return(hit[1])
  if (mandatory) stop("Missing ", purpose, " column. Available: ", paste(names(df), collapse=", "))
  NULL
}
read_sheet <- function(file, sheet) {
  key <- paste(normalizePath(file), sheet, sep="::")
  if (!exists(key, envir=SHEET_CACHE, inherits=FALSE))
    assign(key, read_excel(file, sheet=sheet), envir=SHEET_CACHE)
  get(key, envir=SHEET_CACHE, inherits=FALSE)
}
collapse_annotations <- function(x) {
  x <- unique(trimws(unlist(strsplit(paste(na.omit(x), collapse=";"), ";"))))
  paste(sort(x[nzchar(x)]), collapse="; ")
}

## ---- workbooks (same resolution rule as v7) --------------------------------------
candidates <- list.files(IN_DIR, pattern="^Cofactor_Architecture_.*_v5_0.*\\.xlsx$", full.names=TRUE)
files <- setNames(vapply(names(COHORTS), function(id) {
  ff <- if (id %in% names(WORKBOOK_OVERRIDES)) unname(WORKBOOK_OVERRIDES[id]) else
    candidates[grepl(paste0("Cofactor_Architecture_", id), basename(candidates), fixed=TRUE)]
  if (!length(ff)) stop("No workbook for ", id, " in ", IN_DIR)
  if (length(ff) > 1) {
    if (DUPLICATE_WORKBOOK_POLICY != "newest") stop("Multiple workbooks for ", id, ": ",
      paste(basename(ff), collapse=", "), ". Set WORKBOOK_OVERRIDES.")
    ff <- ff[order(file.mtime(ff), decreasing=TRUE)]
  }
  ff <- normalizePath(ff[1], mustWork=TRUE)
  INPUT_AUDIT[[id]] <<- tibble(Cohort_ID=id, File=ff, MD5=unname(tools::md5sum(ff)),
                               Modified=as.character(file.mtime(ff)))
  ff
}, character(1)), names(COHORTS))

## ---- AIPA: Spearman rho within disease samples (identical logic to v7) ---------------
compute_aipa <- function(id, ff) {
  sheets <- excel_sheets(ff)
  if (!"Sample_Cofactor_Scores" %in% sheets) stop("Missing Sample_Cofactor_Scores in ", basename(ff))
  sc <- read_sheet(ff, "Sample_Cofactor_Scores")
  if (!AIPA_COLUMN %in% names(sc)) stop("Missing ", AIPA_COLUMN, " in ", basename(ff))
  group_col <- if (is.null(GROUP_COLUMN)) pick_col(sc, c("Group2","Group"), "sample group") else GROUP_COLUMN
  labels <- trimws(as.character(sc[[group_col]]))
  known <- !is.na(labels) & nzchar(labels)
  control <- known & tolower(labels) %in% tolower(trimws(CONTROL_LABELS))
  if (!any(control)) stop("No controls recognized in ", basename(ff), ": ", paste(unique(labels), collapse=", "))
  disease <- known & !control
  if (!is.null(DISEASE_LABELS)) disease <- disease & labels %in% DISEASE_LABELS
  dis <- sc[disease, , drop=FALSE]
  if ("Sample" %in% names(dis) && anyDuplicated(dis$Sample)) stop("Duplicated Sample IDs in ", basename(ff))
  aipa <- num(dis[[AIPA_COLUMN]])
  if (sum(is.finite(aipa)) < MIN_AIPA_N) stop("Too few disease samples with AIPA-H in ", basename(ff))
  ann_sheet <- intersect(c("Gene_Disease_vs_Control","Gene_Pole_Contrasts"), sheets)[1]
  if (is.na(ann_sheet)) stop("No gene annotation sheet (Layers) in ", basename(ff))
  ann <- read_sheet(ff, ann_sheet) %>% filter(!is.na(GeneSymbol), nzchar(GeneSymbol)) %>%
    group_by(GeneSymbol) %>% summarise(Layers=collapse_annotations(Layers), .groups="drop")
  res <- lapply(ann$GeneSymbol, function(g) {
    cand <- intersect(c(g, paste0(g,".y"), paste0(g,".x")), names(dis))
    col <- if (g %in% names(GENE_COLUMN_OVERRIDES)) unname(GENE_COLUMN_OVERRIDES[g]) else {
      if (length(cand) > 1) {
        ref <- num(dis[[cand[1]]]); vr <- is.finite(ref) & is.finite(aipa)
        eq <- vapply(cand[-1], function(nm) { alt <- num(dis[[nm]]); va <- is.finite(alt) & is.finite(aipa)
          identical(vr, va) && identical(rank(ref[vr]), rank(alt[va])) }, logical(1))
        if (!all(eq)) stop("Non-equivalent sample columns for ", g, ": ", paste(cand, collapse=", "))
      }
      if (length(cand)) cand[1] else NA_character_
    }
    if (is.na(col)) return(tibble(Rho=NA_real_, Rho_P=NA_real_, Rho_N=0L, Rho_Status="not_available"))
    x <- num(dis[[col]]); ok <- is.finite(x) & is.finite(aipa); n <- sum(ok)
    st <- if (n < MIN_AIPA_N) "insufficient_pairs" else if (sd(x[ok])==0 || sd(aipa[ok])==0) "constant_vector" else "tested"
    if (st != "tested") return(tibble(Rho=NA_real_, Rho_P=NA_real_, Rho_N=n, Rho_Status=st))
    ct <- suppressWarnings(cor.test(x[ok], aipa[ok], method="spearman", exact=FALSE))
    tibble(Rho=unname(ct$estimate), Rho_P=ct$p.value, Rho_N=n, Rho_Status=st)
  })
  dat <- bind_cols(ann, bind_rows(res))
  v <- is.finite(dat$Rho_P); dat$Rho_FDR <- NA_real_
  dat$Rho_FDR[v] <- p.adjust(dat$Rho_P[v], "BH")
  AUDIT[[paste0(id,"_AIPA")]] <<- tibble(Cohort_ID=id, Part="AIPA", Sheet="Sample_Cofactor_Scores",
    Column=AIPA_COLUMN, N_Disease=nrow(dis), N_Control_excluded=sum(control), N_Genes=sum(v),
    Note=paste("group column", group_col))
  dat
}

## ---- Delta: Diff_log2_<Disease>_minus_Control, read from DELTA_SHEETS in priority order ----
## The first sheet supplies Delta; later sheets only fill genes still missing.
## Genes present in more than one sheet must agree (DELTA_AGREE_TOL), otherwise the script stops.
read_delta_sheet <- function(id, ff, sheet) {
  d <- read_sheet(ff, sheet)
  if (!"GeneSymbol" %in% names(d)) stop("No GeneSymbol column in ", sheet, " of ", basename(ff))
  col <- if (id %in% names(DELTA_COL_OVERRIDES)) unname(DELTA_COL_OVERRIDES[id]) else
    grep(DELTA_COL_REGEX, names(d), value=TRUE)
  if (length(col) != 1 || !col %in% names(d)) stop("Expected one Delta column in ", basename(ff), " [", sheet,
    "], found: ", if (length(col)) paste(col, collapse=", ") else "none", ". Set DELTA_COL_OVERRIDES.")
  if ("Contrast" %in% names(d)) {
    vals <- unique(as.character(na.omit(d$Contrast)))
    if (length(vals) > 1) {
      if (is.null(DELTA_CONTRAST_OVERRIDE) || !DELTA_CONTRAST_OVERRIDE %in% vals)
        stop("Multiple contrasts in ", sheet, " of ", basename(ff), ": ", paste(vals, collapse=" | "),
             ". Set DELTA_CONTRAST_OVERRIDE.")
      d <- d[d$Contrast %in% DELTA_CONTRAST_OVERRIDE, , drop=FALSE]
    }
  }
  out <- d %>% transmute(GeneSymbol=as.character(GeneSymbol), Delta=num(.data[[col]])) %>%
    filter(!is.na(GeneSymbol), nzchar(GeneSymbol))
  ## Genes can be listed once per cofactor system; accept only identical repeated Deltas.
  bad <- out %>% filter(is.finite(Delta)) %>% group_by(GeneSymbol) %>%
    summarise(spread=diff(range(Delta)), .groups="drop") %>% filter(spread > DELTA_AGREE_TOL)
  if (nrow(bad)) stop("Conflicting Delta values for repeated genes in ", basename(ff), " [", sheet, "]: ",
                      paste(head(bad$GeneSymbol, 10), collapse=", "))
  out <- out %>% group_by(GeneSymbol) %>%
    summarise(Delta=if (all(is.na(Delta))) NA_real_ else first(na.omit(Delta)), .groups="drop") %>%
    mutate(Delta_Source=sheet, Delta_Column=col)
  AUDIT[[paste0(id,"_Delta_",sheet)]] <<- tibble(Cohort_ID=id, Part="Delta", Sheet=sheet, Column=col,
    N_Disease=NA_integer_, N_Control_excluded=NA_integer_, N_Genes=sum(is.finite(out$Delta)),
    Note="Disease minus Control, log2 scale (as exported)")
  out
}
read_delta <- function(id, ff) {
  sheets <- excel_sheets(ff)
  use <- intersect(DELTA_SHEETS, sheets)
  if (!length(use)) {
    message("None of ", paste(DELTA_SHEETS, collapse=", "), " in ", basename(ff), " -> Delta unavailable for ", id)
    return(tibble(GeneSymbol=character(0), Delta=numeric(0), Delta_Source=character(0), Delta_Column=character(0)))
  }
  acc <- NULL
  for (sh in use) {
    d <- read_delta_sheet(id, ff, sh) %>% filter(is.finite(Delta))
    if (is.null(acc)) { acc <- d; next }
    ov <- inner_join(acc, d, by="GeneSymbol", suffix=c("", ".new"))
    if (nrow(ov)) {
      diffs <- abs(ov$Delta - ov$Delta.new)
      if (any(diffs > DELTA_AGREE_TOL)) stop("Delta disagrees between ", acc$Delta_Source[1], " and ", sh,
        " in ", basename(ff), " for ", sum(diffs > DELTA_AGREE_TOL), " genes (e.g. ",
        paste(head(ov$GeneSymbol[diffs > DELTA_AGREE_TOL], 5), collapse=", "),
        "). The sheets may use different contrasts or scales; check before combining.")
      message("Delta [", id, "]: ", nrow(ov), " genes in both ", unique(acc$Delta_Source)[1], " and ", sh,
              " agree (max |diff| = ", signif(max(diffs), 2), ")")
    }
    add <- anti_join(d, acc, by="GeneSymbol")
    acc <- bind_rows(acc, add)
  }
  message("Delta [", id, "]: ", paste(names(table(acc$Delta_Source)), table(acc$Delta_Source), sep="=", collapse="; "))
  acc
}

## ---- assemble ------------------------------------------------------------------------
CELLS <- bind_rows(lapply(names(COHORTS), function(id) {
  a <- compute_aipa(id, files[[id]]); d <- read_delta(id, files[[id]])
  not_annot <- setdiff(d$GeneSymbol, a$GeneSymbol)
  if (length(not_annot)) message("Delta [", id, "]: ", length(not_annot),
    " Volcano genes lack cofactor annotation and are not plotted (listed in audit).")
  AUDIT[[paste0(id,"_unannotated")]] <<- tibble(Cohort_ID=id, Part="Delta genes without annotation",
    Sheet=paste(DELTA_SHEETS, collapse=" > "), Column=NA_character_, N_Disease=NA_integer_, N_Control_excluded=NA_integer_,
    N_Genes=length(not_annot), Note=paste(head(not_annot, 50), collapse=", "))
  a %>% left_join(d, by="GeneSymbol") %>% mutate(Cohort_ID=id, Cohort=unname(COHORTS[[id]]))
})) %>% mutate(Cohort=factor(Cohort, levels=unname(COHORTS)),
  Rho_Sig = is.finite(Rho) & is.finite(Rho_FDR) & Rho_FDR < FDR_CUT,
  Agree   = is.finite(Delta) & is.finite(Rho) & Delta != 0 & sign(Delta) == sign(Rho),
  Quadrant = case_when(!is.finite(Delta) | !is.finite(Rho) ~ NA_character_,
    Delta >= 0 & Rho >= 0 ~ "Up in disease / +AIPA", Delta < 0 & Rho < 0 ~ "Down in disease / -AIPA",
    Delta >= 0 & Rho < 0 ~ "Up in disease / -AIPA", TRUE ~ "Down in disease / +AIPA"))

if (is.na(DELTA_CAP)) {
  DELTA_CAP <- signif(quantile(abs(CELLS$Delta), .95, na.rm=TRUE), 2)
  if (!is.finite(DELTA_CAP) || DELTA_CAP <= 0) DELTA_CAP <- 0.5
}
message("Delta size cap (|log2|): ", DELTA_CAP)

layer_map <- CELLS %>% distinct(GeneSymbol, Layers) %>% filter(!is.na(Layers)) %>%
  separate_rows(Layers, sep=";\\s*") %>%
  mutate(System=sub(":(CAS|CPS|CUS|CRS)$", "", Layers), Layer=sub("^.*:", "", Layers)) %>%
  filter(Layer %in% LAYER_ORDER) %>% distinct(GeneSymbol, System, Layer)
conf <- layer_map %>% count(System, GeneSymbol) %>% filter(n > 1)
if (nrow(conf)) stop("Conflicting within-system layer assignments: ",
  paste(paste(conf$System, conf$GeneSymbol, sep=":"), collapse="; "))
row_genes <- if (ROW_SELECTION == "all") unique(layer_map$GeneSymbol) else
  unique(CELLS$GeneSymbol[is.finite(CELLS$Delta)])

get_genes <- function(system) layer_map %>% filter(System==system, GeneSymbol %in% row_genes) %>%
  mutate(Layer=factor(Layer, levels=LAYER_ORDER)) %>% arrange(Layer, GeneSymbol) %>% mutate(Row=row_number())

## ---- Figure 1: Delta-direction triangles coloured by AIPA rho -------------------------
DIR_SHAPES <- c("Disease > Control"=24, "Disease < Control"=25, "Delta unavailable"=21)
SIG_LAB <- paste0("AIPA FDR < ", FDR_CUT)
panel <- function(system, letter, n_max) {
  genes <- get_genes(system)
  cells <- expand_grid(GeneSymbol=genes$GeneSymbol, Cohort=factor(unname(COHORTS), levels=unname(COHORTS))) %>%
    left_join(genes %>% dplyr::select(GeneSymbol, Row), by="GeneSymbol") %>%
    left_join(CELLS %>% dplyr::select(Cohort, GeneSymbol, Delta, Rho, Rho_FDR, Rho_Sig, Agree, Rho_Status),
              by=c("Cohort","GeneSymbol")) %>%
    mutate(X=as.integer(Cohort),
      Missing = is.na(Rho_Status) | Rho_Status=="not_available",
      Dir = factor(case_when(is.finite(Delta) & Delta > 0 ~ "Disease > Control",
                             is.finite(Delta) & Delta < 0 ~ "Disease < Control",
                             TRUE ~ "Delta unavailable"), levels=names(DIR_SHAPES)),
      DeltaS = ifelse(is.finite(Delta), pmin(abs(Delta), DELTA_CAP), NA_real_),
      RhoC = pmax(pmin(Rho, RHO_LIMIT), -RHO_LIMIT),
      Ring = ifelse(Rho_Sig, SIG_LAB, "n.s."))
  g <- cells %>% group_by(GeneSymbol, Row) %>%
    summarise(C=sum(Rho_Sig & Agree, na.rm=TRUE),
              D=sum(Rho_Sig & is.finite(Delta) & Delta != 0 & !Agree, na.rm=TRUE), .groups="drop") %>%
    left_join(genes %>% dplyr::select(GeneSymbol, Layer), by="GeneSymbol") %>% mutate(Count=paste0(C,"/",D))
  dividers <- genes %>% mutate(chg=as.character(Layer)!=lag(as.character(Layer))) %>%
    filter(!is.na(chg) & chg) %>% pull(Row) - 0.5
  ttl <- if (system %in% names(SHORT_NAMES)) unname(SHORT_NAMES[system]) else system
  tri <- filter(cells, !Missing, is.finite(Rho), Dir != "Delta unavailable")
  nod <- filter(cells, !Missing, is.finite(Rho), Dir == "Delta unavailable")
  p <- ggplot() +
    geom_vline(xintercept=seq_along(COHORTS), colour="grey94", linewidth=.23) +
    geom_point(data=filter(cells, Missing), aes(X, Row), shape=4, colour="grey70", size=1.25, stroke=.35) +
    geom_text(data=filter(cells, !Missing, !is.finite(Rho)), aes(X, Row), label="-", colour="grey65", size=2.5) +
    geom_point(data=nod, aes(X, Row, fill=RhoC, colour=Ring, shape=Dir), size=1.1, stroke=.35) +
    geom_point(data=filter(tri, !Rho_Sig), aes(X, Row, fill=RhoC, colour=Ring, shape=Dir, size=DeltaS), stroke=.40) +
    geom_point(data=filter(tri, Rho_Sig), aes(X, Row, fill=RhoC, colour=Ring, shape=Dir, size=DeltaS), stroke=SIG_STROKE) +
    scale_shape_manual(values=DIR_SHAPES, limits=names(DIR_SHAPES), drop=FALSE, name="Delta direction",
      guide=guide_legend(title.position="top", order=2, override.aes=list(size=c(3,3,1.4), fill="grey70", colour="grey30", stroke=.4))) +
    scale_size_continuous(range=c(0.8, TRI_MAX_SIZE), limits=c(0, DELTA_CAP), name="Delta magnitude (log2, Disease - Control)",
      breaks=signif(DELTA_CAP*c(.25,.5,1), 2),
      guide=guide_legend(title.position="top", order=3, override.aes=list(shape=24, fill="grey70", colour="grey30", stroke=.4))) +
    scale_colour_manual(values=c(setNames("black", SIG_LAB), "n.s."="grey72"), limits=c(SIG_LAB, "n.s."),
      name="Spearman FDR (BH)", guide=guide_legend(title.position="top", order=4,
        override.aes=list(shape=24, fill="white", size=3.2, stroke=c(SIG_STROKE,.40)))) +
    scale_fill_gradientn(colours=RHO_COLOURS, limits=c(-RHO_LIMIT, RHO_LIMIT), oob=scales::squish,
      name="Spearman rho with AIPA-H", guide=guide_colourbar(title.position="top", order=1,
        barwidth=grid::unit(38,"mm"), barheight=grid::unit(3,"mm"))) +
    geom_text(data=g, aes(x=.57, y=Row, label=GeneSymbol), hjust=1, size=FONT_GENE_MM, fontface="italic") +
    geom_text(data=g, aes(x=-2.62, y=Row, label=LAYER_ABBREV[as.character(Layer)]), size=FONT_LAYER_MM, colour="grey45") +
    geom_text(data=g, aes(x=CD_X, y=Row, label=Count), size=FONT_COUNT_MM, colour="grey40") +
    annotate("text", x=CD_X, y=0.12, label="c/d", size=FONT_COUNT_MM, colour="grey35", fontface="bold") +
    scale_x_continuous(breaks=seq_along(COHORTS), labels=unname(COHORTS), position="top", expand=c(0,0)) +
    scale_y_reverse(expand=c(0,0)) +
    coord_cartesian(xlim=c(-2.96, CD_X + 0.5), ylim=c(n_max+.6, -.15), clip="off") +
    labs(title=paste0(letter, "  ", ttl), x=NULL, y=NULL) +
    theme_minimal(base_size=9) +
    theme(panel.grid=element_blank(), axis.ticks=element_blank(), axis.text.y=element_blank(),
      axis.text.x.top=element_text(angle=60, hjust=0, vjust=0, size=FONT_COHORT_PT),
      plot.title=element_text(size=FONT_PANEL_PT, face="bold", margin=margin(b=4)),
      plot.margin=margin(t=4, r=6, b=2, l=2),
      legend.title=element_text(size=FONT_LEGEND_PT), legend.text=element_text(size=FONT_LEGEND_PT))
  if (length(dividers)) p <- p + geom_hline(yintercept=dividers, colour="grey75", linewidth=.25)
  if (!nrow(genes)) p <- p + annotate("text", x=4, y=1, label="No genes with Delta", size=2.3)
  p
}

dir.create(OUT_DIR, recursive=TRUE, showWarnings=FALSE)
save_both <- function(p, base, w, h) {
  ggsave(paste0(base, ".pdf"), p, width=w, height=h, units="in")
  ggsave(paste0(base, ".png"), p, width=w, height=h, units="in", dpi=350, bg="white")
}
for (fig in names(FIGURES)) {
  sys <- FIGURES[[fig]]
  ns <- vapply(sys, function(s) nrow(get_genes(s)), integer(1)); n_max <- max(3, ns)
  letters_use <- if (fig == "Fig1_B5_B7_B9_B12") LETTERS[5:8] else LETTERS[seq_along(sys)]
  pp <- lapply(seq_along(sys), function(i) panel(sys[i], letters_use[i], n_max))
  caption <- paste0(
    "Triangle direction = sign of Delta (Diff_log2_Disease_minus_Control; sheets in priority order: ",
    paste(DELTA_SHEETS, collapse=" > "), "); size = absolute Delta (squished at ", DELTA_CAP, "). Fill = Spearman rho between gene and AIPA-H within disease samples ",
    "(controls excluded; squished at +/-", RHO_LIMIT, "); black outline = FDR < ", FDR_CUT,
    " (BH across tested unique cofactor genes, per cohort).\n",
    "Small circle = AIPA tested but Delta unavailable; x = gene unavailable; dash = rho not estimable. ",
    "A/P/U/R = CAS/CPS/CUS/CRS. c/d = AIPA-significant cohorts where sign(Delta) agrees / disagrees with sign(rho). ",
    if (ROW_SELECTION=="all") "All scored genes shown." else "Genes with Delta in any cohort shown.")
  caption <- paste(strwrap(caption, width=if (length(sys)==4) 175 else 130), collapse="\n")
  comp <- wrap_plots(pp, nrow=1) + plot_layout(guides="collect") +
    plot_annotation(subtitle=if (SHOW_FIGURE_SUBTITLE) "Disease shift (triangle) coloured by association with AIPA-H (disease samples only)" else NULL,
      caption=caption, theme=theme(plot.subtitle=element_text(size=10, colour="grey25", margin=margin(b=8)),
                                   plot.caption=element_text(size=FONT_CAPTION_PT, hjust=0, colour="grey35"))) &
    theme(legend.position="bottom", legend.box="horizontal")
  ww <- if (length(sys)==4) FIG_WIDTH_4_IN else 9.3
  hh <- max(4.3, 2.6 + 0.12*length(strsplit(caption, "\n")[[1]]) + FIG_ROW_HEIGHT_IN*n_max)
  save_both(comp, file.path(OUT_DIR, paste0(fig, "_DeltaAIPA_compact")), ww, hh)
  message(fig, ": ", paste(ns, collapse=","), " gene rows")
}

## ---- Figure 2: Delta vs rho quadrants per cohort --------------------------------------
QUAD_COL <- c("Up in disease / +AIPA"="#B2182B", "Down in disease / -AIPA"="#2166AC",
              "Up in disease / -AIPA"="#E08214", "Down in disease / +AIPA"="#5E3C99")
qd <- CELLS %>% filter(is.finite(Delta), is.finite(Rho))
cohort_stats <- qd %>% group_by(Cohort) %>% summarise(
  N_genes=n(), Spearman_Delta_vs_Rho=if (n() >= MIN_GENES_ALIGN) cor(Delta, Rho, method="spearman") else NA_real_,
  N_RhoSig=sum(Rho_Sig), N_RhoSig_Agree=sum(Rho_Sig & Agree), .groups="drop") %>%
  mutate(Label=sprintf("r = %.2f | n = %d | sig c/d = %d/%d", Spearman_Delta_vs_Rho, N_genes,
                       N_RhoSig_Agree, N_RhoSig - N_RhoSig_Agree))
lab <- qd %>% filter(Rho_Sig) %>% group_by(Cohort) %>%
  slice_max(abs(Delta)*abs(Rho), n=N_LABEL_QUAD, with_ties=FALSE) %>% ungroup()
pq <- ggplot(qd, aes(Delta, Rho)) +
  geom_hline(yintercept=0, colour="grey60", linewidth=.3) + geom_vline(xintercept=0, colour="grey60", linewidth=.3) +
  geom_point(data=filter(qd, !Rho_Sig), colour="grey78", size=1.1) +
  geom_point(data=filter(qd, Rho_Sig), aes(fill=Quadrant), shape=21, colour="black", stroke=.3, size=1.9) +
  scale_fill_manual(values=QUAD_COL, name=paste0("AIPA FDR < ", FDR_CUT)) +
  geom_text(data=cohort_stats, aes(x=-Inf, y=Inf, label=Label), hjust=-.03, vjust=1.4, size=2.3, colour="grey30", inherit.aes=FALSE) +
  facet_wrap(~Cohort, nrow=2, scales="free_x") +
  labs(x="Delta = log2 Disease - Control", y="Spearman rho with AIPA-H (disease samples)",
       caption=paste0("Grey = AIPA FDR >= ", FDR_CUT, ". r = Spearman correlation across genes between Delta and rho ",
         "(descriptive; genes are correlated, no p-value). c/d = significant genes with concordant / discordant sign. ",
         "Labels: top ", N_LABEL_QUAD, " significant genes by absolute Delta x absolute rho.")) +
  theme_bw(base_size=9) + theme(panel.grid.minor=element_blank(), legend.position="bottom",
    strip.background=element_rect(fill="grey95"), strip.text=element_text(face="bold", size=10),
    plot.caption=element_text(size=FONT_CAPTION_PT, hjust=0, colour="grey35"))
pq <- pq + if (HAS_REPEL) ggrepel::geom_text_repel(data=lab, aes(label=GeneSymbol), size=2.3, fontface="italic",
                 max.overlaps=Inf, min.segment.length=0, segment.size=.2, seed=1) else
  geom_text(data=lab, aes(label=GeneSymbol), size=2.3, fontface="italic", vjust=-.6, check_overlap=TRUE)
save_both(pq, file.path(OUT_DIR, "DeltaAIPA_Quadrants_AllCohorts"), 12.2, 7.4)

## ---- Figure 3: system-level alignment (Delta vs rho across genes) ------------------------
align <- CELLS %>% inner_join(layer_map %>% dplyr::select(GeneSymbol, System), by="GeneSymbol",
                              relationship="many-to-many") %>%
  filter(is.finite(Delta), is.finite(Rho)) %>% group_by(System, Cohort) %>%
  summarise(N_genes=n(),
    Spearman_Delta_vs_Rho=if (n() >= MIN_GENES_ALIGN && sd(Delta)>0 && sd(Rho)>0) cor(Delta, Rho, method="spearman") else NA_real_,
    Frac_SameSign=mean(Agree), N_RhoSig=sum(Rho_Sig), N_RhoSig_Agree=sum(Rho_Sig & Agree), .groups="drop")
sys_order <- unlist(FIGURES); sys_order <- c(sys_order, setdiff(unique(align$System), sys_order))
align <- align %>% mutate(System=factor(System, levels=rev(sys_order)))
pa <- ggplot(align, aes(Cohort, System)) +
  geom_tile(aes(fill=Spearman_Delta_vs_Rho), colour="white", linewidth=.6) +
  geom_text(aes(label=ifelse(is.finite(Spearman_Delta_vs_Rho), sprintf("%.2f\nn=%d", Spearman_Delta_vs_Rho, N_genes),
                             paste0("n=", N_genes))), size=2.1, lineheight=.85, colour="grey15") +
  scale_fill_gradientn(colours=RHO_COLOURS, limits=c(-1,1), na.value="grey92",
    name="Spearman r (Delta vs rho) across genes", guide=guide_colourbar(title.position="top",
      barwidth=grid::unit(45,"mm"), barheight=grid::unit(3,"mm"))) +
  scale_x_discrete(position="top", drop=FALSE) +
  labs(x=NULL, y=NULL, subtitle="Does the disease shift of each cofactor system align with its AIPA-H association?",
       caption=paste(strwrap(paste0("Positive r: genes higher in disease are those positively associated with AIPA-H (and vice versa). ",
         "Grey = fewer than ", MIN_GENES_ALIGN, " genes with both values. Descriptive only."), 120), collapse="\n")) +
  theme_minimal(base_size=9) + theme(panel.grid=element_blank(), legend.position="bottom",
    axis.text.x.top=element_text(angle=0, hjust=.5, vjust=0, size=FONT_COHORT_PT, margin=margin(b=4)),
    axis.text.y=element_text(size=9), plot.subtitle=element_text(size=10, margin=margin(b=10)),
    plot.caption=element_text(size=FONT_CAPTION_PT, hjust=0, colour="grey35"))
save_both(pa, file.path(OUT_DIR, "DeltaAIPA_SystemAlignment"), 7.6, 1.6 + .30*length(unique(align$System)))

## ---- exports ---------------------------------------------------------------------------
cells_out <- CELLS %>% dplyr::select(Cohort_ID, Cohort, GeneSymbol, Layers, Delta, Delta_Source, Delta_Column, Rho, Rho_P, Rho_FDR, Rho_N,
                              Rho_Status, Rho_Sig, Agree, Quadrant)
gene_counts <- CELLS %>% group_by(GeneSymbol, Layers) %>% summarise(
  N_Delta=sum(is.finite(Delta)), N_Up=sum(Delta>0, na.rm=TRUE), N_Down=sum(Delta<0, na.rm=TRUE),
  N_RhoSig=sum(Rho_Sig), N_RhoSig_Pos=sum(Rho_Sig & Rho>0, na.rm=TRUE), N_RhoSig_Neg=sum(Rho_Sig & Rho<0, na.rm=TRUE),
  N_RhoSig_Concordant=sum(Rho_Sig & Agree), N_RhoSig_Discordant=sum(Rho_Sig & is.finite(Delta) & Delta!=0 & !Agree),
  .groups="drop") %>% arrange(desc(N_RhoSig_Concordant + N_RhoSig_Discordant), GeneSymbol)
audit <- bind_rows(AUDIT)
settings <- tibble(Setting=c("DELTA_SHEETS","DELTA_COL_REGEX","DELTA_CAP","ROW_SELECTION","AIPA_COLUMN",
  "FDR_CUT","RHO_LIMIT","MIN_AIPA_N","MIN_GENES_ALIGN","CONTROL_LABELS"),
  Value=c(paste(DELTA_SHEETS, collapse=" > "), DELTA_COL_REGEX, DELTA_CAP, ROW_SELECTION, AIPA_COLUMN, FDR_CUT, RHO_LIMIT,
          MIN_AIPA_N, MIN_GENES_ALIGN, paste(CONTROL_LABELS, collapse="; ")))
tabs <- list(Cell_Delta_AIPA=cells_out, Gene_Counts=gene_counts, Cohort_Alignment=cohort_stats %>% dplyr::select(-Label),
             System_Alignment=align %>% mutate(System=as.character(System)), Audit=audit,
             Input_Workbooks=bind_rows(INPUT_AUDIT), Settings=settings)
for (nm in names(tabs)) write.csv(tabs[[nm]], file.path(OUT_DIR, paste0("DeltaAIPA_", nm, ".csv")), row.names=FALSE)
if (HAS_WRITEXL) writexl::write_xlsx(tabs, file.path(OUT_DIR, "DeltaAIPA_Results.xlsx"))
capture.output(sessionInfo(), file=file.path(OUT_DIR, "sessionInfo_DeltaAIPA.txt"))
message("Done. Output: ", OUT_DIR)
