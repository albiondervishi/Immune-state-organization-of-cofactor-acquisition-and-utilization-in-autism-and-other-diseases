###############################################################################
# ChromatinCofactor_MainFigure_v3.R
#
# One multi-panel main figure for the chromatin-cofactor model. No new
# statistics: reads the two workbooks written by your own runs and redraws.
#   ChromatinCofactor_Model_7Cohorts_v1.xlsx   (ChromatinCofactor_Model_7Cohorts_v1.R)
#   ChromatinCofactor_Network_v2.xlsx          (ChromatinCofactor_Network_v2.R)
#
#  A  Retained cofactor-chromatin couplings across diseases (forest):
#     SAM writers x B9 delta-CUSG (within disease), FAD erasers x B2 CUS
#     (disease AIPA+), JmjC x Vitamin C CAS (within disease). Each disease vs its
#     own pole-matched controls; ASD = GSE18123 two arms (random effects);
#     diamond = the five other diseases pooled (random effects); ASD vs others
#     difference test and BH q from the 7-cohort workbook.
#  B  Chromatin machinery and cofactor layers, each disease vs its OWN controls
#     (heatmap, 5 cell scores). No pooled between-disease column.
#  C  Preference beyond the shared positive axis in ASD (centred partial
#     correlation, rho minus class mean), CD4 poles AIPA+ and AIPA-, four ASD
#     cohorts; retained links solid, exploratory dashed.
#
# CHANGES FROM v2 (readability only; no data, statistic or layout logic changed)
#  - All text enlarged on the same 24 x 19 in canvas: titles, subtitles, axis and
#    strip labels, heatmap cell numbers (panel B), gene / hub / system / class
#    labels and legend in the circles (panel C). Points and lines scaled to match.
#  - Panel C: class arcs and class names moved slightly outward, and the plotting
#    window widened, so the larger gene names do not run into the arcs.
#  - Outputs go to ChromatinCofactor_MainFigure_v3/ so v2 is not overwritten.
#
# CHANGES FROM v1
#  1. Object `T` renamed to `TAO`. `T` is R's shorthand for TRUE; assigning a
#     path to it masks TRUE for the whole session.
#  2. Panel A: q and p_vs_random lookups take the first matching row. In v1 a
#     workbook with two matching rows produced a length-2 value assigned into a
#     single cell, which errors or recycles silently.
#  3. Panel B: the pooled 'ASD minus other diseases' column is removed. The other
#     diseases carry opposite signs, so their mean is not a usable reference and
#     the contrast partly measures how far they cancelled. Every cell is now one
#     disease against its own controls, and the subtitle says so.
#     B2 CAS added to the cofactor block.
#  4. Panel B gains one descriptive row: the mean beta across the four
#     chromatin-machinery rows, per disease. This is arithmetic on the betas
#     already shown - no test, no p, no q - and exists because the row-by-row
#     BH discards the across-row direction consistency (ASD is positive on all
#     four; sepsis is negative on all four).
#  5. geom_errorbarh() replaced by geom_linerange(): same plot, no deprecation
#     warning per draw. Available endpoints are also written to a text file.
#  6. Workbooks: the v1 location is used when it exists; filename search only
#     as a fallback for a file that is genuinely missing; required sheets are checked
#     up front with a message naming what is missing.
#  7. The two angle-assignment for loops in panel C replaced by one vectorised
#     helper. Identical arithmetic; a loop cannot be stepped into by a stray
#     debug()/breakpoint and swallow the lines pasted after it.
#  8. No `for` loop anywhere in this script, so a stray debug() flag or RStudio
#     breakpoint cannot step into one and swallow lines pasted after it.
#  9. Panel B shows the two pole-matched contrasts (Overall dropped; it is their
#     average and lives in the supplement), and marks ** where a chromatin module
#     also beat the 1000-module null. Both come from columns already in the
#     workbook; no new statistic is computed here.
# 10. Figure canvas size moved to FIG_W / FIG_H at the top. Text sizes are tuned
#     for the current canvas; shrinking it will need the sizes retuned.
###############################################################################

suppressPackageStartupMessages({ library(openxlsx); library(ggplot2); library(patchwork) })

## 0. INPUT -------------------------------------------------------------------
TAO <- "/Users/albion/Desktop/TAO"

# Optional: paste an exact full path here to skip the search below.
F7_PATH  <- ""
FNW_PATH <- ""

# The two workbooks are located by filename anywhere under TAO, so the script
# does not depend on the sub-folder layout. Newest copy wins if there are several.
find_wb <- function(root, fname) {
  if (!dir.exists(root)) stop(sprintf("TAO folder does not exist: %s", root), call. = FALSE)
  pat  <- paste0("^", gsub(".", "\\.", fname, fixed = TRUE), "$")
  hits <- list.files(root, pattern = pat, recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  hits <- hits[!startsWith(basename(hits), "~$")]          # drop Excel lock files
  if (!length(hits)) stop(sprintf(
    "Could not find '%s' anywhere under:\n  %s\nEither move/rename it, or paste its full path into F7_PATH / FNW_PATH at the top.",
    fname, root), call. = FALSE)
  if (length(hits) > 1) {
    hits <- hits[order(file.mtime(hits), decreasing = TRUE)]
    message(sprintf("Several copies of '%s'; using the newest:\n  %s", fname, paste(hits, collapse = "\n  ")))
  }
  hits[1]
}
# Order: F7_PATH / FNW_PATH if set -> the original v1 location if it exists ->
# search by filename. The v1 location wins whenever it is there, so the script
# cannot silently pick up a different copy of a workbook that v1 read correctly.
resolve <- function(manual, expected, root, fname) {
  if (nzchar(manual))        return(manual)
  if (file.exists(expected)) return(expected)
  message(sprintf("Not at the expected location:\n  %s\nSearching under %s ...", expected, root))
  find_wb(root, fname)
}
F7  <- resolve(F7_PATH,  file.path(TAO, "ChromatinCofactor_7Cohorts_v1/ChromatinCofactor_Model_7Cohorts_v1.xlsx"),
               TAO, "ChromatinCofactor_Model_7Cohorts_v1.xlsx")
FNW <- resolve(FNW_PATH, file.path(TAO, "AIPA_Frozen_CUSG_Validation/ChromatinCofactor_Network_v2/ChromatinCofactor_Network_v2.xlsx"),
               TAO, "ChromatinCofactor_Network_v2.xlsx")
cat("Model workbook  :", F7,  "\n")
cat("Network workbook:", FNW, "\n")

OUT_DIR <- file.path(TAO, "ChromatinCofactor_MainFigure_v3")
UNIT_ORDER <- c("ASD (pooled)","Sepsis","SLE","Crohn","Allergy","Dementia")
UNIT_LAB   <- c("ASD (pooled)" = "ASD", Sepsis = "Sepsis", SLE = "SLE", Crohn = "Crohn (CD+UC)", Allergy = "Allergy", Dementia = "Dementia (MCI+AD)")
ASD_COL <- "#B2182B"; OTH_COL <- "grey35"
FIG_W <- 24; FIG_H <- 19        # inches; text sizes below are tuned for this

## 1. HELPERS --------------------------------------------------------------------
cz <- function(r) atanh(pmin(pmax(r, -0.999), 0.999))
dl <- function(est, se) {
  ok <- is.finite(est) & is.finite(se) & se > 0; est <- est[ok]; se <- se[ok]; k <- length(est)
  if (!k) return(c(re = NA, se = NA)); w <- 1 / se^2; fe <- sum(w * est) / sum(w); Q <- sum(w * (est - fe)^2)
  tau2 <- if (k > 1) max(0, (Q - (k - 1)) / (sum(w) - sum(w^2) / sum(w))) else 0
  wr <- 1 / (se^2 + tau2); c(re = sum(wr * est) / sum(wr), se = sqrt(1 / sum(wr)))
}
fq <- function(q) ifelse(!is.finite(q), "", ifelse(q < 0.001, "q < 0.001", sprintf("q = %.3f", q)))
th <- theme_bw(base_size = 15) + theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 21),
                                      plot.title.position = "plot", plot.subtitle = element_text(size = 15.5, lineheight = 1.05), strip.background = element_rect(fill = "grey95", colour = NA))

## 2. READ -----------------------------------------------------------------------
need_sheets <- function(path, need) {
  have <- openxlsx::getSheetNames(path); miss <- setdiff(need, have)
  if (length(miss)) stop(sprintf("%s\n  is missing sheet(s): %s\n  sheets present: %s",
                                 path, paste(miss, collapse = ", "), paste(have, collapse = ", ")), call. = FALSE)
}
need_sheets(F7,  c("Coupling_Per_Cohort","ASD_vs_Others_Coupling","Levels_byDisease","Coupling_byDisease"))
need_sheets(FNW, c("Centred_Edges","Node_ASD_vs_Control"))

CP  <- read.xlsx(F7, sheet = "Coupling_Per_Cohort"); XC <- read.xlsx(F7, sheet = "ASD_vs_Others_Coupling")
LB  <- read.xlsx(F7, sheet = "Levels_byDisease")
CEN <- read.xlsx(FNW, sheet = "Centred_Edges");     NB <- read.xlsx(FNW, sheet = "Node_ASD_vs_Control")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

## 3. PANEL A - retained couplings across diseases ----------------------------------
SEL <- data.frame(Link = c("R1","R2","R3"), Stratum = c("Disease","Disease AIPA+","Disease"),
                  Title = c("SAM writers x B9\ndelta-CUSG", "FAD erasers x B2 CUS\n(AIPA+ pole)", "JmjC KDMs x\nVitamin C CAS"))
A <- do.call(rbind, lapply(seq_len(nrow(SEL)), function(i) { s <- SEL[i, ]
  d <- CP[CP$Link == s$Link & CP$Stratum == s$Stratum & is.finite(CP$rho), ]
  per <- do.call(rbind, lapply(split(d, d$Unit), function(u) { r <- dl(cz(u$rho), u$se_z)
    data.frame(Unit = u$Unit[1], rho = tanh(r[["re"]]), lo = tanh(r[["re"]] - 1.96 * r[["se"]]), hi = tanh(r[["re"]] + 1.96 * r[["se"]]),
               beyond = if (nrow(u) == 1) u$p_vs_random < 0.05 else NA) }))
  o <- d[d$Unit != "ASD (pooled)", ]; r <- dl(cz(o$rho), o$se_z)
  per <- rbind(per, data.frame(Unit = "Other diseases (pooled)", rho = tanh(r[["re"]]), lo = tanh(r[["re"]] - 1.96 * r[["se"]]),
                               hi = tanh(r[["re"]] + 1.96 * r[["se"]]), beyond = NA))
  x <- XC[XC$Link == s$Link & XC$Stratum == s$Stratum, ]
  qlab <- if (nrow(x) >= 1) fq(x$q_diff[1]) else ""
  per$Panel <- sprintf("%s\nASD vs others: %s", s$Title, qlab); per$k <- i; per }))
# beyond-random for pooled ASD: from the 7-cohort workbook (Coupling_byDisease)
CB <- read.xlsx(F7, sheet = "Coupling_byDisease")
beyond_asd <- vapply(seq_len(nrow(SEL)), function(i) {
  v <- CB$p_vs_random[CB$Unit == "ASD (pooled)" & CB$Link == SEL$Link[i] & CB$Stratum == SEL$Stratum[i]]
  if (length(v) >= 1) isTRUE(v[1] < 0.05) else NA }, logical(1))
isASD <- A$Unit == "ASD (pooled)"
A$beyond[isASD] <- beyond_asd[A$k[isASD]]
A$Unit <- factor(A$Unit, levels = rev(c(UNIT_ORDER, "Other diseases (pooled)")))
A$Panel <- factor(A$Panel, levels = unique(A$Panel[order(A$k)]))
A$grp <- ifelse(A$Unit == "ASD (pooled)", "ASD", ifelse(A$Unit == "Other diseases (pooled)", "Pooled", "Other"))
pA <- ggplot(A, aes(rho, Unit)) + geom_vline(xintercept = 0, colour = "grey60") +
  geom_linerange(aes(xmin = lo, xmax = hi, colour = grp), linewidth = 0.9) +
  geom_point(aes(colour = grp, shape = grp, fill = ifelse(beyond %in% TRUE, grp, "none")), size = 4.8, stroke = 1.3) +
  scale_colour_manual(values = c(ASD = ASD_COL, Other = OTH_COL, Pooled = "black"), guide = "none") +
  scale_fill_manual(values = c(ASD = ASD_COL, Other = OTH_COL, Pooled = "black", none = "white"), guide = "none") +
  scale_shape_manual(values = c(ASD = 21, Other = 21, Pooled = 23), guide = "none") +
  scale_y_discrete(labels = function(x) ifelse(x %in% names(UNIT_LAB), UNIT_LAB[x], x)) +
  facet_wrap(~ Panel, nrow = 1) + coord_cartesian(xlim = c(-1, 1)) +
  scale_x_continuous(breaks = c(-1, -0.5, 0, 0.5, 1), labels = c("-1", "-0.5", "0", "0.5", "1")) +
  labs(title = "A   Cofactor-chromatin coupling in each disease\n     (delta vs pole-matched controls)",
       subtitle = "Partial Spearman rho, 95% CI, 5 cell scores.\nFilled = beyond 1000 expression-matched random modules.\nDiamond = the five other diseases pooled (random effects).\nq = ASD vs other diseases, BH.",
       x = "rho", y = NULL) + th +
  theme(strip.text = element_text(size = 13.5, lineheight = 1.05), panel.spacing.x = unit(0.9, "lines"), axis.text.y = element_text(size = 18), axis.text.x = element_text(size = 15),
        axis.title.x = element_text(size = 17))

## 4. PANEL B - levels heatmap ------------------------------------------------------
# Each disease against its OWN controls only. The pooled "ASD minus other diseases"
# column from v1/v2a is removed: the other diseases carry opposite signs (sepsis
# -1.38 against Crohn +0.24 on JmjC, for instance), so their mean is not a
# meaningful reference and the contrast partly measures how well they cancelled.
CHROM    <- c("JmjC","SAM_Writers","FAD_Erasers","HUSH")
ROWS     <- c(JmjC = "JmjC KDMs", SAM_Writers = "SAM writers", FAD_Erasers = "FAD erasers", HUSH = "HUSH",
              B2_CAS = "B2 CAS", B9_CAS = "B9 CAS", B12_CAS = "B12 CAS", VitC_CAS = "Vitamin C CAS",
              B9_CUSG = "B9 CUSG", B12_CUSG = "B12 CUSG")
MEAN_LAB <- "Mean of the 4 rows"
BLK_LEV  <- c("Chromatin machinery", "Chromatin mean", "Cofactor layer")

# Endpoint names in the workbook are matched flexibly, because B2 CAS may not be
# spelled "B2_CAS". Order tried: exact -> same ignoring case and punctuation ->
# same set of tokens (so CAS_B2 matches B2_CAS) -> a name containing all tokens
# (shortest wins). Whatever is chosen is printed, so a wrong match is visible.
have_ep <- sort(unique(LB$Endpoint[LB$Contrast == "Overall"]))
cat("\nPanel B - endpoints present in Levels_byDisease (Contrast == 'Overall'):\n  ",
    paste(have_ep, collapse = ", "), "\n", sep = "")
writeLines(c("Endpoints in Levels_byDisease (Contrast == 'Overall'):", have_ep),
           file.path(OUT_DIR, "Available_endpoints.txt"))
nrm  <- function(x) toupper(gsub("[^A-Za-z0-9]", "", x))
tks  <- function(x) lapply(strsplit(toupper(x), "[^A-Za-z0-9]+"), function(v) sort(v[nzchar(v)]))
pick_ep <- function(want, have) {
  if (want %in% have) return(want)
  h <- have[nrm(have) == nrm(want)];                 if (length(h)) return(h[1])
  tw <- tks(want)[[1]]; th <- tks(have)
  h <- have[vapply(th, function(v) identical(v, tw), logical(1))]; if (length(h)) return(h[1])
  h <- have[vapply(th, function(v) all(tw %in% v),   logical(1))]
  if (length(h)) return(h[order(nchar(h))][1])
  NA_character_
}
ep_map <- vapply(names(ROWS), pick_ep, character(1), have = have_ep)
rep_lines <- ifelse(is.na(ep_map),
                    sprintf("  %-12s -> NOT FOUND, row dropped", names(ep_map)),
                    ifelse(ep_map != names(ep_map),
                           sprintf("  %-12s -> matched to '%s'", names(ep_map), ep_map), NA_character_))
rep_lines <- rep_lines[!is.na(rep_lines)]
if (length(rep_lines)) cat(paste0(rep_lines, collapse = "\n"), "\n", sep = "")
if (anyNA(ep_map)) {
  cat("  If a row you want is missing, it is not in the workbook: it has to be computed\n",
      "  in ChromatinCofactor_Model_7Cohorts_v1.R, not added here.\n", sep = "")
}
keep_w <- names(ROWS)[!is.na(ep_map)]
ROWS   <- ROWS[keep_w]
EP2ROW <- setNames(unname(ROWS), unname(ep_map[keep_w]))   # workbook name -> display label
CHROM  <- unname(ep_map[intersect(CHROM, keep_w)])         # chromatin rows, workbook names
if (!length(ROWS)) stop("Panel B: none of the requested endpoints are in Levels_byDisease.", call. = FALSE)
ROW_LEV <- rev(c(unname(EP2ROW[CHROM]), MEAN_LAB,
                 unname(EP2ROW[setdiff(names(EP2ROW), CHROM)])))

# Overall is dropped from the figure: the two poles are disjoint and exhaustive,
# so together they carry everything Overall does, split by the axis the
# hypothesis is about. Overall stays in the workbook and the supplement.
CONTRASTS <- c("AIPA+ pole-matched", "AIPA- pole-matched")
if (!"p_vs_random" %in% names(LB)) LB$p_vs_random <- NA_real_
# ** = the chromatin module also beat 1000 expression-matched random modules.
# Only defined for single-cohort units: the ASD column is two arms pooled, so it
# never carries **, exactly as in the model script's own figure.
star <- function(p, pr) ifelse(is.finite(p) & p < 0.05,
                               ifelse(is.finite(pr) & pr < 0.05, "**", "*"), "")

B <- LB[LB$Contrast %in% CONTRASTS & LB$Endpoint %in% names(EP2ROW) & LB$Unit %in% UNIT_ORDER, ]
B$Unit     <- factor(B$Unit, levels = UNIT_ORDER)
B$Contrast <- factor(B$Contrast, levels = CONTRASTS)
B$Row      <- unname(EP2ROW[B$Endpoint])
B$Block    <- ifelse(B$Endpoint %in% CHROM, "Chromatin machinery", "Cofactor layer")
B$lab      <- paste0(sprintf("%.2f", B$beta), star(B$p, B$p_vs_random))
B <- B[, c("Unit","Contrast","Row","Block","beta","lab")]

# descriptive mean across the four chromatin-machinery rows, within each contrast
BC <- B[B$Row %in% unname(EP2ROW[CHROM]), ]
Bm <- aggregate(beta ~ Unit + Contrast, data = BC, FUN = function(v) mean(v, na.rm = TRUE))
Bm$Unit     <- factor(as.character(Bm$Unit), levels = UNIT_ORDER)
Bm$Contrast <- factor(as.character(Bm$Contrast), levels = CONTRASTS)
Bm$Row      <- MEAN_LAB
Bm$Block    <- "Chromatin mean"
Bm$lab      <- sprintf("%.2f", Bm$beta)
B <- rbind(B, Bm[, c("Unit","Contrast","Row","Block","beta","lab")])
B$Row   <- factor(B$Row,   levels = ROW_LEV)
B$Block <- factor(B$Block, levels = BLK_LEV)

pB <- ggplot(B, aes(Unit, Row, fill = pmax(pmin(beta, 1), -1))) + geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = lab), size = 5.0) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-1, 1), name = "Disease vs\ncontrol beta",
                       guide = guide_colourbar(barwidth = unit(7, "cm"), barheight = unit(0.7, "cm"), title.vjust = 0.85)) +
  scale_x_discrete(labels = UNIT_LAB) + facet_grid(Block ~ Contrast, scales = "free_y", space = "free_y",
                                                  labeller = labeller(Block = label_wrap_gen(16))) +
  labs(title = "B   Level in each disease vs its own controls, at each CD4 pole",
       subtitle = paste("Standardized beta, 5 cell scores, HC3. Each cell is one disease against its OWN controls at the same pole;",
                        "no pooled between-disease contrast is shown. The two poles are disjoint and exhaustive - every sample is in",
                        "exactly one - so together they are the complete contrast. The pooled Overall estimate is their average and is",
                        "reported in the supplementary table; an effect present at one pole only is averaged away there.",
                        "* = p < 0.05, uncorrected.  ** = the chromatin module also beat 1000 expression-matched random modules",
                        "(single-cohort columns only; ASD is two arms pooled). The mean row is descriptive arithmetic on the four rows above it - no test.",
                        sep = "\n"),
       x = NULL, y = NULL) +
  th + theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 16), axis.text.y = element_text(size = 17),
             panel.grid = element_blank(), strip.text.y = element_text(angle = 0, size = 16), strip.text.x = element_text(size = 17),
             plot.subtitle = element_text(size = 13.5, lineheight = 1.05), legend.position = "bottom",
             legend.title = element_text(size = 15), legend.text = element_text(size = 14))

## 5. PANEL C - centred circles, AIPA+ and AIPA- -----------------------------------
CLASS_COL <- c("SAM writer" = "#1F77B4", "FAD eraser" = "#D4AC0D", "Fe/2-OG JmjC" = "#7D3C98", "Fe/2-OG TET" = "#C2185B",
               "HAT (acetyl-CoA)" = "#2E8B57", "Sirtuin (NAD+)" = "#E67E22", "HDAC I (Zn)" = "#5D6D7E", "ATP remodeler" = "#8B4513",
               "HUSH" = "#17A2B8", "KRAB" = "#48C9B0", "WRAD" = "#5DADE2", "PRC2 core" = "#A569BD", "UHRF1" = "#EC7063")
CLASS_MATCH <- list("SAM writer" = c("B9","B12","SAM"), "FAD eraser" = "B2", "Fe/2-OG JmjC" = c("Iron","VitC"), "Fe/2-OG TET" = c("Iron","VitC"),
                    "HAT (acetyl-CoA)" = "B5", "Sirtuin (NAD+)" = "B3", "HDAC I (Zn)" = "Zinc", "ATP remodeler" = "Energy", "HUSH" = "B12")
SYS_ORDER <- c("B2","B3","B5","B6","B9","B12","SAM","Iron","VitC","Zinc","Energy"); LAYER_ORDER <- c("CAS","CPS","CUS","CUSG","supply","TCA")
RET_HUBS <- c(B9_CUSG = "retained", B2_CUS = "retained", VitC_CAS = "retained", B12_CUSG = "exploratory")
C_MIN <- 0.15; N_DICT <- 60; N_OTHER <- 15
LT <- c(retained = "solid", exploratory = "42", out = "13", dictionary = "1343")
CEN$HubSystem <- ifelse(CEN$Hub == "SAM_supply", "SAM", ifelse(CEN$Hub == "Energy_TCA", "Energy", sub("_[A-Za-z]+$", "", CEN$Hub)))
CEN$Layer <- ifelse(CEN$Hub == "SAM_supply", "supply", ifelse(CEN$Hub == "Energy_TCA", "TCA", sub("^.*_", "", CEN$Hub)))
hubs <- unique(CEN[, c("Hub","HubSystem","Layer")]); hubs <- hubs[order(match(hubs$HubSystem, SYS_ORDER), match(hubs$Layer, LAYER_ORDER)), ]
# Angles without a for loop: a loop here opens a debug browser if any breakpoint
# or debug() flag is set, and then pasted lines are swallowed as debugger input,
# leaving `ang` empty. Same arithmetic, one expression.
spread <- function(sizes, gap) {
  off <- head(c(0, cumsum(sizes + gap)), length(sizes))
  list(ang = unlist(Map(function(o, n) o + seq_len(n) - 1, off, sizes), use.names = FALSE),
       k   = sum(sizes + gap))
}
hsz <- rle(as.character(hubs$HubSystem))$lengths
sp  <- spread(hsz, 0.6)
hubs$theta <- pi / 2 - 2 * pi * sp$ang / sp$k; sys_theta <- tapply(hubs$theta, hubs$HubSystem, mean)
genes <- unique(CEN[, c("Gene","Class")])
cls_theta <- sapply(unique(genes$Class), function(c) { m <- intersect(CLASS_MATCH[[c]], names(sys_theta))
  if (!length(m)) sys_theta[["SAM"]] - 0.4 else atan2(mean(sin(sys_theta[m])), mean(cos(sys_theta[m]))) })
cls_ord <- names(sort((pi / 2 - cls_theta) %% (2 * pi))); genes <- genes[order(match(genes$Class, cls_ord), genes$Gene), ]
gsz <- as.integer(table(factor(genes$Class, levels = cls_ord)))
sp2 <- spread(gsz, 1.5)
genes$theta <- pi / 2 - 2 * pi * sp2$ang / sp2$k
cm <- function(t) atan2(mean(sin(t)), mean(cos(t))); mc <- intersect(cls_ord, names(CLASS_MATCH))
dlt <- sapply(mc, function(c) cls_theta[[c]] - cm(genes$theta[genes$Class == c])); nw <- sapply(mc, function(c) sum(genes$Class == c))
genes$theta <- genes$theta + atan2(sum(nw * sin(dlt)), sum(nw * cos(dlt)))
RH <- 1.38; RG <- 2.15; hubs$x <- RH * cos(hubs$theta); hubs$y <- RH * sin(hubs$theta); genes$x <- RG * cos(genes$theta); genes$y <- RG * sin(genes$theta)
POS <- rbind(data.frame(Node = hubs$Hub, x = hubs$x, y = hubs$y), data.frame(Node = genes$Gene, x = genes$x, y = genes$y))
bez <- function(x0, y0, x1, y1, n = 25, pull = 0.45) { cx <- (x0 + x1) / 2 * pull; cy <- (y0 + y1) / 2 * pull; t <- seq(0, 1, length.out = n)
  data.frame(x = (1 - t)^2 * x0 + 2 * (1 - t) * t * cx + t^2 * x1, y = (1 - t)^2 * y0 + 2 * (1 - t) * t * cy + t^2 * y1) }
circle <- function(nw, title) {
  d <- CEN[CEN$Network == nw & is.finite(CEN$centred), ]; d$val <- d$centred
  dm <- d[d$Status_v41 != "other" & abs(d$val) >= C_MIN, ]; keep <- dm$Status_v41 %in% c("retained","exploratory")
  dm <- rbind(dm[keep, ], head(dm[!keep, ][order(-abs(dm$val[!keep])), ], max(0, N_DICT - sum(keep))))
  do <- d[d$Status_v41 == "other", ]; do <- head(do[order(-abs(do$val)), ], N_OTHER)
  ed <- rbind(data.frame(Gene = dm$Gene, Hub = dm$Hub, val = dm$val, kind = dm$Status_v41), data.frame(Gene = do$Gene, Hub = do$Hub, val = do$val, kind = rep("other", nrow(do))))
  cat(sprintf("Panel C %-10s edges drawn: %4d  (retained/exploratory %d, other dictionary %d, other %d)\n",
              nw, nrow(ed), sum(ed$kind %in% c("retained","exploratory")),
              sum(!ed$kind %in% c("retained","exploratory","other")), sum(ed$kind == "other")))
  if (nrow(ed) > 150) warning(sprintf("Panel C %s: %d edges drawn; v1 drew about 75. Check that FNW is the workbook you expect.", nw, nrow(ed)), call. = FALSE)
  a <- POS[match(ed$Gene, POS$Node), ]; b <- POS[match(ed$Hub, POS$Node), ]
  cv <- do.call(rbind, lapply(seq_len(nrow(ed)), function(i) cbind(bez(a$x[i], a$y[i], b$x[i], b$y[i]), id = i, ed[i, c("val","kind")])))
  cv$col <- ifelse(cv$val > 0, ifelse(cv$kind == "other", "#E8A39B", "#C0392B"), ifelse(cv$kind == "other", "#9DB9D8", "#2E6DA4"))
  ctr <- sub("ASD ", "", nw); beta <- setNames(NB$beta_ASD_vs_Control[NB$Contrast == ctr], NB$Node[NB$Contrast == ctr])
  g <- genes; g$beta <- beta[g$Gene]; h <- hubs; h$beta <- beta[h$Hub]
  hs <- ifelse(h$Hub %in% names(RET_HUBS), RET_HUBS[h$Hub], "none"); h$ring <- ifelse(hs == "retained", "#0ca30c", ifelse(hs == "exploratory", "#e0a100", "black"))
  h$stroke <- ifelse(hs == "none", 1.1, 2.6)
  g$lx <- (RG + 0.15) * cos(g$theta); g$ly <- (RG + 0.15) * sin(g$theta); g$deg <- g$theta * 180 / pi
  g$hj <- ifelse(cos(g$theta) >= 0, 0, 1); g$deg <- ifelse(cos(g$theta) >= 0, g$deg, g$deg + 180)
  h$lx <- (RH - 0.15) * cos(h$theta); h$ly <- (RH - 0.15) * sin(h$theta)
  h$deg <- h$theta * 180 / pi; h$hj <- ifelse(cos(h$theta) >= 0, 1, 0); h$deg <- ifelse(cos(h$theta) >= 0, h$deg, h$deg + 180); h$lab <- ifelse(h$Layer %in% c("supply","TCA"), h$HubSystem, h$Layer)
  st <- data.frame(Sys = names(sys_theta), x = 1.72 * cos(sys_theta), y = 1.72 * sin(sys_theta))
  ca <- do.call(rbind, lapply(cls_ord, function(c) { t <- g$theta[g$Class == c]; data.frame(Class = c, t = seq(min(t) - 0.02, max(t) + 0.02, length.out = 30)) }))
  ca$x <- 3.02 * cos(ca$t); ca$y <- 3.02 * sin(ca$t); cl <- aggregate(t ~ Class, ca, mean); cl$x <- 3.2 * cos(cl$t); cl$y <- 3.2 * sin(cl$t)
  cl$hj <- ifelse(cos(cl$t) > 0.25, 0, ifelse(cos(cl$t) < -0.25, 1, 0.5)); cl$vj <- ifelse(abs(cos(cl$t)) <= 0.25, ifelse(sin(cl$t) > 0, 0, 1), 0.5)
  ggplot() +
    geom_path(data = cv[cv$kind == "other", ], aes(x, y, group = id, linewidth = abs(val)), colour = cv$col[cv$kind == "other"], alpha = 0.45) +
    geom_path(data = cv[cv$kind != "other", ], aes(x, y, group = id, linewidth = abs(val), alpha = abs(val)),
              colour = cv$col[cv$kind != "other"], linetype = LT[cv$kind[cv$kind != "other"]]) +
    scale_linewidth(range = c(0.25, 2.3), guide = "none") + scale_alpha(range = c(0.45, 0.95), guide = "none") +
    geom_path(data = ca, aes(x, y, group = Class), colour = CLASS_COL[ca$Class], linewidth = 2.6, lineend = "round") +
    geom_text(data = cl, aes(x, y, label = Class, hjust = hj, vjust = vj), colour = CLASS_COL[cl$Class], size = 6.0, fontface = "bold") +
    geom_point(data = g, aes(x, y, fill = beta), shape = 21, size = 5.2, stroke = 1.4, colour = CLASS_COL[g$Class]) +
    geom_point(data = h, aes(x, y, fill = beta), shape = 22, size = 6.6, stroke = h$stroke, colour = h$ring) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-0.8, 0.8), oob = scales::squish, na.value = "grey92",
                         name = "ASD vs control beta\n(pole-matched)") +
    geom_text(data = g, aes(lx, ly, label = Gene, angle = deg, hjust = hj), size = 4.0) +
    geom_text(data = h, aes(lx, ly, label = lab, angle = deg, hjust = hj), size = 4.1, fontface = "bold", colour = "grey15") +
    geom_text(data = st, aes(x, y, label = Sys), size = 5.6, fontface = "bold") +
    coord_equal(xlim = c(-3.85, 3.85), ylim = c(-3.4, 3.4), clip = "off") + labs(title = title) +
    theme_void(base_size = 11) + theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 19), legend.position = "bottom", legend.key.width = unit(2.4, "cm"),
          legend.key.height = unit(0.6, "cm"), legend.title = element_text(size = 15), legend.text = element_text(size = 14), plot.margin = margin(0, 45, 0, 10))
}
pC <- (circle("ASD AIPA+", "AIPA+ pole (TH1 / Tfh / Treg / Tr1-like)") | circle("ASD AIPA-", "AIPA- pole (TH2 / TH17)")) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")
pC <- pC +
  plot_annotation(title = "C   Which cofactor layer each chromatin class prefers beyond the shared positive axis (ASD, four cohorts)",
    subtitle = sprintf("Centred partial correlation (rho minus class mean). Red = more than the class average, blue = less.\nSolid = retained link, dashed = exploratory, dotted = not supported, dot-dash = other dictionary layer; |centred| >= %.2f. Hub outline: green = retained layer, amber = exploratory.", C_MIN),
    theme = theme(plot.title = element_text(face = "bold", size = 21), plot.subtitle = element_text(size = 15.5, lineheight = 1.05)))
pC_w <- wrap_elements(full = pC)

## 6. ASSEMBLE ------------------------------------------------------------------------
top <- wrap_elements(full = pA) | wrap_elements(full = pB)
top <- top + plot_layout(widths = c(1.05, 1.4))   # two facets now, not three
fig <- top / pC_w + plot_layout(heights = c(0.72, 1)) &
  theme(plot.background = element_rect(fill = "white", colour = NA))
ggsave(file.path(OUT_DIR, "Fig_ChromatinCofactor_Main_v3.pdf"), fig, width = FIG_W, height = FIG_H)
ggsave(file.path(OUT_DIR, "Fig_ChromatinCofactor_Main_v3.png"), fig, width = FIG_W, height = FIG_H, dpi = 300, bg = "white")

## 7. SOURCE DATA + NOTES ---------------------------------------------------------------
write.csv(A,  file.path(OUT_DIR, "PanelA_source_data.csv"), row.names = FALSE)
write.csv(B,  file.path(OUT_DIR, "PanelB_levels_source_data.csv"), row.names = FALSE)
writeLines(c("Notes for the legend:",
  "ASD = GSE18123 GPL570 + GPL6244 (random effects) in panels A-B; panel C uses four ASD cohorts (GSE18123 x2, GSE42133, GSE6575).",
  "Crohn = GSE3365 CD + UC; Dementia = GSE140829 MCI + AD; each disease vs its own controls; AIPA-H defines poles only.",
  "Panel B asterisk = p < 0.05 for that disease against its own controls. No pooled between-disease",
  "  contrast is shown: the other diseases carry opposite signs, so their mean is not a usable reference.",
  "Panel B 'Mean of the 4 rows' = arithmetic mean of the four chromatin-machinery betas shown above it. Descriptive only:",
  "  no test is performed on it, because the four scores share genes and samples and their covariance is not in this workbook.",
  "  It is shown because the row-by-row BH does not capture the across-row direction consistency.",
  "Exploratory analyses; mRNA only."), file.path(OUT_DIR, "Figure_notes.txt"))
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
cat("Done:", normalizePath(OUT_DIR), "\n")
cat("Panel B mean row is DESCRIPTIVE - no p, no q. See Figure_notes.txt before writing the legend.\n")
