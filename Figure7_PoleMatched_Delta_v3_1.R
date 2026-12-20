# =============================================================================
# Figure7_PoleMatched_Delta_v3_1.R
#
# v3.1 (layout only; all numbers identical to v3.0)
#   All text enlarged (tile numbers 6.6 -> 9 pt, labels ~ +35-45 %); sizes collected in FS_* below.
#   Right-column heatmaps (CPS, CRS) drop the repeated cofactor names and group strips,
#   which gives their tiles the width needed for the larger numbers.
#
# v3.0 (from Figure7_Combined_PoleContrast_Delta_v2_2.R)
#   Panel A now shows ONE quantity per cell: the pole-matched Delta.
#     Each cohort is split into two columns by the sign of raw AIPA-H
#       AIPA+  = AIPA-H >= 0  (TH1 / Tfh / FOXP3+ Treg / Tr1-like side)
#       AIPA-  = AIPA-H <  0  (TH2 / TH17 side)
#     applied in the same way to patients AND healthy controls.
#     NUMBER = COLOUR = Delta = patients - controls of the same pole,
#              mean log2 of the layer's genes; CUSG = (CAS + CPS)/2 - CUS (log2).
#     BORDER = Wilcoxon patients vs pole-matched controls, BH-FDR q < 0.05 within cohort.
#     GREY   = layer not defined, or fewer than MIN_CTRL controls / MIN_PAT patients in that pole.
#   Panel B (pole contrast patients vs controls) unchanged from v2.2.
#
# HOW THE LOG2 VALUES ARE OBTAINED
#   Sheet Sample_Cofactor_Scores holds each cofactor gene as a per-sample z score
#   (z = (log2 - mean) / SD over the cohort's samples). Sheet Gene_Disease_vs_Control
#   holds N, Mean and SD per group for the same genes, from which the cohort mean and SD
#   are rebuilt and z is converted back to log2. The script checks that the rebuilt
#   control and patient means equal Mean_Control / Mean_<Disease>; if a cohort fails the
#   check, that cohort is shown in z units (SD) and flagged in the log and source data.
#
# INPUT : Data_Excel_v5/Cofactor_Architecture_<cohort>_v5_0.xlsx
#           sheets Sample_Cofactor_Scores, Gene_Disease_vs_Control
#         Data_Excel_v5/Figure_19Cofactors_PoleContrast_Heatmaps_v1_1/PoleContrast_19Cofactors_PerCohort_v1_1.csv
#           (Panel B only)
# OUTPUT: Data_Excel_v5/Figure7_PoleMatched_Delta_v3_0/
# =============================================================================
suppressPackageStartupMessages({ library(readxl); library(dplyr); library(tidyr); library(ggplot2); library(patchwork) })

COF_ROOT <- Sys.getenv("COF_ROOT", path.expand("~/Desktop/TAO/Cofactors/Chat GPT Cofactors /Data_Excel_v5"))
PB_FILE  <- file.path(COF_ROOT, "Figure_19Cofactors_PoleContrast_Heatmaps_v1_1", "PoleContrast_19Cofactors_PerCohort_v1_1.csv")
OUT_DIR  <- file.path(COF_ROOT, "Figure7_PoleMatched_Delta_v3_1")
TAG <- "v3_1"
Q_CUT <- 0.05
LIM <- 0.5                         # colour limit for Delta (log2); beyond is squished
MIN_CTRL <- 5; MIN_PAT <- 5        # minimum samples per pole to show a cell
POLE_OF <- function(aipa) ifelse(aipa >= 0, "AIPA+", "AIPA−")   # same rule for patients and controls
REBUILD_TOL <- 1e-3                # max |rebuilt mean - workbook mean| accepted (log2)
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

coh_lv <- c("ASD (GPL570)", "ASD (GPL6244)", "Allergy", "Sepsis", "Dementia", "Crohn", "SLE")
coh_short <- setNames(c("ASD 570", "ASD 6244", "Allergy", "Sepsis", "Dementia", "Crohn", "SLE"), coh_lv)
cohort_files <- c("ASD (GPL570)" = "GSE18123_GPL570", "ASD (GPL6244)" = "GSE18123_GPL6244",
                  "Allergy" = "GSE141631_GPL17586", "Sepsis" = "GSE185263_RNAseq",
                  "Dementia" = "GSE140829_GPL15988", "Crohn" = "GSE3365_GPL96", "SLE" = "GSE65391_GPL10558")
cof_full <- c("Thiamine (B1)", "Riboflavin (B2)", "Niacin / NAD (B3)", "Pantothenate / CoA (B5)",
  "Vitamin B6", "Biotin (B7)", "Folate (B9)", "Vitamin B12", "Vitamin A", "Vitamin C", "Vitamin D",
  "Vitamin E", "Vitamin K1/K2", "Copper", "Iron", "Magnesium", "Manganese", "Selenium", "Zinc")
cof_short <- setNames(c("B1", "B2", "B3 / NAD", "B5 / CoA", "B6", "B7", "B9 / Folate", "B12",
  "Vit A", "Vit C", "Vit D", "Vit E", "Vit K", "Copper", "Iron", "Magnesium", "Manganese",
  "Selenium", "Zinc"), cof_full)
sys_of <- c("Thiamine (B1)" = "Vitamin B1 (Thiamine)", "Riboflavin (B2)" = "Vitamin B2 (Riboflavin)",
  "Niacin / NAD (B3)" = "Vitamin B3 / NAD", "Pantothenate / CoA (B5)" = "Vitamin B5 / CoA",
  "Vitamin B6" = "Vitamin B6", "Biotin (B7)" = "Vitamin B7 (Biotin)", "Folate (B9)" = "Vitamin B9 (Folate)",
  "Vitamin B12" = "Vitamin B12", "Vitamin A" = "Vitamin A", "Vitamin C" = "Vitamin C", "Vitamin D" = "Vitamin D",
  "Vitamin E" = "Vitamin E", "Vitamin K1/K2" = "Vitamin K1/K2", "Copper" = "Copper", "Iron" = "Iron",
  "Magnesium" = "Magnesium", "Manganese" = "Manganese", "Selenium" = "Selenium", "Zinc" = "Zinc")
grp_lv <- c("B vitamins", "Vitamins\nA, C–E, K", "Minerals")
grp_of <- setNames(c(rep(grp_lv[1], 8), rep(grp_lv[2], 5), rep(grp_lv[3], 6)), unname(cof_short))
layer_lv <- c("CAS", "CPS", "CUS", "CRS", "CUSG")
layer_name <- c(CAS = "Acquisition (CAS)", CPS = "Processing (CPS)", CUS = "Utilization (CUS)",
                CRS = "Recycling / export (CRS)", CUSG = "Utilization-supply gap (CUSG)")
find_wb <- function(cid) {
  fn <- paste0("Cofactor_Architecture_", cid, "_v5_0.xlsx")
  cand <- c(file.path(COF_ROOT, paste0("Cofactor_Architecture_", cid, "_v5_0"), fn), file.path(COF_ROOT, fn))
  hit <- cand[file.exists(cand)]; if (!length(hit)) stop("Missing workbook: ", fn); hit[1]
}

# ============================================================================
# 1. per-sample layer values (log2) and pole-matched Delta per cohort
# ============================================================================
LOG <- character(0); logm <- function(...) { m <- paste0(...); message(m); LOG <<- c(LOG, m) }
res <- list(); counts <- list()
for (lab in coh_lv) {
  f <- find_wb(cohort_files[[lab]])
  g <- read_excel(f, sheet = "Gene_Disease_vs_Control")
  dcol <- grep("^Diff_log2_.*_minus_Control$", names(g), value = TRUE)
  if (length(dcol) != 1) stop(lab, ": expected one Diff_log2_*_minus_Control column")
  D <- sub("^Diff_log2_(.*)_minus_Control$", "\\1", dcol)
  need <- c("GeneSymbol", "Layers", "N_Control", "Mean_Control", "SD_Control", paste0(c("N_", "Mean_", "SD_"), D))
  if (length(setdiff(need, names(g)))) stop(lab, ": Gene_Disease_vs_Control lacks ", paste(setdiff(need, names(g)), collapse = ", "))
  g <- g %>% transmute(Gene = GeneSymbol, Layers,
                       nC = as.numeric(N_Control), mC = as.numeric(Mean_Control), sC = as.numeric(SD_Control),
                       nD = as.numeric(.data[[paste0("N_", D)]]), mD = as.numeric(.data[[paste0("Mean_", D)]]),
                       sD = as.numeric(.data[[paste0("SD_", D)]])) %>%
    mutate(N = nC + nD, mu = (nC * mC + nD * mD) / N,
           sd = sqrt(((nC - 1) * sC^2 + (nD - 1) * sD^2 + nC * (mC - mu)^2 + nD * (mD - mu)^2) / (N - 1)))

  S <- as.data.frame(read_excel(f, sheet = "Sample_Cofactor_Scores"), check.names = FALSE)
  S <- S[S$Group %in% c("Control", D) | (S$Group != "Control" & !is.na(S$Group)), ]
  S$IsPatient <- S$Group != "Control"
  S$Pole <- POLE_OF(as.numeric(S$AIPA_H))
  genes <- intersect(g$Gene, names(S))
  Z <- as.matrix(sapply(S[, genes, drop = FALSE], as.numeric)); colnames(Z) <- genes
  gi <- match(genes, g$Gene)
  X <- sweep(sweep(Z, 2, g$sd[gi], "*"), 2, g$mu[gi], "+")          # back to log2

  # check: rebuilt group means must reproduce the workbook means
  okC <- abs(colMeans(X[!S$IsPatient, , drop = FALSE], na.rm = TRUE) - g$mC[gi])
  okD <- abs(colMeans(X[S$IsPatient, , drop = FALSE], na.rm = TRUE) - g$mD[gi])
  err <- max(c(okC, okD), na.rm = TRUE)
  UNIT <- if (is.finite(err) && err <= REBUILD_TOL) "log2" else "z (SD)"
  if (UNIT != "log2") { X <- Z; logm(lab, ": log2 rebuild FAILED (max error ", signif(err, 2), ") - cohort shown in z units") } else
    logm(lab, ": log2 rebuilt from z, max error ", signif(err, 2))

  # gene -> layer map (Layers = "System:Layer; System:Layer")
  map <- g[gi, c("Gene", "Layers")] %>% separate_rows(Layers, sep = ";\\s*") %>%
    tidyr::separate(Layers, into = c("System", "Layer"), sep = ":(?=[^:]+$)") %>%
    mutate(System = trimws(System), Layer = trimws(Layer)) %>% filter(Layer %in% layer_lv[1:4])
  LV <- list()
  for (k in unique(paste(map$System, map$Layer, sep = "||"))) {
    gs <- map$Gene[paste(map$System, map$Layer, sep = "||") == k]
    LV[[k]] <- rowMeans(X[, gs, drop = FALSE], na.rm = TRUE)
  }
  for (sys in unique(map$System)) {
    k <- paste(sys, c("CAS", "CPS", "CUS"), sep = "||")
    if (all(k %in% names(LV))) LV[[paste(sys, "CUSG", sep = "||")]] <- (LV[[k[1]]] + LV[[k[2]]]) / 2 - LV[[k[3]]]
  }
  for (pl in c("AIPA+", "AIPA−")) {
    iP <- S$IsPatient & S$Pole == pl; iC <- !S$IsPatient & S$Pole == pl
    counts[[length(counts) + 1]] <- data.frame(Cohort = lab, Pole = pl, n_patients = sum(iP), n_controls = sum(iC))
    for (k in names(LV)) {
      v <- LV[[k]]; a <- v[iP]; b <- v[iC]; a <- a[is.finite(a)]; b <- b[is.finite(b)]
      show <- length(a) >= MIN_PAT && length(b) >= MIN_CTRL
      res[[length(res) + 1]] <- data.frame(Cohort = lab, System = sub("\\|\\|.*", "", k), Layer = sub(".*\\|\\|", "", k),
        Pole = pl, n_pat = length(a), n_ctl = length(b), Unit = UNIT,
        mean_pat = if (length(a)) mean(a) else NA, mean_ctl = if (length(b)) mean(b) else NA,
        Delta = if (show) mean(a) - mean(b) else NA,
        p = if (show) suppressWarnings(wilcox.test(a, b)$p.value) else NA)
    }
  }
}
R <- bind_rows(res) %>% group_by(Cohort) %>% mutate(q = p.adjust(p, "BH")) %>% ungroup() %>%
  mutate(Cofactor = names(sys_of)[match(System, sys_of)]) %>% filter(!is.na(Cofactor))
CNT <- bind_rows(counts)
print(CNT)

if (requireNamespace("writexl", quietly = TRUE)) {
  writexl::write_xlsx(list(Figure7A_PoleMatchedDelta = R %>% arrange(factor(Layer, levels = layer_lv),
                             factor(Cofactor, levels = cof_full), factor(Cohort, levels = coh_lv), Pole) %>%
                             mutate(across(where(is.numeric), ~ signif(.x, 4))),
                           Pole_Counts = CNT, Log = data.frame(Log = LOG)),
                      file.path(OUT_DIR, paste0("SourceData_Figure7A_", TAG, ".xlsx")))
} else write.csv(R, file.path(OUT_DIR, paste0("SourceData_Figure7A_", TAG, ".csv")), row.names = FALSE)

# ============================================================================
# 2. Panel A: pole-matched Delta (number = colour)
# ============================================================================
# ---- text sizes (pt), all in one place ------------------------------------
FS_TILE   <- 9.0                   # tile numbers (v3.0: 6.6); limited by the ~1 cm cell width
FS_POLE   <- 9.0                   # AIPA+ / AIPA− column labels (v3.0: 7)
FS_COHORT <- 11.0                  # cohort strips (v3.0: 8.2)
FS_COF    <- 10.5                  # cofactor names (v3.0: 8)
FS_GRP    <- 10.5                  # group strips (v3.0: 7.8)
FS_LAYER  <- 13.0                  # layer titles (v3.0: 9.5)
FS_MAIN   <- 15.0                  # panel A / B titles (v3.0: 10.5)
FS_NOTE   <- 10.5                  # legend text and explanation lines (v3.0: 7.6-8.4)
fmt <- function(x) { s <- sprintf("%.2f", round(x, 2)); s[s == "-0.00"] <- "0.00"; ifelse(is.finite(x), sub("^-", "−", s), "") }
th <- theme_minimal(base_size = 10) +
  theme(panel.grid = element_blank(),
        strip.text.x = element_text(face = "bold", size = FS_COHORT, margin = margin(1, 0, 2, 0)),
        strip.text.y.left = element_text(face = "bold", size = FS_GRP, angle = 90, lineheight = .85),
        strip.placement = "outside",
        axis.text.x.top = element_text(size = FS_POLE, color = "grey10", margin = margin(0, 0, 1, 0)),
        axis.text.y = element_text(size = FS_COF, color = "grey10"),
        panel.spacing.x = unit(2, "pt"), panel.spacing.y = unit(3, "pt"), plot.margin = margin(2, 3, 2, 3))
fill_scale <- function(show_leg)
  scale_fill_gradient2(low = "#B45432", mid = "white", high = "#24588D", midpoint = 0,
                       limits = c(-LIM, LIM), oob = scales::squish, na.value = "grey93",
                       name = "Delta, patients − pole-matched controls (log2):   blue = higher in patients,   red = lower in patients",
                       guide = if (show_leg) guide_colorbar(direction = "horizontal", title.position = "top",
                                 barwidth = unit(300, "pt"), barheight = unit(11, "pt")) else "none")
dA <- R %>% transmute(Layer, Cof = unname(cof_short[Cofactor]), Cohort, Pole, Delta, q) %>%
  complete(Layer = layer_lv, Cof = unname(cof_short), Cohort = coh_lv, Pole = c("AIPA+", "AIPA−")) %>%
  mutate(Layer = factor(Layer, levels = layer_lv, labels = layer_name[layer_lv]),
         Cof = factor(Cof, levels = rev(unname(cof_short))),
         Grp = factor(grp_of[as.character(Cof)], levels = grp_lv),
         Cohort = factor(coh_short[as.character(Cohort)], levels = unname(coh_short)),
         Pole = factor(Pole, levels = c("AIPA+", "AIPA−")),
         sig = is.finite(q) & q < Q_CUT, lab = fmt(Delta))
# ylab = FALSE: right-column panels drop the cofactor names and group strips (same rows as the left panel)
heat <- function(L, ylab = TRUE) {
  d <- dA %>% filter(Layer == layer_name[[L]])
  p <- ggplot(d, aes(Pole, Cof, fill = Delta)) +
    geom_tile(color = "white", linewidth = .3) +
    geom_tile(data = d %>% filter(sig), fill = NA, color = "black", linewidth = .5, width = .92, height = .88) +
    geom_text(aes(label = lab, color = is.finite(Delta) & abs(Delta) > .75 * LIM), size = FS_TILE / .pt, show.legend = FALSE) +
    facet_grid(Grp ~ Cohort, scales = "free_y", space = "free_y", switch = "y") +
    fill_scale(FALSE) + scale_color_manual(values = c(`TRUE` = "white", `FALSE` = "grey10")) +
    scale_x_discrete(position = "top", expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
    labs(title = layer_name[[L]], x = NULL, y = NULL) + th +
    theme(plot.title = element_text(face = "bold", size = FS_LAYER, margin = margin(0, 0, 3, 0)))
  if (!ylab) p <- p + theme(axis.text.y = element_blank(), strip.text.y.left = element_blank(),
                            strip.text.y = element_blank())
  p
}
# horizontal colour legend + explanation, placed at the bottom of the figure
leg <- ggplot(data.frame(x = 1, y = 1, Delta = 0), aes(x, y, fill = Delta)) + geom_tile() + fill_scale(TRUE) +
  theme_void(base_size = 10) + theme(legend.position = "inside", legend.position.inside = c(.5, .5),
                                     legend.title = element_text(size = FS_NOTE + .5, face = "bold"),
                                     legend.text = element_text(size = FS_NOTE))
txt <- ggplot() + theme_void() + annotate("text", x = .5, y = 1, hjust = .5, vjust = 1, size = FS_NOTE / .pt, lineheight = 1.15,
  label = paste0("Each cohort: AIPA+ = AIPA-H ≥ 0 (TH1/Tfh/Treg/Tr1-like side), AIPA− = AIPA-H < 0 (TH2/TH17 side); same rule for patients and controls.\n",
                 "Number and colour: Delta = patients − controls of the same pole, mean log2 of the layer's genes; CUSG = (CAS + CPS)/2 − CUS.\n",
                 "Black border: Wilcoxon BH-FDR q < 0.05 within cohort.   Grey: layer not defined or < ", MIN_CTRL, " controls in that pole.")) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), clip = "off")

# ============================================================================
# 3. Panel B: unchanged from v2.2
# ============================================================================
pB <- NULL
if (file.exists(PB_FILE)) {
  pc <- read.csv(PB_FILE, check.names = FALSE)
  pcs <- pc %>% filter(is.finite(g_pat), is.finite(g_ctl)) %>%
    mutate(Cohort = factor(coh_short[Cohort], levels = unname(coh_short)), Layer = factor(Layer, levels = layer_lv))
  rlab <- pcs %>% group_by(Cohort) %>% summarise(r = cor(g_ctl, g_pat), .groups = "drop") %>%
    mutate(lab = sub("-", "−", sprintf("r = %.2f", r)))
  pB <- ggplot(pcs, aes(g_ctl, g_pat)) +
    geom_hline(yintercept = 0, color = "grey88", linewidth = .25) + geom_vline(xintercept = 0, color = "grey88", linewidth = .25) +
    geom_abline(slope = 1, intercept = 0, linetype = "22", color = "grey45", linewidth = .3) +
    geom_point(aes(color = Layer), size = .9, alpha = .8) +
    geom_text(data = rlab, aes(x = -2.2, y = 2.2, label = lab), hjust = 0, vjust = 1, size = FS_POLE / .pt) +
    facet_wrap(~ Cohort, nrow = 2) +
    scale_color_manual(values = c(CAS = "#4C9F70", CPS = "#9CC9A9", CUS = "#C8553D", CRS = "#7570B3", CUSG = "#222222"),
                       breaks = layer_lv, name = NULL, drop = FALSE) +
    coord_equal(xlim = c(-2.4, 2.4), ylim = c(-2.4, 2.4)) +
    scale_x_continuous(breaks = c(-2, 0, 2)) + scale_y_continuous(breaks = c(-2, 0, 2)) +
    labs(title = "B  Patients reproduce the pole contrast of healthy controls",
         subtitle = "Each point = one cofactor layer; dashed = identity; r = Pearson",
         x = "Pole contrast in healthy controls (g)", y = "In patients (g)") +
    theme_minimal(base_size = FS_COF) +
    theme(legend.position = "bottom", plot.title = element_text(face = "bold", size = FS_MAIN - 1.5),
          plot.subtitle = element_text(size = FS_NOTE, color = "grey30"),
          legend.text = element_text(size = FS_COF), legend.margin = margin(0, 0, 0, 0),
          strip.text = element_text(face = "bold", size = FS_COHORT), axis.text = element_text(size = FS_POLE),
          panel.grid.minor = element_blank(),
          panel.border = element_rect(fill = NA, color = "grey85", linewidth = .3)) +
    guides(color = guide_legend(nrow = 1, override.aes = list(size = 3)))
}
# layout: row 1 CAS | CPS, row 2 CUS | CRS, row 3 CUSG | Panel B; colour legend across the bottom
right3 <- if (is.null(pB)) plot_spacer() else pB
body <- wrap_plots(heat("CAS"), heat("CPS", ylab = FALSE), heat("CUS"), heat("CRS", ylab = FALSE),
                   heat("CUSG"), right3, ncol = 2, widths = c(1.09, 1))
fig <- wrap_plots(body, leg, txt, ncol = 1, heights = c(1, .045, .055)) +
  plot_annotation(title = "A  Where the patient deviation sits: Delta versus pole-matched controls, by AIPA-H pole",
                  theme = theme(plot.title = element_text(face = "bold", size = FS_MAIN))) &
  theme(plot.background = element_rect(fill = "white", color = NA))

W <- 34; H <- 40                                   # cm; 14 columns per layer need the width
ggsave(file.path(OUT_DIR, paste0("Figure7_PoleMatched_Delta_", TAG, ".pdf")), fig, width = W, height = H, units = "cm", device = "pdf", useDingbats = FALSE)
ggsave(file.path(OUT_DIR, paste0("Figure7_PoleMatched_Delta_", TAG, ".png")), fig, width = W, height = H, units = "cm", dpi = 400, bg = "white")
cat("Written to", OUT_DIR, "\n")
