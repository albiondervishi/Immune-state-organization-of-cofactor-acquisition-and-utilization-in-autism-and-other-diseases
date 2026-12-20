###############################################################################
# FigS_B2Mismatch_H3K4_FeOG_Demethylases_v1.R
#
# Supplementary Figure: B2 utilization-supply mismatch is coupled to
# H3K4 Fe(II)/2-OG demethylase expression (KDM2B, KDM5A-C) in GSE18123.
#
# Input : B2Mismatch_H3K4Eraser_v1/00_analysis_table_per_sample.csv
#         (produced by ASD_B2Mismatch_H3K4Eraser_Coupling_v1.R)
# Model : rank-based partial Spearman within group,
#         Y ~ X | H3K4_Eraser_FAD + SAM_supply + TCA_OXPHOS
#         (FAD-eraser genes are adjusted for the Fe/2-OG eraser module instead)
# Panels: A residual scatter (GSE18123 GPL570, GPL6244)
#         B cofactor-gap specificity (B2, B3, B5, B9, B12, Mito5 CUSG)
#         C B2 layer decomposition (CAS, CPS, CUS, CUSG)
#         D gene level: Fe/2-OG (KDM2B, KDM5A-C) vs FAD (KDM1A, KDM1B)
#         E robustness: primary, +AIPA-H, +cell composition, leave-one-out
#         F external ASD cohorts (GSE42133, GSE6575) with heterogeneity test
# Gene definitions (module H3K4_Eraser_JmjC = KDM2B, KDM5A, KDM5B, KDM5C;
#                   H3K4_Eraser_FAD = KDM1A, KDM1B) are fixed in the input script.
###############################################################################

suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(openxlsx) })

## ============================== CONFIG ======================================
setwd("~/Desktop/TAO/AIPA_Frozen_CUSG_Validation")
IN_TABLE <- "B2Mismatch_H3K4Eraser_v1/00_analysis_table_per_sample.csv"
OUT_DIR  <- "FigS_B2Mismatch_H3K4_FeOG_v1"
OUT_NAME <- "FigS_B2Mismatch_H3K4_FeOG_Demethylases"

DISCOVERY <- c("GSE18123_GPL570", "GSE18123_GPL6244")
EXTERNAL  <- c("GSE42133", "GSE6575")
COHORT_LABEL <- c(GSE18123_GPL570 = "GSE18123 GPL570", GSE18123_GPL6244 = "GSE18123 GPL6244",
                  GSE42133 = "GSE42133", GSE6575 = "GSE6575")
GROUP_DISEASE <- "ASD"; GROUP_CONTROL <- "Control"

Y_MAIN   <- "H3K4_Eraser_JmjC"
X_MAIN   <- "B2_CUSG"
COVS     <- c("H3K4_Eraser_FAD", "SAM_supply", "TCA_OXPHOS")
CELLS    <- c("cell_T", "cell_B", "cell_Mono", "cell_NK", "cell_Neut")
GAPS     <- c(B2 = "B2_CUSG", B3 = "B3_CUSG", B5 = "B5_CUSG", B9 = "B9_CUSG",
              B12 = "B12_CUSG", Mito5 = "Mito5_CUSG")
LAYERS   <- c(CAS = "B2_CAS", CPS = "B2_CPS", CUS = "B2_CUS", CUSG = "B2_CUSG")
GENES_FEOG <- c("KDM2B", "KDM5A", "KDM5B", "KDM5C")
GENES_FAD  <- c("KDM1A", "KDM1B")

## ============================== HELPERS =====================================
pspear <- function(x, y, Z = NULL) {
  ok <- is.finite(x) & is.finite(y)
  if (!is.null(Z)) { Z <- as.matrix(Z); ok <- ok & complete.cases(Z) }
  n <- sum(ok); k <- if (is.null(Z)) 0 else ncol(Z)
  if (n - k < 8) return(c(rho = NA, lo = NA, hi = NA, p = NA, n = n))
  rx <- rank(x[ok]); ry <- rank(y[ok])
  if (k) { RZ <- apply(Z[ok, , drop = FALSE], 2, rank); rx <- resid(lm(rx ~ RZ)); ry <- resid(lm(ry ~ RZ)) }
  r <- cor(rx, ry); se <- 1 / sqrt(n - 3 - k); t <- r * sqrt((n - 2 - k) / (1 - r^2))
  c(rho = r, lo = tanh(atanh(r) - 1.96 * se), hi = tanh(atanh(r) + 1.96 * se),
    p = 2 * pt(-abs(t), n - 2 - k), n = n)
}
pc <- function(d, y, x, covs) pspear(d[[y]], d[[x]], if (length(covs)) d[, covs, drop = FALSE] else NULL)
rres <- function(v, Z) as.numeric(scale(resid(lm(rank(v) ~ apply(as.matrix(Z), 2, rank)))))
fmt_p <- function(p) ifelse(p < 0.001, formatC(p, format = "e", digits = 1), sprintf("%.3f", p))
sub_d <- function(co, g) ALL[ALL$Cohort == co & ALL$Group == g, ]
tab <- function(cohorts, groups, items, fun) {
  out <- list()
  for (co in cohorts) for (g in groups) for (it in names(items)) {
    r <- fun(sub_d(co, g), items[[it]])
    out[[length(out) + 1]] <- data.frame(Cohort = COHORT_LABEL[co], Group = g, Item = it,
      rho = r["rho"], lo = r["lo"], hi = r["hi"], p = r["p"], n = r["n"], row.names = NULL)
  }
  do.call(rbind, out)
}

ALL <- read.csv(IN_TABLE, stringsAsFactors = FALSE)
ALL <- ALL[ALL$Group %in% c(GROUP_DISEASE, GROUP_CONTROL), ]
CELLS <- intersect(CELLS, names(ALL))
dir.create(OUT_DIR, showWarnings = FALSE)

## ============================== STYLE =======================================
COL_G <- setNames(c("#B03A2E", "#2E6DA4"), c(GROUP_DISEASE, GROUP_CONTROL))
base <- theme_classic(base_size = 9) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 8.5),
        plot.title = element_text(face = "bold", size = 9.5), legend.position = "bottom",
        legend.key.size = unit(3, "mm"), axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3), panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3))
dodge <- position_dodge(width = 0.6)
forest <- function(df, title, xlab = "Partial rho (95% CI)") {
  df$Sig <- factor(ifelse(df$p < 0.05, "p < 0.05", "n.s."), levels = c("p < 0.05", "n.s."))
  ggplot(df, aes(rho, Item, colour = Group, shape = Sig)) +
    geom_vline(xintercept = 0, linetype = 2, linewidth = 0.3, colour = "grey45") +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.45, position = dodge) +
    geom_point(size = 2, position = dodge) +
    scale_colour_manual(values = COL_G, name = NULL) +
    scale_shape_manual(values = c(16, 1), drop = FALSE, name = NULL) +
    coord_cartesian(xlim = c(-1, 1)) + scale_x_continuous(breaks = c(-1, -0.5, 0, 0.5, 1)) +
    labs(title = title, x = xlab, y = NULL) + base
}

## ============================== PANEL A =====================================
A <- do.call(rbind, lapply(DISCOVERY, function(co) do.call(rbind, lapply(c(GROUP_DISEASE, GROUP_CONTROL), function(g) {
  d <- sub_d(co, g)
  data.frame(Cohort = unname(COHORT_LABEL[co]), Group = g, x = rres(d[[X_MAIN]], d[, COVS]), y = rres(d[[Y_MAIN]], d[, COVS]))
}))))
A_lab <- do.call(rbind, lapply(DISCOVERY, function(co) do.call(rbind, lapply(c(GROUP_DISEASE, GROUP_CONTROL), function(g) {
  r <- pc(sub_d(co, g), Y_MAIN, X_MAIN, COVS)
  data.frame(Cohort = COHORT_LABEL[co], Group = g,
             lab = sprintf("%s (n=%d): rho = %.2f, p = %s", g, r["n"], r["rho"], fmt_p(r["p"])))
}))))
A_lab$y <- ifelse(A_lab$Group == GROUP_DISEASE, 3.25, 2.8)
pA <- ggplot(A, aes(x, y, colour = Group)) +
  geom_hline(yintercept = 0, colour = "grey90", linewidth = 0.3) + geom_vline(xintercept = 0, colour = "grey90", linewidth = 0.3) +
  geom_point(size = 1.4, alpha = 0.75) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, linewidth = 0.7, alpha = 0.12) +
  geom_text(data = A_lab, aes(x = -3, y = y, label = lab), hjust = 0, size = 2.6, show.legend = FALSE) +
  scale_colour_manual(values = COL_G, name = NULL) + facet_wrap(~Cohort) +
  coord_cartesian(xlim = c(-3, 3), ylim = c(-3, 3.4)) +
  labs(title = "A  B2 mismatch vs H3K4 Fe(II)/2-OG demethylases (KDM2B, KDM5A-C)",
       x = expression("B2 CUSG residual  (" %<-% " utilization above supply)"),
       y = "Fe/2-OG demethylase residual") + base

## ============================== PANEL B =====================================
B <- tab(DISCOVERY, GROUP_DISEASE, as.list(GAPS), function(d, x) pc(d, Y_MAIN, x, COVS))
B$Item <- factor(B$Item, levels = rev(names(GAPS)))
pB <- forest(B, "B  Cofactor specificity (ASD)") + facet_wrap(~Cohort, ncol = 1) +
  guides(colour = "none") + labs(y = "Cofactor gap (CUSG)")

## ============================== PANEL C =====================================
C <- tab(DISCOVERY, c(GROUP_DISEASE, GROUP_CONTROL), as.list(LAYERS), function(d, x) pc(d, Y_MAIN, x, COVS))
C$Item <- factor(C$Item, levels = rev(names(LAYERS)))
pC <- forest(C, "C  B2 layer decomposition") + facet_wrap(~Cohort, ncol = 1) + labs(y = "B2 layer")

## ============================== PANEL D =====================================
gene_items <- setNames(paste0("g_", c(GENES_FEOG, GENES_FAD)), c(GENES_FEOG, GENES_FAD))
D <- do.call(rbind, lapply(DISCOVERY, function(co) do.call(rbind, lapply(names(gene_items), function(gn) {
  covs <- c(if (gn %in% GENES_FAD) Y_MAIN else "H3K4_Eraser_FAD", "SAM_supply", "TCA_OXPHOS")
  r <- pc(sub_d(co, GROUP_DISEASE), gene_items[[gn]], X_MAIN, covs)
  data.frame(Cohort = COHORT_LABEL[co], Group = GROUP_DISEASE, Item = gn,
             Class = ifelse(gn %in% GENES_FAD, "FAD (LSD1/2)", "Fe(II)/2-OG (JmjC)"),
             rho = r["rho"], lo = r["lo"], hi = r["hi"], p = r["p"], n = r["n"], row.names = NULL)
}))))
D$Item <- factor(D$Item, levels = rev(c(GENES_FEOG, GENES_FAD)))
D$Sig <- factor(ifelse(D$p < 0.05, "p < 0.05", "n.s."), levels = c("p < 0.05", "n.s."))
pD <- ggplot(D, aes(rho, Item, colour = Class, shape = Sig)) +
  geom_vline(xintercept = 0, linetype = 2, linewidth = 0.3, colour = "grey45") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.45) + geom_point(size = 2) +
  scale_colour_manual(values = c("Fe(II)/2-OG (JmjC)" = "#7D3C98", "FAD (LSD1/2)" = "#D4AC0D"), name = NULL) +
  scale_shape_manual(values = c(16, 1), drop = FALSE, name = NULL) +
  facet_wrap(~Cohort, ncol = 1) + coord_cartesian(xlim = c(-1, 1)) +
  labs(title = "D  Gene level (ASD)", x = "Partial rho (95% CI)", y = NULL) + base

## ============================== PANEL E =====================================
models <- list("Primary" = COVS, "+ AIPA-H" = c(COVS, "AIPA_H"), "+ cell composition" = c(COVS, CELLS),
               "Unadjusted" = character(0))
E <- tab(DISCOVERY, GROUP_DISEASE, models, function(d, covs) pc(d, Y_MAIN, X_MAIN, covs))
loso <- do.call(rbind, lapply(DISCOVERY, function(co) {
  d <- sub_d(co, GROUP_DISEASE)
  v <- sapply(seq_len(nrow(d)), function(i) pc(d[-i, ], Y_MAIN, X_MAIN, COVS)["rho"])
  data.frame(Cohort = COHORT_LABEL[co], Group = GROUP_DISEASE, Item = "Leave-one-out range",
             rho = median(v), lo = min(v), hi = max(v), p = pc(d, Y_MAIN, X_MAIN, COVS)["p"], n = nrow(d) - 1, row.names = NULL)
}))
E <- rbind(E, loso)
E$Item <- factor(E$Item, levels = rev(c(names(models), "Leave-one-out range")))
pE <- forest(E, "E  Robustness (ASD)") + facet_wrap(~Cohort, ncol = 1) + guides(colour = "none") +
  labs(x = "Partial rho (95% CI / LOO min-max)")

## ============================== PANEL F =====================================
coh_all <- c(DISCOVERY, EXTERNAL)
coh_all <- coh_all[coh_all %in% unique(ALL$Cohort)]
Fd <- tab(coh_all, c(GROUP_DISEASE, GROUP_CONTROL), list(x = X_MAIN), function(d, x) pc(d, Y_MAIN, x, COVS))
Fd$Item <- factor(Fd$Cohort, levels = rev(COHORT_LABEL[coh_all]))
Fd$Set <- ifelse(Fd$Cohort %in% COHORT_LABEL[DISCOVERY], "Discovery", "External")
het <- with(subset(Fd, Group == GROUP_DISEASE & is.finite(rho)), {
  w <- n - 3 - length(COVS); z <- atanh(rho); zb <- sum(w * z) / sum(w); Q <- sum(w * (z - zb)^2)
  c(Q = Q, df = length(z) - 1, p = pchisq(Q, length(z) - 1, lower.tail = FALSE))
})
pF <- forest(Fd, "F  All ASD cohorts") +
  geom_hline(yintercept = length(EXTERNAL[EXTERNAL %in% unique(ALL$Cohort)]) + 0.5, colour = "grey70", linewidth = 0.3) +
  labs(subtitle = sprintf("ASD heterogeneity: Q = %.1f, df = %d, p = %s", het["Q"], het["df"], fmt_p(het["p"])))

## ============================== ASSEMBLE ====================================
design <- "
AAAAAA
BBCCDD
EEFFFF
"
fig <- pA + pB + pC + pD + pE + pF +
  plot_layout(design = design, heights = c(1.15, 1.25, 1)) +
  plot_annotation(
    title = "B2 utilization-supply mismatch and H3K4 Fe(II)/2-OG demethylase expression",
    caption = paste0("Partial Spearman within group, adjusted for FAD-dependent H3K4 demethylases (KDM1A/B), SAM supply and TCA/OXPHOS.\n",
                     "CUSG = (CAS + CPS)/2 - CUS; negative values = utilization above supply. Open symbols: p >= 0.05."),
    theme = theme(plot.title = element_text(face = "bold", size = 11), plot.caption = element_text(size = 7.5, hjust = 0)))

ggsave(file.path(OUT_DIR, paste0(OUT_NAME, ".pdf")), fig, width = 10, height = 12, device = cairo_pdf)
ggsave(file.path(OUT_DIR, paste0(OUT_NAME, ".png")), fig, width = 10, height = 12, dpi = 300)

## Source data for every panel
wb <- createWorkbook()
src <- list(A_points = A, A_stats = A_lab, B_cofactor = B, C_layers = C, D_genes = D, E_robustness = E,
            F_cohorts = Fd, F_heterogeneity = data.frame(t(het)))
for (nm in names(src)) { addWorksheet(wb, nm); writeData(wb, nm, src[[nm]]) }
saveWorkbook(wb, file.path(OUT_DIR, paste0(OUT_NAME, "_SourceData.xlsx")), overwrite = TRUE)
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
message("Done: ", normalizePath(OUT_DIR))
