#!/usr/bin/env Rscript
# =============================================================================
# ASD_Activation_Acquisition_Axis_Focused_v2_0.R
# Supplementary figure: one co-expression axis linking mitochondrial cofactor acquisition (B2, B3/NAD, B5/CoA,
# B9, B12 CAS) with one-carbon / SAM, HUSH, cGAS-STING and mitochondrial programmes - with composition check.
# (A. Dervishi; focused revision of ASD_ActivationAcquisitionAxis_MasterFigures_v1.R)
#
# Changes from v1: v5 workbooks; only the features listed below; all gene lists explicit; module genes shared with
#   the five CAS layers (v5 Gene_Disease_vs_Control) or with the 7 cell markers removed; PCA run twice:
#   RAW features and COMPOSITION-ADJUSTED features (7 marker cell scores regressed out in all children of a
#   platform, diagnosis term kept, as in ASD_TH17_Energy_mTOR_Glycolysis_v1.R).
#   A  PC1 loadings, raw vs adjusted (variance explained; R2 of raw PC1 on the 7 cell scores)
#   B  Adjusted PC1 loadings fitted separately in controls and ASD (conservation r)
#   C  ASD - control displacement on the raw and adjusted axis (Hedges' g, bootstrap 95% CI)
# Cross-sectional whole-blood RNA: not kinase activity, SAM, chromatin state, vitamin status or causal direction.
# GPL570 and GPL6244 both come from GSE18123 (internal consistency, not independent replication).
# OUTPUT: COF_ROOT/ASD_Activation_Acquisition_Axis_v2_0/ (xlsx, pdf, png, tiff)
# =============================================================================
suppressPackageStartupMessages({ library(readxl); library(ggplot2); library(patchwork); library(writexl) })
data_dir <- Sys.getenv("COF_ROOT", path.expand("~/Desktop/TAO/Cofactors/Chat GPT Cofactors /Data_Excel_v5"))
OUT <- file.path(data_dir, "ASD_Activation_Acquisition_Axis_v2_0"); TAG <- "v2_0"
NBOOT <- as.integer(Sys.getenv("AXIS_NBOOT", "2000")); set.seed(20261110)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
PLAT <- c(GPL570 = "GSE18123_GPL570", GPL6244 = "GSE18123_GPL6244")
find_file <- function(fn) { p <- file.path(data_dir, fn); if (file.exists(p)) return(p)
  h <- list.files(data_dir, pattern = paste0("^", gsub(".", "\\.", fn, fixed = TRUE), "$"), recursive = TRUE, full.names = TRUE)
  if (length(h)) h[1] else NA_character_ }

## ---------------- definitions (explicit) ---------------------------------------------------------------
CAS_SYS <- c(B2_CAS = "Vitamin B2 (Riboflavin)", B3_CAS = "Vitamin B3 / NAD", B5_CAS = "Vitamin B5 / CoA",
             B9_CAS = "Vitamin B9 (Folate)", B12_CAS = "Vitamin B12")
MODULES <- list(
  ONE_CARBON_CYTO = c("SHMT1", "MTHFD1", "TYMS", "DHFR", "ALDH1L1"),
  ONE_CARBON_MITO = c("SHMT2", "MTHFD2", "MTHFD2L", "MTHFD1L", "ALDH1L2"),
  SAM_CYCLE       = c("MAT2A", "MAT2B", "AHCY", "AHCYL1", "MTR", "MTRR"),
  HUSH            = c("TASOR", "FAM208A", "MPHOSPH8", "PPHLN1", "MORC2", "SETDB1", "TRIM28"),
  CGAS_STING      = c("CGAS", "MB21D1", "STING1", "TMEM173", "IFI16", "IFIH1", "RIGI", "DDX58", "MAVS", "DHX58"),
  MITO_BIOGENESIS = c("PPARGC1A", "PPARGC1B", "PPRC1", "NRF1", "GABPA", "GABPB1", "ESRRA", "TFAM", "TFB1M", "TFB2M", "POLRMT", "TEFM"),
  PDH             = c("PDHA1", "PDHB", "DLAT", "DLD", "PDHX"),
  TCA             = c("CS", "ACO2", "IDH3A", "OGDH", "SUCLG1", "SDHA", "FH", "MDH2"),
  OXPHOS          = c("NDUFA4", "NDUFB8", "SDHB", "UQCRC1", "COX5A", "ATP5F1A", "ATP5A1"))
CELLS <- list(T = c("CD3E", "CD3D", "CD3G", "CD2"), B = c("CD19", "MS4A1", "CD79A", "CD79B"), NK = c("NKG7", "GNLY", "KLRD1", "PRF1"),
              Mono = c("CD14", "LYZ", "CSF1R", "FCN1"), Neut = c("FCGR3B", "CSF3R", "CXCR2", "FPR1"),
              Platelet = c("ITGA2B", "GP9", "GP1BB", "TUBB1"), Erythroid = c("ALAS2", "CA1", "SLC4A1", "AHSP"))
FEAT <- c(names(MODULES), names(CAS_SYS))
LAB <- c(ONE_CARBON_CYTO = "One-carbon, cytosolic", ONE_CARBON_MITO = "One-carbon, mitochondrial", SAM_CYCLE = "SAM cycle",
         HUSH = "HUSH", CGAS_STING = "cGAS–STING / RLR", MITO_BIOGENESIS = "Mitochondrial biogenesis",
         PDH = "PDH", TCA = "TCA cycle", OXPHOS = "OXPHOS",
         B2_CAS = "B2 CAS", B3_CAS = "B3 / NAD CAS", B5_CAS = "B5 / CoA CAS", B9_CAS = "B9 / folate CAS", B12_CAS = "B12 CAS")
BLOCK_OF <- setNames(ifelse(FEAT %in% names(CAS_SYS), "Cofactor acquisition (CAS)", "Expressed programmes"), FEAT)

## ---------------- helpers -------------------------------------------------------------------------------
cz <- function(v, ctrl) (v - mean(v[ctrl], na.rm = TRUE)) / sd(v[ctrl], na.rm = TRUE)
zz <- function(v) (v - mean(v, na.rm = TRUE)) / sd(v, na.rm = TRUE)
score <- function(E, g, ctrl) { k <- intersect(g, rownames(E)); if (length(k) < 2) return(rep(NA_real_, ncol(E)))
  colMeans(t(apply(E[k, , drop = FALSE], 1, cz, ctrl = ctrl)), na.rm = TRUE) }
resid_comp <- function(Y, C, ctrl) { X <- cbind(1, as.numeric(!ctrl), C); b <- qr.solve(X, Y); Y - C %*% b[-(1:2), , drop = FALSE] }
hedges <- function(a, b) { a <- a[is.finite(a)]; b <- b[is.finite(b)]
  sp <- sqrt(((length(a) - 1) * var(a) + (length(b) - 1) * var(b)) / (length(a) + length(b) - 2))
  (mean(a) - mean(b)) / sp * (1 - 3 / (4 * (length(a) + length(b)) - 9)) }
boot_ci <- function(a, b) quantile(replicate(NBOOT, hedges(sample(a, replace = TRUE), sample(b, replace = TRUE))), c(.025, .975), na.rm = TRUE)
pc1 <- function(X, ref_sign_vars) { p <- prcomp(scale(X)); l <- p$rotation[, 1]; s <- sign(mean(l[ref_sign_vars])); if (s == 0) s <- 1
  list(load = s * l, score = s * p$x[, 1], ve = p$sdev[1]^2 / sum(p$sdev^2)) }

## ---------------- build per platform ----------------------------------------------------------------------
LOAD <- list(); DISP <- list(); SAMP <- list(); GENES <- list(); STATS <- list()
for (p in names(PLAT)) {
  ef <- find_file(paste0("Expr_", PLAT[[p]], ".rds")); wf <- find_file(paste0("Cofactor_Architecture_", PLAT[[p]], "_v5_0.xlsx"))
  if (is.na(ef) || is.na(wf)) stop("Missing expression or v5 workbook for ", p)
  E <- as.matrix(readRDS(ef)); storage.mode(E) <- "double"
  S <- as.data.frame(read_excel(wf, sheet = "Sample_Cofactor_Scores")); gcol <- if ("Group2" %in% names(S)) "Group2" else "Group"
  S <- S[S$Sample %in% colnames(E), ]; E <- E[, S$Sample, drop = FALSE]; ctrl <- S[[gcol]] == "Control"
  need <- paste0(CAS_SYS, "_CAS"); nm <- setdiff(need, names(S)); if (length(nm)) stop(p, ": workbook lacks ", paste(nm, collapse = ", "))
  G <- as.data.frame(read_excel(wf, sheet = "Gene_Disease_vs_Control"))
  cas_genes <- unique(toupper(unlist(lapply(seq_len(nrow(G)), function(i) {
    L <- trimws(strsplit(as.character(G$Layers[i]), ";")[[1]])
    if (any(L %in% paste0(CAS_SYS, ":CAS"))) G$GeneSymbol[i] else NULL }))))
  REMOVE <- unique(c(cas_genes, unlist(CELLS)))
  clean <- lapply(MODULES, setdiff, y = REMOVE)
  GENES[[p]] <- do.call(rbind, lapply(names(MODULES), function(k) data.frame(Platform = p, Module = k,
    Defined = paste(MODULES[[k]], collapse = ", "), Removed_overlap = paste(intersect(MODULES[[k]], REMOVE), collapse = ", "),
    Used = paste(intersect(clean[[k]], rownames(E)), collapse = ", "))))
  RAW <- cbind(sapply(clean, function(g) score(E, g, ctrl)),
               sapply(CAS_SYS, function(s) cz(as.numeric(S[[paste0(s, "_CAS")]]), ctrl)))
  colnames(RAW) <- FEAT
  C <- sapply(CELLS, function(g) score(E, g, ctrl))
  keep <- complete.cases(RAW) & complete.cases(C); RAW <- RAW[keep, ]; C <- C[keep, ]; ctrl <- ctrl[keep]
  ADJ <- apply(resid_comp(RAW, C, ctrl), 2, cz, ctrl = ctrl)
  grp <- ifelse(ctrl, "Control", "ASD"); expr_vars <- names(MODULES)
  fits <- list(Raw = pc1(RAW, expr_vars), Adjusted = pc1(ADJ, expr_vars))
  r2_raw <- summary(lm(fits$Raw$score ~ C))$r.squared; r2_adj <- summary(lm(fits$Adjusted$score ~ C))$r.squared
  STATS[[p]] <- data.frame(Platform = p, n = nrow(RAW), n_ASD = sum(!ctrl), n_control = sum(ctrl),
                           VarExpl_raw = fits$Raw$ve, VarExpl_adjusted = fits$Adjusted$ve,
                           R2_composition_rawPC1 = r2_raw, R2_composition_adjustedPC1 = r2_adj)
  for (m in names(fits)) LOAD[[length(LOAD) + 1]] <- data.frame(Platform = p, Fit = "All children", Version = m,
                                                                Feature = FEAT, Loading = fits[[m]]$load[FEAT])
  for (g in c("Control", "ASD")) { fg <- pc1(ADJ[grp == g, ], expr_vars)
    LOAD[[length(LOAD) + 1]] <- data.frame(Platform = p, Fit = g, Version = "Adjusted", Feature = FEAT, Loading = fg$load[FEAT]) }
  for (m in names(fits)) { a <- fits[[m]]$score[grp == "ASD"]; b <- fits[[m]]$score[grp == "Control"]; ci <- boot_ci(a, b)
    DISP[[length(DISP) + 1]] <- data.frame(Platform = p, Version = m, g = hedges(a, b), lo = ci[1], hi = ci[2],
                                           p = wilcox.test(a, b)$p.value) }
  SAMP[[p]] <- data.frame(Platform = p, Sample = S$Sample[keep], Group = grp, Axis_raw = fits$Raw$score, Axis_adjusted = fits$Adjusted$score,
                          setNames(as.data.frame(RAW), paste0(FEAT, "_raw")), setNames(as.data.frame(ADJ), paste0(FEAT, "_adj")),
                          setNames(as.data.frame(C), paste0("cell_", names(CELLS))), check.names = FALSE)
}
L <- do.call(rbind, LOAD); Dp <- do.call(rbind, DISP); St <- do.call(rbind, STATS)
wide <- reshape(L[L$Fit %in% c("Control", "ASD"), c("Platform", "Fit", "Feature", "Loading")], idvar = c("Platform", "Feature"),
                timevar = "Fit", direction = "wide")
cons <- do.call(rbind, lapply(split(wide, wide$Platform), function(z) data.frame(Platform = z$Platform[1], r = cor(z$Loading.Control, z$Loading.ASD))))
write_xlsx(list(README = data.frame(Item = c("Features", "Overlap", "Adjustment", "PCA", "Displacement", "Caveat"),
  Detail = c("B2/B3/B5/B9/B12 CAS (v5 workbook) + 9 explicit modules", "Module genes in the five CAS layers or the 7 cell-marker lists removed",
             "7 marker cell scores regressed out in all children of a platform, diagnosis term kept, re-referenced to controls",
             "Centred and scaled features; PC1 sign set so expressed-programme loadings are positive on average",
             "Hedges' g ASD - control on PC1 scores, bootstrap 95% CI", "Whole-blood RNA; not causal; both platforms from GSE18123")),
  Axis_stats = St, Loadings = L, Conservation = cons, Displacement = Dp, Module_genes = do.call(rbind, GENES),
  Samples = do.call(rbind, SAMP)), file.path(OUT, paste0("Activation_Acquisition_Axis_", TAG, ".xlsx")))

## ---------------- figure ---------------------------------------------------------------------------------
th <- theme_minimal(base_size = 7) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), panel.border = element_rect(fill = NA, colour = "grey85", linewidth = .3),
        strip.text = element_text(face = "bold", size = 7), plot.title = element_text(face = "bold", size = 8.5),
        plot.subtitle = element_text(size = 6.4, colour = "grey30"), axis.text = element_text(size = 6.4, colour = "grey10"),
        legend.position = "bottom", legend.text = element_text(size = 6.4), legend.title = element_blank(), plot.margin = margin(4, 6, 2, 4))
ord <- L[L$Fit == "All children" & L$Version == "Raw" & L$Platform == "GPL6244", ]; ord <- ord$Feature[order(ord$Loading)]
la <- L[L$Fit == "All children", ]
la$Feature <- factor(LAB[la$Feature], levels = LAB[ord]); la$Version <- factor(la$Version, c("Raw", "Adjusted"),
  c("Raw", "Composition-adjusted"))
lab_a <- St; lab_a$txt <- sprintf("PC1: raw %.0f%%, adjusted %.0f%% of variance\nR² of raw PC1 on 7 cell scores = %.2f",
                                  100 * St$VarExpl_raw, 100 * St$VarExpl_adjusted, St$R2_composition_rawPC1)
pA <- ggplot(la, aes(Loading, Feature, fill = Version)) + geom_vline(xintercept = 0, colour = "grey40", linewidth = .3) +
  geom_col(position = position_dodge(width = .75), width = .7) +
  geom_text(data = lab_a, aes(x = -Inf, y = Inf, label = txt), inherit.aes = FALSE, hjust = -.03, vjust = 1.15, size = 5.6 / .pt, lineheight = .95) +
  facet_wrap(~ Platform) + scale_fill_manual(values = c(Raw = "grey70", `Composition-adjusted` = "#B45432")) +
  scale_y_discrete(expand = expansion(add = c(.6, 2.2))) +
  labs(title = "A  One axis: expressed programmes versus mitochondrial cofactor acquisition",
       subtitle = "PC1 loadings of 14 features, all children of each platform; raw and after regressing out 7 marker cell scores",
       x = "PC1 loading", y = NULL) + th

wide$Feature <- factor(LAB[wide$Feature], levels = LAB[ord])
cl <- cons; cl$txt <- sprintf("loading r = %.2f", cl$r)
pB <- ggplot(wide, aes(y = Feature)) + geom_vline(xintercept = 0, colour = "grey40", linewidth = .3) +
  geom_segment(aes(x = Loading.Control, xend = Loading.ASD, yend = Feature), colour = "grey75", linewidth = .5) +
  geom_point(aes(x = Loading.Control, colour = "Fitted in controls"), size = 1.8) +
  geom_point(aes(x = Loading.ASD, colour = "Fitted in ASD"), size = 1.8) +
  geom_text(data = cl, aes(x = -Inf, y = Inf, label = txt), inherit.aes = FALSE, hjust = -.05, vjust = 1.3, size = 6 / .pt, fontface = "bold") +
  facet_wrap(~ Platform) + scale_colour_manual(values = c(`Fitted in controls` = "#5B7083", `Fitted in ASD` = "#C8553D")) +
  scale_y_discrete(expand = expansion(add = c(.6, 1.6))) +
  labs(title = "B  Same wiring in controls and ASD (composition-adjusted)", x = "PC1 loading", y = NULL) + th

Dp$Version <- factor(Dp$Version, c("Raw", "Adjusted"), c("Raw axis", "Composition-adjusted axis"))
Dp$txt <- sprintf("%+.2f, p = %s", Dp$g, format.pval(Dp$p, digits = 2, eps = 1e-3))
pC <- ggplot(Dp, aes(g, Version, colour = Platform)) + geom_vline(xintercept = 0, colour = "grey50", linetype = 2, linewidth = .3) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = .55, position = position_dodge(width = .55)) +
  geom_point(size = 2, position = position_dodge(width = .55)) +
  geom_text(aes(x = max(Dp$hi) + .08, label = txt), hjust = 0, size = 5.6 / .pt, position = position_dodge(width = .55), show.legend = FALSE) +
  scale_colour_manual(values = c(GPL570 = "#24588D", GPL6244 = "#D08C2B")) +
  scale_x_continuous(expand = expansion(mult = c(.05, .02))) + coord_cartesian(xlim = c(min(0, min(Dp$lo)) - .05, max(Dp$hi) + .75), clip = "off") +
  labs(title = "C  ASD position on the axis", subtitle = "Hedges' g, ASD − control, bootstrap 95% CI", x = "Hedges' g", y = NULL) + th

cap <- paste0("GSE18123: GPL570 n = ", St$n_ASD[1], " ASD / ", St$n_control[1], " controls; GPL6244 n = ", St$n_ASD[2], " / ", St$n_control[2],
  ". Adjusted = 7 cell scores regressed out. Genes shared with CAS layers or cell markers removed.\n",
  "Transcriptional co-variation in whole blood; not causal.")
fig <- pA / ((pB | pC) + plot_layout(widths = c(1.35, 1))) + plot_layout(heights = c(1.25, 1)) +
  plot_annotation(caption = cap, theme = theme(plot.caption = element_text(hjust = 0, size = 6, colour = "grey30", lineheight = 1.1)))
pdf_dev <- function(filename, width, height, ...) {
  if (Sys.info()[["sysname"]] == "Darwin") grDevices::quartz(type = "pdf", file = filename, width = width, height = height)
  else grDevices::cairo_pdf(filename, width = width, height = height) }
base <- file.path(OUT, paste0("FigureS_Activation_Acquisition_Axis_", TAG)); W <- 18; H <- 21
ggsave(paste0(base, ".pdf"), fig, width = W, height = H, units = "cm", device = pdf_dev)
ggsave(paste0(base, ".png"), fig, width = W, height = H, units = "cm", dpi = 600, bg = "white")
ggsave(paste0(base, ".tiff"), fig, width = W, height = H, units = "cm", dpi = 600, bg = "white", compression = "lzw")
cat("Written to", OUT, "\n"); print(St, digits = 2, row.names = FALSE); print(cons, digits = 2, row.names = FALSE); print(Dp, digits = 2, row.names = FALSE)
