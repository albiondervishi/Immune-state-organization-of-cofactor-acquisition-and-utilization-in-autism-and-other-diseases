#!/usr/bin/env Rscript
# =============================================================================
# VitD_Mito_Regulatory_ASD_v2_1.R
# v2.1 (rev): key-tile labels smaller and further apart.
# v2.1: Panel A transposed (outcomes as rows, vitamin D measures as columns) for readable numbers;
#       Panel B models renamed (Composition-adjusted / + AIPA-H / + immune-state axis); caption wrapped.
# Vitamin D activation genes, FOXP3/IL10, mitochondrial regulatory transcription, energy modules and
# cofactor acquisition in ASD blood  (A. Dervishi; redesign of VitD_Mito_Regulatory_ASD_v1_2.R)
#
# Changes from v1_2
#   - MIS and Global Gap removed (not manuscript terms). New outcome blocks in manuscript language:
#       Mitochondrial regulation (as v1_2) | FOXP3 / IL10 | Energy modules (mTOR, glycolysis, OXPHOS, HUSH,
#       SAM cycle; genes identical to ASD_TH17_Energy_mTOR_Glycolysis_v1.R) | Cofactor acquisition
#       (Mito-cofactor CAS, Vitamin A CAS; v5 workbook) | CD4 polarization (AIPA-H, locked score)
#     Vitamin D CAS is NOT an outcome: it shares genes with the vitamin D predictors.
#   - Composition adjustment = the same 7 marker cell scores as the composition supplementary figure
#     (T, B, NK, Mono, Neut, Platelet, Erythroid), instead of PCs from CellComposition_mTOR.
#   - Immune-state axis used as a SENSITIVITY covariate (it contains IL-10, mTOR and HUSH features, so it
#     is not used as an outcome).
#   - Figure A: one heatmap, each tile split diagonally (upper-left = GPL570, lower-right = GPL6244);
#     black outline = replicated (q < 0.05 on both platforms, same sign).
#     Figure B: replicated pairs only - beta with 95% CI under three models
#     (cells; cells + AIPA-H; cells + immune-state axis), per platform.
#
# Statistics: within ASD children, each platform separately; all variables z-scored within platform;
#   OLS standardized beta, HC3 robust SE; BH over all Panel A tests (both platforms).
# Not causal; transcript level only (not protein activity, not vitamin D status, not measured biogenesis).
#
# INPUT (data_dir): Expr_GSE18123_<platform>.rds; Cofactor_Architecture_GSE18123_<platform>_v5_0.xlsx
#   (Sample_Cofactor_Scores); optional immune-state axis: IMMUNE_AXIS_XLSX, otherwise searched in
#   ASD_Physiology_to_Pathology*.xlsx for a sheet with columns Sample + Immune_state_axis (or Demand_axis)
# OUTPUT: data_dir/VitD_Mito_Regulatory_ASD_v2_0/ (xlsx, pdf, png, tiff)
# =============================================================================
suppressPackageStartupMessages({ library(readxl); library(ggplot2); library(patchwork); library(writexl)
  library(sandwich); library(lmtest) })

data_dir <- Sys.getenv("COF_ROOT", path.expand("~/Desktop/TAO/Cofactors/Chat GPT Cofactors /Data_Excel_v5"))
OUT <- file.path(data_dir, "VitD_Mito_Regulatory_ASD_v2_1"); TAG <- "v2_1"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
PLAT <- c(GPL570 = "GSE18123_GPL570", GPL6244 = "GSE18123_GPL6244")
find_file <- function(fn) { p <- file.path(data_dir, fn); if (file.exists(p)) return(p)
  h <- list.files(data_dir, pattern = paste0("^", gsub(".", "\\.", fn, fixed = TRUE), "$"), recursive = TRUE, full.names = TRUE)
  if (length(h)) h[1] else NA_character_ }

## ---------------- definitions (all explicit) ----------------------------------------------------------
# vitamin D predictors
VITD_COMPOSITE <- c("GC", "LRP2", "CUBN", "AMN", "CYP2R1", "VDR", "RXRA", "RXRB", "RXRG", "CYP24A1", "CAMP")  # no CYP27B1
PRED <- c("CYP27B1", "CYP2R1", "VDR", "VitD_composite")
# mitochondrial regulation (as v1_2)
MITO_SETS <- list(
  PGC1_NRF1 = c("PPARGC1A", "PPARGC1B", "PPRC1", "NRF1", "GABPA", "GABPB1", "ESRRA"),
  TFAM_mtTx = c("TFAM", "TFB1M", "TFB2M", "POLRMT", "TEFM"),
  NAD_SIRT  = c("SIRT1", "SIRT3", "NAMPT", "NMNAT1"),
  AMPK      = c("PRKAA1", "PRKAA2", "PRKAB1", "PRKAB2", "PRKAG1", "PRKAG2"))
SINGLES <- c("CYP27B1", "CYP2R1", "VDR", "PPARGC1A", "NRF1", "TFAM", "SIRT1", "FOXP3", "IL10")
# energy modules (identical to ASD_TH17_Energy_mTOR_Glycolysis_v1.R)
ENERGY_SETS <- list(
  mTOR       = c("MTOR", "RPTOR", "MLST8", "RPS6KB1", "EIF4EBP1", "AKT1S1"),
  Glycolysis = c("SLC2A1", "SLC2A3", "HK2", "GPI", "PFKP", "PFKFB3", "ALDOA", "TPI1", "GAPDH", "PGK1", "PGAM1", "ENO1", "PKM", "LDHA"),
  OXPHOS     = c("NDUFA4", "NDUFB8", "SDHB", "UQCRC1", "COX5A", "ATP5F1A", "ATP5A1"),
  HUSH       = c("TASOR", "FAM208A", "MPHOSPH8", "PPHLN1", "MORC2", "SETDB1", "TRIM28"),
  SAM_cycle  = c("MAT2A", "MAT2B", "AHCY", "AHCYL1", "MTR", "MTRR"))
# composition: same 7 marker cell scores as the composition supplementary figure
CELLS <- list(T = c("CD3E", "CD3D", "CD3G", "CD2"), B = c("CD19", "MS4A1", "CD79A", "CD79B"), NK = c("NKG7", "GNLY", "KLRD1", "PRF1"),
              Mono = c("CD14", "LYZ", "CSF1R", "FCN1"), Neut = c("FCGR3B", "CSF3R", "CXCR2", "FPR1"),
              Platelet = c("ITGA2B", "GP9", "GP1BB", "TUBB1"), Erythroid = c("ALAS2", "CA1", "SLC4A1", "AHSP"))
# cofactor acquisition (v5 workbook layer scores)
MITO5 <- c("Vitamin B2 (Riboflavin)", "Vitamin B3 / NAD", "Vitamin B5 / CoA", "Vitamin B9 (Folate)", "Vitamin B12")
CAS_SYS <- list(MitoCAS = MITO5, A_CAS = "Vitamin A")

OUTC <- list(
  "Mitochondrial regulation" = c("PPARGC1A", "PGC1_NRF1", "NRF1", "TFAM", "TFAM_mtTx", "SIRT1", "NAD_SIRT", "AMPK"),
  "FOXP3 / IL10"             = c("FOXP3", "IL10"),
  "Energy modules"           = names(ENERGY_SETS),
  "Cofactor acquisition"     = names(CAS_SYS),
  "CD4"                      = "AIPA_H")
LAB <- c(CYP27B1 = "CYP27B1", CYP2R1 = "CYP2R1", VDR = "VDR", VitD_composite = "Vitamin D composite\n(no CYP27B1)",
         PPARGC1A = "PPARGC1A", PGC1_NRF1 = "PGC-1/NRF1 module", NRF1 = "NRF1", TFAM = "TFAM", TFAM_mtTx = "TFAM/mtDNA-Tx module",
         SIRT1 = "SIRT1", NAD_SIRT = "NAD/SIRT module", AMPK = "AMPK module", FOXP3 = "FOXP3", IL10 = "IL10",
         mTOR = "mTOR", Glycolysis = "Glycolysis", OXPHOS = "OXPHOS", HUSH = "HUSH", SAM_cycle = "SAM cycle",
         MitoCAS = "Mito-cofactor CAS", A_CAS = "Vitamin A CAS", AIPA_H = "AIPA-H")

## ---------------- helpers ------------------------------------------------------------------------------
zz <- function(x) { x <- as.numeric(x); s <- sd(x, na.rm = TRUE); if (!is.finite(s) || s == 0) return(rep(NA_real_, length(x))); (x - mean(x, na.rm = TRUE)) / s }
module <- function(e, g) { k <- intersect(g, rownames(e)); if (length(k) < 2) return(rep(NA_real_, ncol(e)))
  colMeans(t(apply(e[k, , drop = FALSE], 1, zz)), na.rm = TRUE) }
fit_one <- function(d, x, y, covs) {
  v <- unique(c(x, y, covs)); a <- d[, v, drop = FALSE]; a <- a[complete.cases(a), , drop = FALSE]
  if (nrow(a) < length(v) + 10) return(NULL)
  for (k in c(x, y)) a[[k]] <- zz(a[[k]])
  f <- lm(reformulate(c(x, covs), response = y), data = a); if (f$rank < length(coef(f))) return(NULL)
  ct <- coeftest(f, vcov. = vcovHC(f, type = "HC3")); b <- ct[x, 1]; se <- ct[x, 2]; df <- f$df.residual
  data.frame(n = nrow(a), Beta = b, SE_HC3 = se, CI_low = b - qt(.975, df) * se, CI_high = b + qt(.975, df) * se, p = ct[x, 4])
}

## ---------------- immune-state axis (optional) --------------------------------------------------------
axis_tab <- NULL
ax_files <- c(Sys.getenv("IMMUNE_AXIS_XLSX", ""),
              list.files(data_dir, pattern = "Physiology_to_Pathology.*\\.xlsx$", recursive = TRUE, full.names = TRUE))
for (f in ax_files[nzchar(ax_files) & file.exists(ax_files)]) {
  for (sh in excel_sheets(f)) {
    hd <- names(read_excel(f, sheet = sh, n_max = 0)); col <- intersect(c("Immune_state_axis", "Demand_axis"), hd)
    if ("Sample" %in% hd && length(col)) {
      t <- as.data.frame(read_excel(f, sheet = sh)); axis_tab <- data.frame(Sample = t$Sample, Immune_axis = as.numeric(t[[col[1]]]))
      axis_src <- paste0(basename(f), " / ", sh, " / ", col[1]); break }
  }
  if (!is.null(axis_tab)) break
}
if (is.null(axis_tab)) { message("Immune-state axis not found: Panel B runs without that model (set IMMUNE_AXIS_XLSX)"); axis_src <- "not found"
} else message("Immune-state axis: ", axis_src)

## ---------------- build per platform ------------------------------------------------------------------
dat <- list(); coverage <- list()
for (p in names(PLAT)) {
  ef <- find_file(paste0("Expr_", PLAT[[p]], ".rds")); wf <- find_file(paste0("Cofactor_Architecture_", PLAT[[p]], "_v5_0.xlsx"))
  if (is.na(ef) || is.na(wf)) stop("Missing expression or v5 workbook for ", p)
  e <- as.matrix(readRDS(ef)); storage.mode(e) <- "double"
  S <- as.data.frame(read_excel(wf, sheet = "Sample_Cofactor_Scores")); gcol <- if ("Group2" %in% names(S)) "Group2" else "Group"
  S <- S[S$Sample %in% colnames(e) & S[[gcol]] != "Control", ]          # ASD children only
  e <- e[, S$Sample, drop = FALSE]
  allsets <- c(MITO_SETS, ENERGY_SETS, CELLS, list(VitD_composite = VITD_COMPOSITE, Singles = SINGLES))
  coverage[[p]] <- do.call(rbind, lapply(names(allsets), function(k) data.frame(Platform = p, Set = k,
    Requested = length(allsets[[k]]), Present = sum(allsets[[k]] %in% rownames(e)),
    Missing = paste(setdiff(allsets[[k]], rownames(e)), collapse = ", "))))
  d <- data.frame(Sample = S$Sample)
  for (g in SINGLES) d[[g]] <- if (g %in% rownames(e)) zz(e[g, ]) else NA_real_
  for (s in names(MITO_SETS)) d[[s]] <- zz(module(e, MITO_SETS[[s]]))
  for (s in names(ENERGY_SETS)) d[[s]] <- zz(module(e, ENERGY_SETS[[s]]))
  d$VitD_composite <- zz(module(e, VITD_COMPOSITE))
  for (s in names(CELLS)) d[[paste0("cell_", s)]] <- zz(module(e, CELLS[[s]]))
  need <- unique(paste0(unlist(CAS_SYS), "_CAS")); nm <- setdiff(c(need, "AIPA_H"), names(S))
  if (length(nm)) stop(p, ": workbook lacks ", paste(nm, collapse = ", "))
  for (k in names(CAS_SYS)) d[[k]] <- zz(rowMeans(sapply(CAS_SYS[[k]], function(s) zz(S[[paste0(s, "_CAS")]])), na.rm = TRUE))
  d$AIPA_H <- zz(S$AIPA_H)
  d$Immune_axis <- if (!is.null(axis_tab)) zz(axis_tab$Immune_axis[match(d$Sample, axis_tab$Sample)]) else NA_real_
  d$Platform <- p; dat[[p]] <- d
}
CELLV <- paste0("cell_", names(CELLS))
overlap <- do.call(rbind, lapply(names(c(MITO_SETS, ENERGY_SETS)), function(k)
  data.frame(Module = k, Shared_with_VitD_composite = paste(intersect(c(MITO_SETS, ENERGY_SETS)[[k]], VITD_COMPOSITE), collapse = ", "))))

## ---------------- Panel A: all predictor x outcome, cells adjusted ------------------------------------
ylist <- unlist(OUTC, use.names = FALSE); grp_of <- setNames(rep(names(OUTC), lengths(OUTC)), ylist)
A <- do.call(rbind, lapply(names(dat), function(p) do.call(rbind, lapply(PRED, function(x) do.call(rbind, lapply(ylist, function(y) {
  r <- fit_one(dat[[p]], x, y, CELLV); if (is.null(r)) return(NULL)
  cbind(Platform = p, Predictor = x, Outcome = y, Block = grp_of[[y]], r) }))))))
A$q_BH <- p.adjust(A$p, "BH")
w <- reshape(A[, c("Predictor", "Outcome", "Platform", "Beta", "q_BH")], idvar = c("Predictor", "Outcome"),
             timevar = "Platform", direction = "wide")
w$Status <- with(w, ifelse(q_BH.GPL570 < .05 & q_BH.GPL6244 < .05 & sign(Beta.GPL570) == sign(Beta.GPL6244), "Replicated",
                    ifelse(q_BH.GPL570 < .05 & q_BH.GPL6244 < .05, "Opposite sign",
                    ifelse((q_BH.GPL570 < .05 | q_BH.GPL6244 < .05) & sign(Beta.GPL570) == sign(Beta.GPL6244), "One platform, same direction",
                    ifelse(q_BH.GPL570 < .05 | q_BH.GPL6244 < .05, "One platform, opposite direction", "Not significant")))))
w$Status[is.na(w$Status)] <- "Not estimable on one platform"
w$Note <- ifelse(w$Predictor %in% c("CYP2R1", "VDR"), "Predictor is also part of the vitamin D composite", "")

## ---------------- Panel B: replicated pairs under three models ----------------------------------------
rp <- w[w$Status == "Replicated", c("Predictor", "Outcome")]
MODELS <- list(`Composition-adjusted` = character(0), `+ AIPA-H` = "AIPA_H", `+ immune-state axis` = "Immune_axis")
if (is.null(axis_tab)) MODELS[["+ immune-state axis"]] <- NULL
Bt <- if (nrow(rp)) do.call(rbind, lapply(names(dat), function(p) do.call(rbind, lapply(seq_len(nrow(rp)), function(i) {
  x <- rp$Predictor[i]; y <- rp$Outcome[i]
  do.call(rbind, lapply(names(MODELS), function(mn) { extra <- setdiff(MODELS[[mn]], c(x, y))
    if (length(MODELS[[mn]]) && !length(extra)) return(NULL)
    r <- fit_one(dat[[p]], x, y, c(CELLV, extra)); if (is.null(r)) return(NULL)
    cbind(Platform = p, Predictor = x, Outcome = y, Model = mn, r) })) })))) else NULL

## ---------------- save tables ---------------------------------------------------------------------------
readme <- data.frame(Item = c("Design", "Adjustment", "Statistics", "Multiplicity", "Replication", "Panel B", "Immune-state axis",
                              "Overlap", "Caveat"),
  Detail = c("ASD children only; GPL570 and GPL6244 analysed separately",
             "7 marker cell scores (T, B, NK, Mono, Neut, Platelet, Erythroid), same as the composition supplementary figure",
             "All variables z-scored within platform; OLS standardized beta, HC3 robust SE",
             "BH over all Panel A tests, both platforms together",
             "q < 0.05 on both platforms with the same sign",
             "Replicated pairs re-fitted with + AIPA-H and + immune-state axis (sensitivity)",
             paste("Source:", axis_src, "- contains IL-10, mTOR and HUSH features, therefore used only as a covariate"),
             "CYP2R1 and VDR are inside the vitamin D composite; Vitamin D CAS not used as outcome (shares genes with predictors)",
             "Transcriptional associations in whole blood; not vitamin D status, not protein activity, not causal"))
write_xlsx(list(README = readme, PanelA_Regressions = A, Replication = w, PanelB_Sensitivity = if (is.null(Bt)) data.frame() else Bt,
                Gene_coverage = do.call(rbind, coverage), Module_overlap_VitD = overlap,
                Samples = do.call(rbind, dat)), file.path(OUT, paste0("VitD_Mito_Regulatory_ASD_", TAG, ".xlsx")))

## ---------------- Panel A figure: split tiles, outcomes as rows -------------------------------------------
fmt <- function(x) { s <- sprintf("%.2f", round(x, 2)); s[s == "-0.00"] <- "0.00"; sub("^-", "−", s) }
BLK_LAB <- c("Mitochondrial regulation" = "Mitochondrial regulation", "FOXP3 / IL10" = "FOXP3 / IL10",
             "Energy modules" = "Energy modules", "Cofactor acquisition" = "Cofactor acquisition", "CD4" = "CD4 polarization")
# y positions: rows top-down, one header row above each block
yy <- c(); hdr <- data.frame(Block = character(0), y = numeric(0)); cur <- 0
for (k in names(OUTC)) { cur <- cur + 1.05; hdr <- rbind(hdr, data.frame(Block = BLK_LAB[[k]], y = -cur + .1))
  for (o in OUTC[[k]]) { cur <- cur + 1; yy[o] <- -cur } }
xpos <- setNames(seq_along(PRED), PRED)
A$x <- xpos[A$Predictor]; A$y <- yy[A$Outcome]; A$id <- paste(A$Platform, A$Predictor, A$Outcome)
hw <- .48; hh <- .46
tri <- do.call(rbind, lapply(seq_len(nrow(A)), function(i) { x <- A$x[i]; y <- A$y[i]
  if (A$Platform[i] == "GPL570") data.frame(id = A$id[i], px = c(x - hw, x - hw, x + hw), py = c(y - hh, y + hh, y + hh))
  else data.frame(id = A$id[i], px = c(x - hw, x + hw, x + hw), py = c(y - hh, y - hh, y + hh)) }))
tri$Beta <- A$Beta[match(tri$id, A$id)]
A$tx <- A$x + ifelse(A$Platform == "GPL570", -.24, .24); A$ty <- A$y + ifelse(A$Platform == "GPL570", .17, -.17)
A$lab <- paste0(fmt(A$Beta), ifelse(A$q_BH < .05, "*", ""))
rep_tiles <- w[w$Status == "Replicated", c("Predictor", "Outcome")]
rep_tiles$x <- xpos[rep_tiles$Predictor]; rep_tiles$y <- yy[rep_tiles$Outcome]
# key tile in the free right part of the first header row
kx <- max(xpos); ky <- hdr$y[1]
key <- rbind(data.frame(g = "a", px = c(kx - hw, kx - hw, kx + hw), py = c(ky - hh, ky + hh, ky + hh)),
             data.frame(g = "b", px = c(kx - hw, kx + hw, kx + hw), py = c(ky - hh, ky - hh, ky + hh)))

pA <- ggplot() +
  geom_polygon(data = tri, aes(px, py, group = id, fill = Beta), colour = "white", linewidth = .4) +
  geom_text(data = A, aes(tx, ty, label = lab), size = 6 / .pt) +
  geom_tile(data = rep_tiles, aes(x, y), width = 2 * hw + .02, height = 2 * hh + .02, fill = NA, colour = "black", linewidth = .65) +
  geom_text(data = hdr, aes(x = .5, y = y, label = Block), hjust = 0, vjust = .5, size = 6.8 / .pt, fontface = "bold") +
  geom_polygon(data = key, aes(px, py, group = g), fill = c(rep("grey78", 3), rep("grey92", 3)), colour = "white") +
  annotate("text", x = kx - .26, y = ky + .2, label = "GPL570", size = 4.8 / .pt) +
  annotate("text", x = kx + .25, y = ky - .2, label = "GPL6244", size = 4.8 / .pt) +
  annotate("text", x = kx - .58, y = ky, label = "Each tile:", hjust = 1, size = 6.2 / .pt, fontface = "bold") +
  scale_fill_gradient2(low = "#24588D", mid = "white", high = "#B45432", midpoint = 0, limits = c(-.8, .8),
                       oob = scales::squish, name = "Standardized beta",
                       guide = guide_colorbar(direction = "horizontal", title.position = "top",
                                              barwidth = unit(90, "pt"), barheight = unit(6, "pt"))) +
  scale_x_continuous(breaks = xpos, labels = unname(LAB[PRED]), position = "top", expand = expansion(add = c(.08, .08))) +
  scale_y_continuous(breaks = yy, labels = unname(LAB[names(yy)]), expand = expansion(add = c(.15, .15))) +
  coord_cartesian(xlim = c(.5, max(xpos) + .5), clip = "off") +
  labs(title = "A  Vitamin D activation genes and their transcriptional partners", x = NULL, y = NULL) +
  theme_minimal(base_size = 7) +
  theme(panel.grid = element_blank(), axis.text.x.top = element_text(size = 6.6, face = "bold", colour = "grey10", lineheight = .9),
        axis.text.y = element_text(size = 6.6, colour = "grey10"), plot.title = element_text(face = "bold", size = 8.5),
        legend.position = "bottom", legend.title = element_text(size = 6.6, face = "bold"), legend.text = element_text(size = 6.3),
        plot.margin = margin(4, 4, 2, 4))

## ---------------- Panel B figure ----------------------------------------------------------------------------
if (!is.null(Bt) && nrow(Bt)) {
  Bt$Pair <- paste0(gsub("\n", " ", LAB[Bt$Predictor]), "\n→ ", LAB[Bt$Outcome])
  Bt$Pair <- factor(Bt$Pair, levels = rev(unique(Bt$Pair)))
  Bt$Model <- factor(Bt$Model, levels = names(MODELS))
  pB <- ggplot(Bt, aes(Beta, Pair, colour = Model, group = Model)) +
    geom_vline(xintercept = 0, colour = "grey60", linewidth = .3) +
    geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0, linewidth = .5, position = position_dodge(width = .65)) +
    geom_point(size = 1.8, position = position_dodge(width = .65)) +
    facet_wrap(~ Platform, ncol = 1) +
    scale_colour_manual(values = c(`Composition-adjusted` = "black", `+ AIPA-H` = "#3C7A4A", `+ immune-state axis` = "#B45432"),
                        name = NULL) +
    guides(colour = guide_legend(ncol = 1)) +
    labs(title = "B  Replicated associations\n    under additional adjustment",
         subtitle = "Standardized beta, HC3 95% CI", x = "Standardized beta", y = NULL) +
    theme_minimal(base_size = 7) +
    theme(panel.grid.minor = element_blank(), panel.border = element_rect(fill = NA, colour = "grey85", linewidth = .3),
          strip.text = element_text(face = "bold", size = 7), plot.title = element_text(face = "bold", size = 8.5),
          plot.subtitle = element_text(size = 6.4, colour = "grey30"), axis.text = element_text(size = 6.4),
          axis.text.y = element_text(lineheight = .9), legend.position = "bottom",
          legend.text = element_text(size = 6.4), plot.margin = margin(4, 4, 2, 6))
  fig <- (pA | pB) + plot_layout(widths = c(1.45, 1))
} else fig <- pA
nR <- length(yy)
H <- max(13, 3.2 + .52 * nR + .45 * length(OUTC))
fig <- fig + plot_annotation(
  caption = paste0(
    "ASD children, GSE18123 (n = ", nrow(dat$GPL570), " GPL570, n = ", nrow(dat$GPL6244), " GPL6244). ",
    "Each tile: upper-left triangle = GPL570, lower-right triangle = GPL6244.\n",
    "All models adjusted for 7 marker cell scores (T, B, NK, monocytes, neutrophils, platelets, erythroid). ",
    "* BH q < 0.05 (all Panel A tests).\n",
    "Black outline = q < 0.05 on both platforms with the same sign. ",
    "Vitamin D composite = GC, LRP2, CUBN, AMN, CYP2R1, VDR, RXRA/B/G, CYP24A1, CAMP (no CYP27B1).\n",
    "Transcriptional associations in whole blood; not vitamin D status, protein activity or causal effects."),
  theme = theme(plot.caption = element_text(hjust = 0, size = 6.2, colour = "grey30", lineheight = 1.1)))

base <- file.path(OUT, paste0("FigureS_VitD_Mito_Regulatory_", TAG))
ggsave(paste0(base, ".pdf"), fig, width = 18, height = H, units = "cm", device = if (capabilities("cairo")) cairo_pdf else "pdf")
ggsave(paste0(base, ".png"), fig, width = 18, height = H, units = "cm", dpi = 600, bg = "white")
ggsave(paste0(base, ".tiff"), fig, width = 18, height = H, units = "cm", dpi = 600, bg = "white", compression = "lzw")
cat("Written to", OUT, "\n"); print(w[w$Status %in% c("Replicated", "Opposite sign"), c("Predictor", "Outcome", "Status")], row.names = FALSE)
