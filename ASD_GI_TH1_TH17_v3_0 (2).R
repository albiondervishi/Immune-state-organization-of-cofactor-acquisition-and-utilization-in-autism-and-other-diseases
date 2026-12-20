#!/usr/bin/env Rscript
# =============================================================================
# ASD_GI_TH1_TH17_v3_0.R
# GI-associated whole-blood signatures versus TH1 and TH17 transcription in ASD: all children and the
# TH1/Tfh/FOXP3+ Treg/Tr1-like pole  (A. Dervishi; redesign of ASD_GI_Within_TH1_Pole_TH1_TH17_v1_0.R and
# ASD_GI_TH1pole_Adjusted_PrimarySource_v2_0.R in the style of Figure S5)
#
# Changes
#   - Inputs: v5 workbooks (TH1_z, TH17_z, six subtype z-scores), not v2.3
#   - Pole rule as Figure_Main_TH17_Metabolic_v7.R: dominant (highest) of the six subtype z-scores;
#     TH1/Tfh/FOXP3+ Treg/Tr1-like pole unless TH17_z or TH2_z is highest. TH2/TH17 pole too small for
#     adjusted models (shown in caption only).
#   - Gene overlap removed from the GI signatures: genes of the TH1 / TH17 programs (TNF, IL22) and genes
#     used as composition markers (CD14) are dropped before scoring
#   - Composition adjustment: the same 7 marker cell scores as Figures S4/S5; Global Gap removed
#   - Panel A: split tiles (upper-left GPL570, lower-right GPL6244); columns TH1, TH17 in all ASD children
#     and in the TH1-like pole. Panel B: replicated pairs + the other CD4 program, + immune-state axis
#
# Statistics: OLS standardized beta, HC3 robust SE; BH over all Panel A tests. Whole-blood RNA proxies:
#   not intestinal barrier, LPS, IgA or dysbiosis measurements; not causal.
# OUTPUT: COF_ROOT/ASD_GI_TH1_TH17_v3_0/ (xlsx, pdf, png, tiff)
# =============================================================================
suppressPackageStartupMessages({ library(readxl); library(ggplot2); library(patchwork); library(writexl)
  library(sandwich); library(lmtest) })

data_dir <- Sys.getenv("COF_ROOT", path.expand("~/Desktop/TAO/Cofactors/Chat GPT Cofactors /Data_Excel_v5"))
OUT <- file.path(data_dir, "ASD_GI_TH1_TH17_v3_0"); TAG <- "v3_0"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
PLAT <- c(GPL570 = "GSE18123_GPL570", GPL6244 = "GSE18123_GPL6244")
find_file <- function(fn) { p <- file.path(data_dir, fn); if (file.exists(p)) return(p)
  h <- list.files(data_dir, pattern = paste0("^", gsub(".", "\\.", fn, fixed = TRUE), "$"), recursive = TRUE, full.names = TRUE)
  if (length(h)) h[1] else NA_character_ }

## ---------------- definitions (original GI gene sets, explicit) ---------------------------------------
GI <- list(
  LPS_TLR4   = c("TLR4", "LY96", "CD14", "LBP", "MYD88", "TICAM1", "TIRAP", "IRAK1", "IRAK4", "TRAF6"),
  NFKB       = c("NFKB1", "NFKBIA", "TNFAIP3", "RELA", "IL1B", "TNF", "IL6", "CXCL8", "CCL2", "PTGS2"),
  IGA_PC     = c("IGHA1", "IGHA2", "JCHAIN", "MZB1", "XBP1", "PRDM1", "TNFRSF13B", "TNFRSF13C", "TNFSF13", "TNFSF13B"),
  EPITHELIAL = c("EPCAM", "OCLN", "TJP1", "CLDN1", "CLDN4", "MUC2", "MUC1", "PIGR", "KRT18", "KRT19", "DEFB1", "REG3A"),
  MUCOSAL    = c("IL22", "IL22RA1", "IL22RA2", "IL17RA", "IL17RC", "NOD2", "LCN2", "DEFB1", "REG3A", "S100A8", "S100A9"))
# CD4 programs behind TH1_z / TH17_z (manuscript definitions) - used only to remove shared genes
TH1_GENES  <- c("TBX21", "IFNG", "TNF", "STAT1", "STAT4", "IL12RB1", "IL12RB2")
TH17_GENES <- c("RORC", "CCR6", "IL23R", "STAT3", "IL17A", "IL17F", "IL22", "IL6R")
CELLS <- list(T = c("CD3E", "CD3D", "CD3G", "CD2"), B = c("CD19", "MS4A1", "CD79A", "CD79B"), NK = c("NKG7", "GNLY", "KLRD1", "PRF1"),
              Mono = c("CD14", "LYZ", "CSF1R", "FCN1"), Neut = c("FCGR3B", "CSF3R", "CXCR2", "FPR1"),
              Platelet = c("ITGA2B", "GP9", "GP1BB", "TUBB1"), Erythroid = c("ALAS2", "CA1", "SLC4A1", "AHSP"))
REMOVE <- unique(c(TH1_GENES, TH17_GENES, unlist(CELLS)))
GI_CLEAN <- lapply(GI, setdiff, y = REMOVE)
SUBZ <- c("TH1_z", "Tr1_like_z", "Tfh_z", "TH2_z", "FOXP3_Treg_z", "TH17_z")
PRED <- c("TH1", "TH17")
GROUPS <- c(ALL = "All ASD children", POLE = "TH1/Tfh/FOXP3⁺ Treg/\nTr1-like pole")
BLOCKS <- list("Microbial sensing / inflammation" = c("LPS_TLR4", "NFKB"), "IgA" = "IGA_PC",
               "Barrier / mucosal (exploratory)" = c("EPITHELIAL", "MUCOSAL"))
LAB <- c(LPS_TLR4 = "LPS / TLR4 sensing", NFKB = "NF-κB inflammatory response", IGA_PC = "IgA plasma-cell program",
         EPITHELIAL = "Epithelial barrier", MUCOSAL = "Mucosal defence", TH1 = "TH1", TH17 = "TH17")

## ---------------- helpers (as Figure S5) --------------------------------------------------------------
zz <- function(x) { x <- as.numeric(x); s <- sd(x, na.rm = TRUE); if (!is.finite(s) || s == 0) return(rep(NA_real_, length(x))); (x - mean(x, na.rm = TRUE)) / s }
cz <- function(v, ctrl) (v - mean(v[ctrl])) / sd(v[ctrl])
sig_score <- function(E, g, ctrl) { k <- intersect(g, rownames(E)); if (length(k) < 2) return(rep(NA_real_, ncol(E)))
  colMeans(t(apply(E[k, , drop = FALSE], 1, cz, ctrl = ctrl)), na.rm = TRUE) }
fit_one <- function(d, x, y, covs) {
  v <- unique(c(x, y, covs)); a <- d[, v, drop = FALSE]; a <- a[complete.cases(a), , drop = FALSE]
  if (nrow(a) < length(v) + 10) return(NULL)
  for (k in c(x, y)) a[[k]] <- zz(a[[k]])
  f <- lm(reformulate(c(x, covs), response = y), data = a); if (f$rank < length(coef(f))) return(NULL)
  ct <- coeftest(f, vcov. = vcovHC(f, type = "HC3")); b <- ct[x, 1]; se <- ct[x, 2]; df <- f$df.residual
  data.frame(n = nrow(a), Beta = b, SE_HC3 = se, CI_low = b - qt(.975, df) * se, CI_high = b + qt(.975, df) * se, p = ct[x, 4])
}

## ---------------- immune-state axis (optional) --------------------------------------------------------
axis_tab <- NULL; axis_src <- "not found"
ax_files <- c(Sys.getenv("IMMUNE_AXIS_XLSX", ""),
              list.files(data_dir, pattern = "Physiology_to_Pathology.*\\.xlsx$", recursive = TRUE, full.names = TRUE))
for (f in ax_files[nzchar(ax_files) & file.exists(ax_files)]) {
  for (sh in excel_sheets(f)) {
    hd <- names(read_excel(f, sheet = sh, n_max = 0)); col <- intersect(c("Immune_state_axis", "Demand_axis"), hd)
    if ("Sample" %in% hd && length(col)) { t <- as.data.frame(read_excel(f, sheet = sh))
      axis_tab <- data.frame(Sample = t$Sample, Immune_axis = as.numeric(t[[col[1]]])); axis_src <- paste(basename(f), sh, col[1], sep = " / "); break } }
  if (!is.null(axis_tab)) break
}
message("Immune-state axis: ", axis_src)

## ---------------- immune-state axis (optional) --------------------------------------------------------
axis_tab <- NULL; axis_src <- "not found"
ax_files <- c(Sys.getenv("IMMUNE_AXIS_XLSX", ""),
              list.files(data_dir, pattern = "Physiology_to_Pathology.*\\.xlsx$", recursive = TRUE, full.names = TRUE))
for (f in ax_files[nzchar(ax_files) & file.exists(ax_files)]) {
  for (sh in excel_sheets(f)) {
    hd <- names(read_excel(f, sheet = sh, n_max = 0)); col <- intersect(c("Immune_state_axis", "Demand_axis"), hd)
    if ("Sample" %in% hd && length(col)) { t <- as.data.frame(read_excel(f, sheet = sh))
      axis_tab <- data.frame(Sample = t$Sample, Immune_axis = as.numeric(t[[col[1]]])); axis_src <- paste(basename(f), sh, col[1], sep = " / "); break } }
  if (!is.null(axis_tab)) break
}
message("Immune-state axis: ", axis_src)

## ---------------- build per platform ------------------------------------------------------------------
dat <- list(); coverage <- list(); poleN <- list()
for (p in names(PLAT)) {
  ef <- find_file(paste0("Expr_", PLAT[[p]], ".rds")); wf <- find_file(paste0("Cofactor_Architecture_", PLAT[[p]], "_v5_0.xlsx"))
  if (is.na(ef) || is.na(wf)) stop("Missing expression or v5 workbook for ", p)
  E <- as.matrix(readRDS(ef)); storage.mode(E) <- "double"
  S <- as.data.frame(read_excel(wf, sheet = "Sample_Cofactor_Scores")); gcol <- if ("Group2" %in% names(S)) "Group2" else "Group"
  nm <- setdiff(SUBZ, names(S)); if (length(nm)) stop(p, ": workbook lacks ", paste(nm, collapse = ", "))
  S <- S[S$Sample %in% colnames(E), ]; E <- E[, S$Sample, drop = FALSE]; ctrl <- S[[gcol]] == "Control"
  coverage[[p]] <- do.call(rbind, lapply(names(GI), function(k) data.frame(Platform = p, Signature = k,
    Original = paste(GI[[k]], collapse = ", "), Removed_overlap = paste(intersect(GI[[k]], REMOVE), collapse = ", "),
    Used = paste(intersect(GI_CLEAN[[k]], rownames(E)), collapse = ", "),
    Missing = paste(setdiff(GI_CLEAN[[k]], rownames(E)), collapse = ", "))))
  d <- data.frame(Sample = S$Sample, ASD = !ctrl)
  for (k in names(GI)) d[[k]] <- sig_score(E, GI_CLEAN[[k]], ctrl)
  for (k in names(CELLS)) d[[paste0("cell_", k)]] <- sig_score(E, CELLS[[k]], ctrl)
  d$TH1 <- as.numeric(S$TH1_z); d$TH17 <- as.numeric(S$TH17_z)
  win <- SUBZ[max.col(as.matrix(sapply(S[SUBZ], as.numeric)), ties.method = "first")]
  d$Pole <- ifelse(win %in% c("TH2_z", "TH17_z"), "TH2/TH17", "TH1-like")
  d$Immune_axis <- if (!is.null(axis_tab)) axis_tab$Immune_axis[match(d$Sample, axis_tab$Sample)] else NA_real_
  d <- d[d$ASD, ]; d$Platform <- p; dat[[p]] <- d
  poleN[[p]] <- table(factor(d$Pole, c("TH1-like", "TH2/TH17")))
}
CELLV <- paste0("cell_", names(CELLS))
OUTC <- unlist(BLOCKS, use.names = FALSE)
subset_of <- function(d, g) if (g == "ALL") d else d[d$Pole == "TH1-like", ]

## ---------------- Panel A ------------------------------------------------------------------------------
A <- do.call(rbind, lapply(names(dat), function(p) do.call(rbind, lapply(names(GROUPS), function(g) do.call(rbind,
  lapply(PRED, function(x) do.call(rbind, lapply(OUTC, function(y) {
    r <- fit_one(subset_of(dat[[p]], g), x, y, CELLV)
    if (is.null(r)) r <- data.frame(n = NA, Beta = NA, SE_HC3 = NA, CI_low = NA, CI_high = NA, p = NA)
    cbind(Platform = p, Group = g, Predictor = x, Outcome = y, r) }))))))))
A$q_BH <- NA_real_; ok <- is.finite(A$p); A$q_BH[ok] <- p.adjust(A$p[ok], "BH")
A$col <- paste(A$Group, A$Predictor)
w <- reshape(A[, c("col", "Group", "Predictor", "Outcome", "Platform", "Beta", "q_BH")], idvar = c("col", "Group", "Predictor", "Outcome"),
             timevar = "Platform", direction = "wide")
s1 <- w$q_BH.GPL570 < .05; s2 <- w$q_BH.GPL6244 < .05; same <- sign(w$Beta.GPL570) == sign(w$Beta.GPL6244)
w$Status <- ifelse(is.na(s1) | is.na(s2), "Not estimable",
            ifelse(s1 & s2 & same, "Replicated", ifelse(s1 & s2, "Opposite sign",
            ifelse((s1 | s2) & same, "One platform, same direction", ifelse(s1 | s2, "One platform, opposite direction", "Not significant")))))

## ---------------- Panel B ------------------------------------------------------------------------------
rp <- w[w$Status == "Replicated", c("Group", "Predictor", "Outcome")]
Bt <- if (nrow(rp)) do.call(rbind, lapply(names(dat), function(p) do.call(rbind, lapply(seq_len(nrow(rp)), function(i) {
  g <- rp$Group[i]; x <- rp$Predictor[i]; y <- rp$Outcome[i]; other <- setdiff(PRED, x)
  M <- list(`Composition-adjusted` = character(0), `+ other CD4 program` = other, `+ immune-state axis` = "Immune_axis")
  if (is.null(axis_tab)) M[["+ immune-state axis"]] <- NULL
  do.call(rbind, lapply(names(M), function(mn) { r <- fit_one(subset_of(dat[[p]], g), x, y, c(CELLV, M[[mn]]))
    if (is.null(r)) return(NULL); cbind(Platform = p, Group = g, Predictor = x, Outcome = y, Model = mn, r) })) })))) else NULL

## ---------------- tables -------------------------------------------------------------------------------
readme <- data.frame(Item = c("Design", "Pole rule", "Signatures", "Overlap removed", "Adjustment", "Statistics", "Multiplicity",
                              "Replication", "Panel B", "Immune-state axis", "Caveat"),
  Detail = c("ASD children (all) and TH1/Tfh/FOXP3+ Treg/Tr1-like pole; GPL570 and GPL6244 separately; v5 workbooks",
             "Highest of six subtype z-scores; TH2/TH17 pole if TH17_z or TH2_z (too small for adjusted models)",
             "Original GI gene sets; control-referenced z, mean over genes",
             paste("Genes of TH1/TH17 programs and composition markers removed from GI sets:",
                   paste(sort(intersect(unlist(GI), REMOVE)), collapse = ", ")),
             "7 marker cell scores (T, B, NK, Mono, Neut, Platelet, Erythroid), as Figures S4/S5",
             "OLS standardized beta, HC3 robust SE", "BH over all Panel A tests",
             "q < 0.05 on both platforms with the same sign", "Replicated pairs + other CD4 program, + immune-state axis",
             paste("Source:", axis_src),
             "Whole-blood RNA proxies; epithelial genes are barely expressed in blood; not gut measurements; not causal"))
write_xlsx(list(README = readme, Signature_genes = do.call(rbind, coverage), PanelA = A, Replication = w,
                PanelB = if (is.null(Bt)) data.frame() else Bt, Samples = do.call(rbind, dat)),
           file.path(OUT, paste0("GI_TH1_TH17_", TAG, ".xlsx")))

## ---------------- Panel A figure ---------------------------------------------------------------------
fmt <- function(x) { s <- sprintf("%.2f", round(x, 2)); s[s == "-0.00"] <- "0.00"; sub("^-", "−", s) }
yy <- c(); hdr <- data.frame(Block = character(0), y = numeric(0)); cur <- 0
for (k in names(BLOCKS)) { cur <- cur + 1.05; hdr <- rbind(hdr, data.frame(Block = k, y = -cur + .1))
  for (o in BLOCKS[[k]]) { cur <- cur + 1; yy[o] <- -cur } }
cols <- c("ALL TH1", "ALL TH17", "POLE TH1", "POLE TH17")
xpos <- setNames(c(1, 2, 3.35, 4.35), cols)
A$x <- xpos[A$col]; A$y <- yy[A$Outcome]; A$id <- paste(A$Platform, A$col, A$Outcome)
hw <- .48; hh <- .46
tri <- do.call(rbind, lapply(seq_len(nrow(A)), function(i) { x <- A$x[i]; y <- A$y[i]
  if (A$Platform[i] == "GPL570") data.frame(id = A$id[i], px = c(x - hw, x - hw, x + hw), py = c(y - hh, y + hh, y + hh))
  else data.frame(id = A$id[i], px = c(x - hw, x + hw, x + hw), py = c(y - hh, y - hh, y + hh)) }))
tri$Beta <- A$Beta[match(tri$id, A$id)]
A$tx <- A$x + ifelse(A$Platform == "GPL570", -.24, .24); A$ty <- A$y + ifelse(A$Platform == "GPL570", .17, -.17)
A$lab <- ifelse(is.finite(A$Beta), paste0(fmt(A$Beta), ifelse(is.finite(A$q_BH) & A$q_BH < .05, "*", "")), "n.e.")
rep_tiles <- w[w$Status == "Replicated", c("col", "Outcome")]
rep_tiles$x <- xpos[rep_tiles$col]; rep_tiles$y <- yy[rep_tiles$Outcome]
ghdr <- data.frame(x = c(1.5, 3.85), y = .55, lab = unname(GROUPS))
kx <- max(xpos); ky <- hdr$y[1]
key <- rbind(data.frame(g = "a", px = c(kx - hw, kx - hw, kx + hw), py = c(ky - hh, ky + hh, ky + hh)),
             data.frame(g = "b", px = c(kx - hw, kx + hw, kx + hw), py = c(ky - hh, ky - hh, ky + hh)))
pA <- ggplot() +
  geom_polygon(data = tri, aes(px, py, group = id, fill = Beta), colour = "white", linewidth = .4) +
  geom_text(data = A, aes(tx, ty, label = lab), size = 6 / .pt) +
  geom_tile(data = rep_tiles, aes(x, y), width = 2 * hw + .02, height = 2 * hh + .02, fill = NA, colour = "black", linewidth = .65) +
  geom_text(data = hdr, aes(x = .5, y = y, label = Block), hjust = 0, size = 6.8 / .pt, fontface = "bold") +
  geom_text(data = ghdr, aes(x, y, label = lab), size = 6.8 / .pt, fontface = "bold", lineheight = .9, vjust = 0) +
  geom_segment(data = data.frame(x0 = c(.55, 2.9), x1 = c(2.45, 4.8)), aes(x = x0, xend = x1, y = .45, yend = .45),
               colour = "grey40", linewidth = .3) +
  geom_polygon(data = key, aes(px, py, group = g), fill = c(rep("grey78", 3), rep("grey92", 3)), colour = "white") +
  annotate("text", x = kx - .26, y = ky + .2, label = "GPL570", size = 4.8 / .pt) +
  annotate("text", x = kx + .25, y = ky - .2, label = "GPL6244", size = 4.8 / .pt) +
  annotate("text", x = kx - .58, y = ky, label = "Each tile:", hjust = 1, size = 6.2 / .pt, fontface = "bold") +
  scale_fill_gradient2(low = "#24588D", mid = "white", high = "#B45432", midpoint = 0, limits = c(-.8, .8),
                       oob = scales::squish, na.value = "grey90", name = "Standardized beta",
                       guide = guide_colorbar(direction = "horizontal", title.position = "top",
                                              barwidth = unit(90, "pt"), barheight = unit(6, "pt"))) +
  scale_x_continuous(breaks = xpos, labels = rep(c("TH1", "TH17"), 2), expand = expansion(add = c(.08, .08))) +
  scale_y_continuous(breaks = yy, labels = unname(LAB[names(yy)]), expand = expansion(add = c(.15, .2))) +
  coord_cartesian(xlim = c(.5, max(xpos) + .5), ylim = c(min(yy) - .5, 1.25), clip = "off") +
  labs(title = "A  GI-associated blood signatures versus TH1 and TH17 transcription", x = NULL, y = NULL) +
  theme_minimal(base_size = 7) +
  theme(panel.grid = element_blank(), axis.text.x = element_text(size = 6.8, face = "bold", colour = "grey10"),
        axis.text.y = element_text(size = 6.6, colour = "grey10"), plot.title = element_text(face = "bold", size = 8.5),
        legend.position = "bottom", legend.title = element_text(size = 6.6, face = "bold"), legend.text = element_text(size = 6.3),
        plot.margin = margin(4, 4, 2, 4))

## ---------------- Panel B figure -----------------------------------------------------------------------
if (!is.null(Bt) && nrow(Bt)) {
  Bt$Pair <- paste0(LAB[Bt$Predictor], " → ", LAB[Bt$Outcome], "\n(", gsub("\n", "", GROUPS[Bt$Group]), ")")
  Bt$Pair <- factor(Bt$Pair, levels = rev(unique(Bt$Pair)))
  Bt$Model <- factor(Bt$Model, levels = c("Composition-adjusted", "+ other CD4 program", "+ immune-state axis"))
  pB <- ggplot(Bt, aes(Beta, Pair, colour = Model, group = Model)) +
    geom_vline(xintercept = 0, colour = "grey60", linewidth = .3) +
    geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0, linewidth = .5, position = position_dodge(width = .65)) +
    geom_point(size = 1.8, position = position_dodge(width = .65)) +
    facet_wrap(~ Platform, ncol = 1) +
    scale_colour_manual(values = c(`Composition-adjusted` = "black", `+ other CD4 program` = "#3C7A4A",
                                   `+ immune-state axis` = "#B45432"), name = NULL, drop = FALSE) +
    guides(colour = guide_legend(ncol = 1)) +
    labs(title = "B  Replicated associations\n    under additional adjustment", subtitle = "Standardized beta, HC3 95% CI",
         x = "Standardized beta", y = NULL) +
    theme_minimal(base_size = 7) +
    theme(panel.grid.minor = element_blank(), panel.border = element_rect(fill = NA, colour = "grey85", linewidth = .3),
          strip.text = element_text(face = "bold", size = 7), plot.title = element_text(face = "bold", size = 8.5),
          plot.subtitle = element_text(size = 6.4, colour = "grey30"), axis.text = element_text(size = 6.4),
          axis.text.y = element_text(lineheight = .9), legend.position = "bottom", legend.text = element_text(size = 6.4),
          plot.margin = margin(4, 4, 2, 6))
  fig <- (pA | pB) + plot_layout(widths = c(1.45, 1))
} else { message("No replicated pair: Panel B omitted"); fig <- pA }
nP <- sapply(poleN, function(t) t[["TH1-like"]]); nE <- sapply(poleN, function(t) t[["TH2/TH17"]])
fig <- fig + plot_annotation(
  caption = paste0(
    "ASD children, GSE18123: all n = ", nrow(dat$GPL570), " / ", nrow(dat$GPL6244), "; TH1/Tfh/FOXP3⁺ Treg/Tr1-like pole n = ",
    nP[["GPL570"]], " / ", nP[["GPL6244"]], " (GPL570 / GPL6244); TH2/TH17 pole (n = ", nE[["GPL570"]], " / ", nE[["GPL6244"]],
    ") too small for adjusted models.\nEach tile: upper-left triangle = GPL570, lower-right triangle = GPL6244. ",
    "All models adjusted for 7 marker cell scores (T, B, NK, monocytes, neutrophils, platelets, erythroid).\n",
    "* BH q < 0.05 (all Panel A tests); black outline = q < 0.05 on both platforms with the same sign. ",
    "Removed from GI signatures (shared with CD4 programs or cell markers): ", paste(sort(intersect(unlist(GI), REMOVE)), collapse = ", "), ".\n",
    "Whole-blood RNA proxies; epithelial genes are barely expressed in blood. Not measurements of the gut barrier, LPS, IgA or dysbiosis; not causal."),
  theme = theme(plot.caption = element_text(hjust = 0, size = 6.2, colour = "grey30", lineheight = 1.1)))
H <- max(11, 5 + .55 * length(yy) + .45 * length(BLOCKS) + if (!is.null(Bt)) .9 * nrow(rp) else 0)
base <- file.path(OUT, paste0("FigureS_GI_TH1_TH17_", TAG))
ggsave(paste0(base, ".pdf"), fig, width = 18, height = H, units = "cm", device = if (capabilities("cairo")) cairo_pdf else "pdf")
ggsave(paste0(base, ".png"), fig, width = 18, height = H, units = "cm", dpi = 600, bg = "white")
ggsave(paste0(base, ".tiff"), fig, width = 18, height = H, units = "cm", dpi = 600, bg = "white", compression = "lzw")
cat("Written to", OUT, "\n"); print(w[, c("Group", "Predictor", "Outcome", "Status")], row.names = FALSE)
