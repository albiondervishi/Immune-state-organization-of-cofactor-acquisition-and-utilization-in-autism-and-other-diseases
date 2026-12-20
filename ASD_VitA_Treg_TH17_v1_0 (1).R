#!/usr/bin/env Rscript
# =============================================================================
# ASD_VitA_Treg_TH17_v1_0.R
# Vitamin A architecture layers versus FOXP3+ Treg, TH17 and the Treg - TH17 balance in ASD blood
# (A. Dervishi; retinoic-acid differentiation chain: RA promotes FOXP3+ Treg and restrains TH17)
#
# Design (same as Figure S5 / RA-GALT v3): ASD children, GPL570 and GPL6244 separately; vitamin A layers from v5
#   workbooks; CUSG = (CAS + CPS)/2 - CUS. FOXP3+ Treg and TH17 recomputed from expression with the manuscript gene
#   lists after removing any gene that belongs to a vitamin A layer (v5 Gene_Disease_vs_Control) or to the cell markers;
#   balance = Treg - TH17 (z). 7-cell composition adjustment; OLS standardized beta, HC3; BH over all Panel A tests.
#   Panel B: replicated pairs + immune-state axis, + vitamin D CAS (vitamin D also promotes Treg).
# Expected under the RA differentiation model: utilization / signalling layers positive with Treg and with the balance,
#   negative with TH17. Whole-blood transcription: not RA concentration, not differentiation, not causal.
# OUTPUT: COF_ROOT/ASD_VitA_Treg_TH17_v1_0/ (xlsx, pdf, png, tiff)
# =============================================================================
suppressPackageStartupMessages({ library(readxl); library(ggplot2); library(patchwork); library(writexl)
  library(sandwich); library(lmtest) })

data_dir <- Sys.getenv("COF_ROOT", path.expand("~/Desktop/TAO/Cofactors/Chat GPT Cofactors /Data_Excel_v5"))
OUT <- file.path(data_dir, "ASD_VitA_Treg_TH17_v1_0"); TAG <- "v1_0"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
PLAT <- c(GPL570 = "GSE18123_GPL570", GPL6244 = "GSE18123_GPL6244")
find_file <- function(fn) { p <- file.path(data_dir, fn); if (file.exists(p)) return(p)
  h <- list.files(data_dir, pattern = paste0("^", gsub(".", "\\.", fn, fixed = TRUE), "$"), recursive = TRUE, full.names = TRUE)
  if (length(h)) h[1] else NA_character_ }

## ---------------- definitions (manuscript CD4 gene lists, explicit) -------------------------------------
SIGS <- list(
  FOXP3_Treg = c("FOXP3", "IL2RA", "IL10", "CTLA4", "TGFB1", "IKZF2"),
  TH17       = c("RORC", "CCR6", "IL23R", "STAT3", "IL17A", "IL17F", "IL22", "IL6R"))
CELLS <- list(T = c("CD3E", "CD3D", "CD3G", "CD2"), B = c("CD19", "MS4A1", "CD79A", "CD79B"), NK = c("NKG7", "GNLY", "KLRD1", "PRF1"),
              Mono = c("CD14", "LYZ", "CSF1R", "FCN1"), Neut = c("FCGR3B", "CSF3R", "CXCR2", "FPR1"),
              Platelet = c("ITGA2B", "GP9", "GP1BB", "TUBB1"), Erythroid = c("ALAS2", "CA1", "SLC4A1", "AHSP"))
LAYERS <- c("A_CAS", "A_CPS", "A_CUS", "A_CRS", "A_CUSG")
BLOCKS <- list("CD4 programs" = c("FOXP3_Treg", "TH17"), "Balance" = "BALANCE")
LAB <- c(A_CAS = "Acquisition\n(CAS)", A_CPS = "Processing\n(CPS)", A_CUS = "Utilization\n(CUS)",
         A_CRS = "Recycling /\nexport (CRS)", A_CUSG = "Utilization\u2013supply\ngap (CUSG)",
         FOXP3_Treg = "FOXP3\u207a Treg", TH17 = "TH17", BALANCE = "Treg \u2212 TH17 balance")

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

## ---------------- build per platform ------------------------------------------------------------------
dat <- list(); overlap <- list()
for (p in names(PLAT)) {
  ef <- find_file(paste0("Expr_", PLAT[[p]], ".rds")); wf <- find_file(paste0("Cofactor_Architecture_", PLAT[[p]], "_v5_0.xlsx"))
  if (is.na(ef) || is.na(wf)) stop("Missing expression or v5 workbook for ", p)
  E <- as.matrix(readRDS(ef)); storage.mode(E) <- "double"
  S <- as.data.frame(read_excel(wf, sheet = "Sample_Cofactor_Scores")); gcol <- if ("Group2" %in% names(S)) "Group2" else "Group"
  S <- S[S$Sample %in% colnames(E), ]; E <- E[, S$Sample, drop = FALSE]; ctrl <- S[[gcol]] == "Control"
  need <- c(paste0("Vitamin A_", c("CAS", "CPS", "CUS", "CRS")), "Vitamin D_CAS"); nm <- setdiff(need, names(S))
  if (length(nm)) stop(p, ": workbook lacks ", paste(nm, collapse = ", "))
  G <- as.data.frame(read_excel(wf, sheet = "Gene_Disease_vs_Control"))
  if (!all(c("GeneSymbol", "Layers") %in% names(G))) stop(p, ": Gene_Disease_vs_Control lacks GeneSymbol / Layers")
  lay <- do.call(rbind, lapply(seq_len(nrow(G)), function(i) { L <- trimws(strsplit(as.character(G$Layers[i]), ";")[[1]])
    L <- L[grepl("^Vitamin A:", L)]; if (!length(L)) return(NULL)
    data.frame(Gene = toupper(G$GeneSymbol[i]), Layer = sub("^Vitamin A:", "", L)) }))
  REMOVE <- unique(c(lay$Gene, unlist(CELLS)))
  clean <- lapply(SIGS, setdiff, y = REMOVE)
  overlap[[p]] <- do.call(rbind, lapply(names(SIGS), function(s) data.frame(Platform = p, Program = s,
    Genes = paste(SIGS[[s]], collapse = ", "), Removed = paste(intersect(SIGS[[s]], REMOVE), collapse = ", "),
    Used = paste(intersect(clean[[s]], rownames(E)), collapse = ", "))))
  d <- data.frame(Sample = S$Sample, ASD = !ctrl)
  for (s in names(SIGS)) d[[s]] <- sig_score(E, clean[[s]], ctrl)
  for (s in names(CELLS)) d[[paste0("cell_", s)]] <- sig_score(E, CELLS[[s]], ctrl)
  d$A_CAS <- as.numeric(S[["Vitamin A_CAS"]]); d$A_CPS <- as.numeric(S[["Vitamin A_CPS"]])
  d$A_CUS <- as.numeric(S[["Vitamin A_CUS"]]); d$A_CRS <- as.numeric(S[["Vitamin A_CRS"]])
  d$A_CUSG <- (d$A_CAS + d$A_CPS) / 2 - d$A_CUS
  d$D_CAS <- as.numeric(S[["Vitamin D_CAS"]])
  d$Immune_axis <- if (!is.null(axis_tab)) axis_tab$Immune_axis[match(d$Sample, axis_tab$Sample)] else NA_real_
  d <- d[d$ASD, ]
  for (k in setdiff(names(d), c("Sample", "ASD"))) d[[k]] <- zz(d[[k]])
  d$BALANCE <- zz(d$FOXP3_Treg - d$TH17)
  d$Platform <- p; dat[[p]] <- d
}
CELLV <- paste0("cell_", names(CELLS))
OUTC <- unlist(BLOCKS, use.names = FALSE)
removed_txt <- paste(sort(unique(unlist(lapply(overlap, function(o) unlist(strsplit(o$Removed, ", ")))))), collapse = ", ")

## ---------------- Panel A ------------------------------------------------------------------------------
A <- do.call(rbind, lapply(names(dat), function(p) do.call(rbind, lapply(LAYERS, function(x) do.call(rbind, lapply(OUTC, function(y) {
  r <- fit_one(dat[[p]], x, y, CELLV)
  if (is.null(r)) r <- data.frame(n = NA, Beta = NA, SE_HC3 = NA, CI_low = NA, CI_high = NA, p = NA)
  cbind(Platform = p, Layer = x, Outcome = y, r) }))))))
A$q_BH <- NA_real_; ok <- is.finite(A$p); A$q_BH[ok] <- p.adjust(A$p[ok], "BH")
w <- reshape(A[, c("Layer", "Outcome", "Platform", "Beta", "q_BH")], idvar = c("Layer", "Outcome"), timevar = "Platform", direction = "wide")
s1 <- w$q_BH.GPL570 < .05; s2 <- w$q_BH.GPL6244 < .05; same <- sign(w$Beta.GPL570) == sign(w$Beta.GPL6244)
w$Status <- ifelse(is.na(s1) | is.na(s2), "Not estimable",
            ifelse(s1 & s2 & same, "Replicated", ifelse(s1 & s2, "Opposite sign",
            ifelse((s1 | s2) & same, "One platform, same direction", ifelse(s1 | s2, "One platform, opposite direction", "Not significant")))))

## ---------------- Panel B ------------------------------------------------------------------------------
MODELS <- list(`Composition-adjusted` = character(0), `+ immune-state axis` = "Immune_axis", `+ vitamin D CAS` = "D_CAS")
if (is.null(axis_tab)) MODELS[["+ immune-state axis"]] <- NULL
rp <- w[w$Status == "Replicated", c("Layer", "Outcome")]
Bt <- if (nrow(rp)) do.call(rbind, lapply(names(dat), function(p) do.call(rbind, lapply(seq_len(nrow(rp)), function(i) {
  x <- rp$Layer[i]; y <- rp$Outcome[i]
  do.call(rbind, lapply(names(MODELS), function(mn) { r <- fit_one(dat[[p]], x, y, c(CELLV, MODELS[[mn]]))
    if (is.null(r)) return(NULL); cbind(Platform = p, Layer = x, Outcome = y, Model = mn, r) })) })))) else NULL

## ---------------- tables -------------------------------------------------------------------------------
readme <- data.frame(Item = c("Design", "Programs", "Overlap rule", "Adjustment", "Statistics", "Replication", "Panel B",
                              "Immune-state axis", "Expectation", "Caveat"),
  Detail = c("ASD children; GPL570 and GPL6244 separately; vitamin A layers from v5 workbooks",
             "FOXP3+ Treg and TH17 from expression (manuscript gene lists), control-referenced z; balance = Treg - TH17",
             "Genes in any vitamin A layer (v5 Gene_Disease_vs_Control) or cell marker list removed from the programs",
             "7 marker cell scores (T, B, NK, Mono, Neut, Platelet, Erythroid), as Figures S4/S5",
             "OLS standardized beta, HC3 robust SE; BH over all Panel A tests", "q < 0.05 on both platforms, same sign",
             "Replicated pairs + immune-state axis, + vitamin D CAS", paste("Source:", axis_src),
             "RA model: vitamin A signalling layers positive with Treg and balance, negative with TH17",
             "Whole-blood transcription; not RA concentration, not differentiation, not causal"))
write_xlsx(list(README = readme, Program_genes = do.call(rbind, overlap), PanelA = A, Replication = w,
                PanelB = if (is.null(Bt)) data.frame() else Bt,
                Samples = do.call(rbind, dat)), file.path(OUT, paste0("VitA_Treg_TH17_", TAG, ".xlsx")))

## ---------------- Panel A figure (split tiles; outcomes as rows) ----------------------------------------
fmt <- function(x) { s <- sprintf("%.2f", round(x, 2)); s[s == "-0.00"] <- "0.00"; sub("^-", "−", s) }
yy <- c(); hdr <- data.frame(Block = character(0), y = numeric(0)); cur <- 0
for (k in names(BLOCKS)) { cur <- cur + 1.05; hdr <- rbind(hdr, data.frame(Block = k, y = -cur + .1))
  for (o in BLOCKS[[k]]) { cur <- cur + 1; yy[o] <- -cur } }
xpos <- setNames(seq_along(LAYERS), LAYERS)
A$x <- xpos[A$Layer]; A$y <- yy[A$Outcome]; A$id <- paste(A$Platform, A$Layer, A$Outcome)
hw <- .48; hh <- .46
tri <- do.call(rbind, lapply(seq_len(nrow(A)), function(i) { x <- A$x[i]; y <- A$y[i]
  if (A$Platform[i] == "GPL570") data.frame(id = A$id[i], px = c(x - hw, x - hw, x + hw), py = c(y - hh, y + hh, y + hh))
  else data.frame(id = A$id[i], px = c(x - hw, x + hw, x + hw), py = c(y - hh, y - hh, y + hh)) }))
tri$Beta <- A$Beta[match(tri$id, A$id)]
A$tx <- A$x + ifelse(A$Platform == "GPL570", -.24, .24); A$ty <- A$y + ifelse(A$Platform == "GPL570", .17, -.17)
A$lab <- ifelse(is.finite(A$Beta), paste0(fmt(A$Beta), ifelse(is.finite(A$q_BH) & A$q_BH < .05, "*", "")), "n.e.")
rep_tiles <- w[w$Status == "Replicated", c("Layer", "Outcome")]
rep_tiles$x <- xpos[rep_tiles$Layer]; rep_tiles$y <- yy[rep_tiles$Outcome]
kx <- max(xpos); ky <- hdr$y[1]
key <- rbind(data.frame(g = "a", px = c(kx - hw, kx - hw, kx + hw), py = c(ky - hh, ky + hh, ky + hh)),
             data.frame(g = "b", px = c(kx - hw, kx + hw, kx + hw), py = c(ky - hh, ky - hh, ky + hh)))
pA <- ggplot() +
  geom_polygon(data = tri, aes(px, py, group = id, fill = Beta), colour = "white", linewidth = .4) +
  geom_text(data = A, aes(tx, ty, label = lab), size = 6 / .pt) +
  geom_tile(data = rep_tiles, aes(x, y), width = 2 * hw + .02, height = 2 * hh + .02, fill = NA, colour = "black", linewidth = .65) +
  geom_text(data = hdr, aes(x = .5, y = y, label = Block), hjust = 0, size = 6.8 / .pt, fontface = "bold") +
  geom_polygon(data = key, aes(px, py, group = g), fill = c(rep("grey78", 3), rep("grey92", 3)), colour = "white") +
  annotate("text", x = kx - .26, y = ky + .2, label = "GPL570", size = 4.8 / .pt) +
  annotate("text", x = kx + .25, y = ky - .2, label = "GPL6244", size = 4.8 / .pt) +
  annotate("text", x = kx - .58, y = ky, label = "Each tile:", hjust = 1, size = 6.2 / .pt, fontface = "bold") +
  scale_fill_gradient2(low = "#24588D", mid = "white", high = "#B45432", midpoint = 0, limits = c(-.8, .8),
                       oob = scales::squish, na.value = "grey90", name = "Standardized beta",
                       guide = guide_colorbar(direction = "horizontal", title.position = "top",
                                              barwidth = unit(90, "pt"), barheight = unit(6, "pt"))) +
  scale_x_continuous(breaks = xpos, labels = unname(LAB[LAYERS]), position = "top", expand = expansion(add = c(.08, .08))) +
  scale_y_continuous(breaks = yy, labels = unname(LAB[names(yy)]), expand = expansion(add = c(.15, .15))) +
  coord_cartesian(xlim = c(.5, max(xpos) + .5), clip = "off") +
  labs(title = "A  Vitamin A layers versus FOXP3\u207a Treg, TH17 and their balance", x = NULL, y = NULL) +
  theme_minimal(base_size = 7) +
  theme(panel.grid = element_blank(), axis.text.x.top = element_text(size = 6.4, face = "bold", colour = "grey10", lineheight = .9),
        axis.text.y = element_text(size = 6.6, colour = "grey10"), plot.title = element_text(face = "bold", size = 8.5),
        legend.position = "bottom", legend.title = element_text(size = 6.6, face = "bold"), legend.text = element_text(size = 6.3),
        plot.margin = margin(4, 4, 2, 4))

## ---------------- Panel B figure -----------------------------------------------------------------------
if (!is.null(Bt) && nrow(Bt)) {
  Bt$Pair <- paste0("Vitamin A ", gsub("\n", " ", LAB[Bt$Layer]), "\n→ ", LAB[Bt$Outcome])
  Bt$Pair <- factor(Bt$Pair, levels = rev(unique(Bt$Pair))); Bt$Model <- factor(Bt$Model, levels = names(MODELS))
  pB <- ggplot(Bt, aes(Beta, Pair, colour = Model, group = Model)) +
    geom_vline(xintercept = 0, colour = "grey60", linewidth = .3) +
    geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0, linewidth = .5, position = position_dodge(width = .7)) +
    geom_point(size = 1.7, position = position_dodge(width = .7)) +
    facet_wrap(~ Platform, ncol = 1) +
    scale_colour_manual(values = c(`Composition-adjusted` = "black", `+ immune-state axis` = "#B45432",
                                   `+ vitamin D CAS` = "#3C7A4A"), name = NULL) +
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
fig <- fig + plot_annotation(
  caption = paste0(
    "ASD children, GSE18123 (n = ", nrow(dat$GPL570), " GPL570, n = ", nrow(dat$GPL6244), " GPL6244). ",
    "Each tile: upper-left triangle = GPL570, lower-right triangle = GPL6244.\n",
    "All models adjusted for 7 marker cell scores (T, B, NK, monocytes, neutrophils, platelets, erythroid). * BH q < 0.05 (all Panel A tests).\n",
    "Black outline = q < 0.05 on both platforms with the same sign. FOXP3\u207a Treg and TH17 scored from the manuscript gene lists",
    if (nzchar(removed_txt)) paste0(" without genes shared with the vitamin A layers or cell markers (", removed_txt, ")") else "", ".\n",
    "Balance = Treg \u2212 TH17. CUSG = (CAS + CPS)/2 \u2212 CUS. Whole-blood transcription; not RA concentration, T-cell differentiation or causal effects."),
  theme = theme(plot.caption = element_text(hjust = 0, size = 6.2, colour = "grey30", lineheight = 1.1)))
H <- max(11, 4 + .55 * length(yy) + .45 * length(BLOCKS) + if (!is.null(Bt)) .9 * length(unique(paste(Bt$Layer, Bt$Outcome))) else 0)
base <- file.path(OUT, paste0("FigureS_VitA_Treg_TH17_", TAG))
ggsave(paste0(base, ".pdf"), fig, width = 18, height = H, units = "cm", device = if (capabilities("cairo")) cairo_pdf else "pdf")
ggsave(paste0(base, ".png"), fig, width = 18, height = H, units = "cm", dpi = 600, bg = "white")
ggsave(paste0(base, ".tiff"), fig, width = 18, height = H, units = "cm", dpi = 600, bg = "white", compression = "lzw")
cat("Written to", OUT, "\n"); print(do.call(rbind, overlap)[, c("Platform", "Program", "Removed", "Used")], row.names = FALSE)
print(w[, c("Layer", "Outcome", "Status")], row.names = FALSE)
