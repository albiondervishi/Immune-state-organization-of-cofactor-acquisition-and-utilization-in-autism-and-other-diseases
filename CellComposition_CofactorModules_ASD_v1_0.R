#!/usr/bin/env Rscript
# =====================================================================================================
# CellComposition_CofactorModules_ASD_v1_0.R
# Supplementary figure: how strongly do the cofactor-acquisition scores and the metabolic modules track
# blood cell composition in ASD (GSE18123, GPL570 + GPL6244)?  Justifies the 7-cell composition
# adjustment used in ASD_TH17_Energy_mTOR_Glycolysis_v1.R and Figure_Main_TH17_Metabolic_v7.R.
#
# Rows (all UNADJUSTED, control-referenced z, as in v1 before composition removal):
#   Cofactor acquisition : Mito-cofactor CAS (mean of B2, B3/NAD, B5/CoA, B9, B12 CAS), Vitamin A CAS, Vitamin D CAS
#   Metabolic modules    : mTOR, Glycolysis, HIF1A, Lipid synthesis, Glutaminolysis, Proliferation,
#                          OXPHOS, Ribosome biogenesis, HUSH, SAM cycle   (gene lists identical to v1)
#   CD4 polarization     : AIPA-H (locked formula from the six CD4 programs, same genes as v1)
# Columns: the SAME 7 marker cell scores that v1 regresses out (T, B, NK, Mono, Neut, Platelet, Erythroid)
#   cells : Spearman rho (ASD children), * = BH q < 0.05 within platform
#   R2 comp     = share of the score's variance explained by the 7 cell scores (lm, ASD children)
#   r adj-raw   = Pearson r between the v1-style composition-adjusted score and the raw score
#                 (how much of the score is kept after adjustment)
# Controls are written to the workbook (same statistics) as reference; the figure shows ASD.
#
# INPUT (data_dir): Expr_GSE18123_<platform>.rds (symbols x GSM);
#                   Cofactor_Architecture_GSE18123_<platform>_v5_0.xlsx, sheet Sample_Cofactor_Scores
# OUTPUT: data_dir/CellComposition_CofactorModules_v1_0/ (xlsx, pdf, png, tiff)
# Exploratory; marker scores are relative proxies, not measured cell counts.
# =====================================================================================================
suppressPackageStartupMessages({ library(readxl); library(ggplot2); library(openxlsx) })

data_dir <- Sys.getenv("CAS_DATA_DIR", unset = path.expand("~/Desktop/TAO/Cofactors/Chat GPT Cofactors /Data_Excel_v5"))
out_dir  <- file.path(data_dir, "CellComposition_CofactorModules_v1_0"); TAG <- "v1_0"
files <- list(GPL570  = list(expr = "Expr_GSE18123_GPL570.rds",  wb = "Cofactor_Architecture_GSE18123_GPL570_v5_0.xlsx"),
              GPL6244 = list(expr = "Expr_GSE18123_GPL6244.rds", wb = "Cofactor_Architecture_GSE18123_GPL6244_v5_0.xlsx"))
find_file <- function(fn) { p <- file.path(data_dir, fn); if (file.exists(p)) return(p)
  h <- list.files(data_dir, pattern = paste0("^", gsub(".", "\\.", fn, fixed = TRUE), "$"), recursive = TRUE, full.names = TRUE)
  if (length(h)) h[1] else NA_character_ }
paths <- lapply(files, function(f) sapply(f, find_file))
miss <- unlist(lapply(names(paths), function(p) files[[p]][is.na(paths[[p]])]))
if (length(miss)) stop("Not found under data_dir:\n  ", paste(miss, collapse = "\n  "), call. = FALSE)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

## ---------------- definitions (copied from ASD_TH17_Energy_mTOR_Glycolysis_v1.R) --------------------
CD4 <- list(
  TH1        = c("TBX21","IFNG","TNF","STAT1","STAT4","IL12RB1","IL12RB2"),
  TH2        = c("IL4","IL5","IL13","GATA3","STAT6","IL13RA1","CCL17","CCL22","IL4R"),
  TH17       = c("RORC","CCR6","IL23R","STAT3","IL17A","IL17F","IL22","IL6R"),
  Tfh        = c("BCL6","IL21","CXCR5","PDCD1","ICOS"),
  FOXP3_Treg = c("FOXP3","IL2RA","IL10","CTLA4","TGFB1","IKZF2"),
  Tr1_like   = c("IL10","MAF","PRDM1","LAG3","AHR","PDCD1","HAVCR2","CTLA4"))
MODULES <- list(
  mTOR                = c("MTOR","RPTOR","MLST8","RPS6KB1","EIF4EBP1","AKT1S1"),
  Glycolysis          = c("SLC2A1","SLC2A3","HK2","GPI","PFKP","PFKFB3","ALDOA","TPI1","GAPDH","PGK1","PGAM1","ENO1","PKM","LDHA"),
  HIF1A_axis          = c("HIF1A","ARNT","PDK1","BNIP3","P4HA1","ANKRD37"),
  Lipid_synthesis     = c("ACACA","FASN","SCD","SREBF1","ACLY","ELOVL6"),
  Glutaminolysis      = c("GLS","SLC1A5","SLC38A2","GLUD1","GOT2"),
  Proliferation       = c("MKI67","TOP2A","CCNB1","CDK1","PCNA","MCM2","CCNA2","AURKB"),
  OXPHOS              = c("NDUFA4","NDUFB8","SDHB","UQCRC1","COX5A","ATP5F1A","ATP5A1"),
  Ribosome_biogenesis = c("NOP56","NOP58","FBL","RRS1","POLR1A","NCL"),
  HUSH                = c("TASOR","FAM208A","MPHOSPH8","PPHLN1","MORC2","SETDB1","TRIM28"),
  SAM_cycle           = c("MAT2A","MAT2B","AHCY","AHCYL1","MTR","MTRR"))
CELLS <- list(T = c("CD3E","CD3D","CD3G","CD2"), B = c("CD19","MS4A1","CD79A","CD79B"), NK = c("NKG7","GNLY","KLRD1","PRF1"),
              Mono = c("CD14","LYZ","CSF1R","FCN1"), Neut = c("FCGR3B","CSF3R","CXCR2","FPR1"),
              Platelet = c("ITGA2B","GP9","GP1BB","TUBB1"), Erythroid = c("ALAS2","CA1","SLC4A1","AHSP"))
CELL_LAB <- c(T = "T cells", B = "B cells", NK = "NK cells", Mono = "Monocytes", Neut = "Neutrophils",
              Platelet = "Platelets", Erythroid = "Erythroid")
# cofactor acquisition (workbook layer scores, v5)
MITO5 <- c("Vitamin B2 (Riboflavin)", "Vitamin B3 / NAD", "Vitamin B5 / CoA", "Vitamin B9 (Folate)", "Vitamin B12")
CAS_SYS <- list(MitoCAS = MITO5, A_CAS = "Vitamin A", D_CAS = "Vitamin D")

ROWS <- c(MitoCAS = "Mito-cofactor CAS", A_CAS = "Vitamin A CAS", D_CAS = "Vitamin D CAS",
          mTOR = "mTOR", Glycolysis = "Glycolysis", HIF1A_axis = "HIF1A", Lipid_synthesis = "Lipid synthesis",
          Glutaminolysis = "Glutaminolysis", Proliferation = "Proliferation", OXPHOS = "OXPHOS",
          Ribosome_biogenesis = "Ribosome biogenesis", HUSH = "HUSH", SAM_cycle = "SAM cycle", AIPA_H = "AIPA-H")
BLOCK <- c(rep("Cofactor\nacquisition", 3), rep("Metabolic modules", 10), "CD4")

## ---------------- helpers (as v1) ------------------------------------------------------------------
cz <- function(v, ctrl) (v - mean(v[ctrl])) / sd(v[ctrl])
gene_score <- function(E, g, ctrl) { g <- intersect(g, rownames(E)); if (!length(g)) return(rep(NA, ncol(E)))
  colMeans(t(apply(E[g, , drop = FALSE], 1, cz, ctrl = ctrl)), na.rm = TRUE) }
resid_comp <- function(Y, C, ctrl) { X <- cbind(1, as.numeric(!ctrl), C); b <- qr.solve(X, Y); Y - C %*% b[-(1:2), , drop = FALSE] }

## ---------------- build per platform ---------------------------------------------------------------
cov_rows <- list()
build <- function(p) {
  E <- as.matrix(readRDS(paths[[p]][["expr"]]))
  S <- as.data.frame(read_excel(paths[[p]][["wb"]], sheet = "Sample_Cofactor_Scores"))
  gcol <- if ("Group2" %in% names(S)) "Group2" else "Group"
  S <- S[S$Sample %in% colnames(E), ]; E <- E[, S$Sample]; ctrl <- S[[gcol]] == "Control"
  for (lst in list(CD4 = CD4, Module = MODULES, Cell = CELLS)) for (n in names(lst))
    cov_rows[[length(cov_rows) + 1]] <<- data.frame(Platform = p, Feature = n, n_defined = length(lst[[n]]),
      n_used = length(intersect(lst[[n]], rownames(E))), Genes_missing = paste(setdiff(lst[[n]], rownames(E)), collapse = ", "))
  need <- unique(paste0(unlist(CAS_SYS), "_CAS")); nm <- setdiff(need, names(S))
  if (length(nm)) stop(p, ": workbook lacks columns ", paste(nm, collapse = ", "))
  cas  <- sapply(CAS_SYS, function(sys) rowMeans(sapply(sys, function(s) cz(as.numeric(S[[paste0(s, "_CAS")]]), ctrl)), na.rm = TRUE))
  cd4  <- sapply(CD4, function(g) gene_score(E, g, ctrl))
  mods <- sapply(MODULES, function(g) gene_score(E, g, ctrl))
  C    <- sapply(CELLS, function(g) gene_score(E, g, ctrl))
  aipa <- function(M) rowMeans(M[, c("TH1","Tfh","FOXP3_Treg","Tr1_like")]) - rowMeans(M[, c("TH2","TH17")])
  RAW <- cbind(cas, mods, AIPA_H = cz(aipa(cd4), ctrl))
  # v1-style adjusted version (cells regressed out in all children, diagnosis term kept, re-referenced)
  ADJ0 <- apply(resid_comp(cbind(cas, mods, cd4), C, ctrl), 2, cz, ctrl = ctrl)
  ADJ <- cbind(ADJ0[, c(names(CAS_SYS), names(MODULES))], AIPA_H = cz(aipa(ADJ0), ctrl))
  if (any(!is.finite(cbind(RAW, C)))) stop(p, ": nonfinite feature (missing genes or workbook columns)")
  list(raw = data.frame(RAW, check.names = FALSE), adj = data.frame(ADJ, check.names = FALSE),
       C = data.frame(C), Group = ifelse(ctrl, "Control", "ASD"), Sample = S$Sample)
}
B <- setNames(lapply(names(files), build), names(files))

## ---------------- statistics ----------------------------------------------------------------------
stats <- do.call(rbind, lapply(names(B), function(p) do.call(rbind, lapply(c("ASD", "Control"), function(g) {
  b <- B[[p]]; k <- b$Group == g
  sp <- do.call(rbind, lapply(names(ROWS), function(v) do.call(rbind, lapply(names(CELLS), function(cc) {
    ct <- suppressWarnings(cor.test(b$raw[k, v], b$C[k, cc], method = "spearman", exact = FALSE))
    data.frame(Platform = p, Group = g, Score = v, Cell = cc, rho = unname(ct$estimate), p = ct$p.value, n = sum(k)) }))))
  sp$q <- p.adjust(sp$p, "BH")
  r2 <- do.call(rbind, lapply(names(ROWS), function(v) {
    m <- lm(b$raw[k, v] ~ as.matrix(b$C[k, ]))
    data.frame(Platform = p, Group = g, Score = v, R2_composition = summary(m)$r.squared,
               adjR2_composition = summary(m)$adj.r.squared, r_adj_vs_raw = cor(b$adj[k, v], b$raw[k, v])) }))
  list(sp = sp, r2 = r2) }))))
SP <- do.call(rbind, stats[, "sp"]); R2 <- do.call(rbind, stats[, "r2"])

samples <- do.call(rbind, lapply(names(B), function(p) { b <- B[[p]]
  data.frame(Platform = p, Sample = b$Sample, Group = b$Group, setNames(b$raw, paste0(names(b$raw), "_raw")),
             setNames(b$adj, paste0(names(b$adj), "_adj")), setNames(b$C, paste0("cell_", names(b$C))), check.names = FALSE) }))
readme <- data.frame(Item = c("Purpose", "Scores", "Cells", "Spearman", "R2 composition", "r adj-raw", "Caveat"),
  Detail = c("Show how much each score tracks blood composition; justifies the 7-cell adjustment of the v1 energy analysis",
             "Unadjusted, control-referenced z. Mito-CAS = mean of B2/B3/B5/B9/B12 CAS z; A/D CAS from v5 workbook; modules and AIPA-H from explicit v1 gene lists",
             "Same 7 marker scores as v1: T, B, NK, Mono, Neut, Platelet, Erythroid",
             "Per platform and group; BH q over all score x cell pairs within platform and group",
             "lm(score ~ 7 cell scores) within platform and group",
             "Pearson r between v1-style composition-adjusted score and raw score",
             "Marker scores are relative proxies, not cell counts; cross-sectional"))
wb <- createWorkbook()
for (nm in names(L <- list(README = readme, Spearman = SP, R2_and_retention = R2, Gene_coverage = do.call(rbind, cov_rows),
                           Samples = samples))) { addWorksheet(wb, nm); writeData(wb, nm, L[[nm]]) }
saveWorkbook(wb, file.path(out_dir, paste0("CellComposition_CofactorModules_", TAG, ".xlsx")), overwrite = TRUE)

## ---------------- figure (ASD children) ------------------------------------------------------------
fmt <- function(x) { s <- sprintf("%.2f", round(x, 2)); s[s == "-0.00"] <- "0.00"; sub("^-", "−", s) }
lev_x <- c(unname(CELL_LAB), "R² comp", "r adj–raw")
blk <- setNames(factor(BLOCK, levels = unique(BLOCK)), names(ROWS))
f <- SP[SP$Group == "ASD", ]
f$X <- factor(CELL_LAB[f$Cell], levels = lev_x); f$Y <- factor(ROWS[f$Score], levels = rev(ROWS))
f$Block <- blk[f$Score]; f$lab <- paste0(fmt(f$rho), ifelse(f$q < .05, "*", ""))
r <- R2[R2$Group == "ASD", ]
num <- rbind(data.frame(Platform = r$Platform, Score = r$Score, X = "R² comp", lab = fmt(r$R2_composition)),
             data.frame(Platform = r$Platform, Score = r$Score, X = "r adj–raw", lab = fmt(r$r_adj_vs_raw)))
num$X <- factor(num$X, levels = lev_x); num$Y <- factor(ROWS[num$Score], levels = rev(ROWS)); num$Block <- blk[num$Score]
nlab <- unique(f[, c("Platform", "n")])
f$Platform <- factor(paste0("ASD (", f$Platform, ")"), levels = paste0("ASD (", names(files), ")"))
num$Platform <- factor(paste0("ASD (", num$Platform, ")"), levels = levels(f$Platform))

p <- ggplot(f, aes(X, Y)) +
  geom_tile(aes(fill = rho), colour = "white", linewidth = .4) +
  geom_text(aes(label = lab), size = 5.4 / .pt) +
  geom_tile(data = num, fill = "grey96", colour = "white", linewidth = .4) +
  geom_text(data = num, aes(label = lab), size = 5.6 / .pt, fontface = "bold") +
  geom_vline(xintercept = length(CELL_LAB) + .5, colour = "grey40", linewidth = .35) +
  facet_grid(Block ~ Platform, scales = "free_y", space = "free_y", switch = "y") +
  scale_fill_gradient2(low = "#24588D", mid = "white", high = "#B45432", midpoint = 0, limits = c(-1, 1),
                       name = "Spearman rho", guide = guide_colorbar(direction = "horizontal", title.position = "top",
                                                                   barwidth = unit(95, "pt"), barheight = unit(6, "pt"))) +
  scale_x_discrete(drop = FALSE) +
  labs(title = "Cofactor acquisition, metabolic modules and AIPA-H versus blood cell composition (ASD children)",
       subtitle = paste0("Scores before composition adjustment (control-referenced z). * BH q < 0.05 within platform. ",
                         "R² comp = variance explained by the 7 cell scores;\nr adj–raw = correlation of the ",
                         "composition-adjusted score with the raw score. n = ", paste(nlab$n, collapse = " / "),
                         " (GPL570 / GPL6244)."),
       x = NULL, y = NULL) +
  theme_minimal(base_size = 7) +
  theme(panel.grid = element_blank(), strip.placement = "outside",
        strip.text.x = element_text(face = "bold", size = 7.2),
        strip.text.y.left = element_text(face = "bold", size = 6.3, angle = 90, lineheight = .9),
        axis.text.x = element_text(angle = 40, hjust = 1, size = 6.3, colour = "grey10"),
        axis.text.y = element_text(size = 6.5, colour = "grey10"),
        plot.title = element_text(face = "bold", size = 8.5), plot.subtitle = element_text(size = 6.4, colour = "grey30"),
        legend.position = "bottom", legend.title = element_text(size = 6.6, face = "bold"),
        legend.text = element_text(size = 6.3), panel.spacing.x = unit(8, "pt"), plot.margin = margin(4, 6, 4, 4))

base <- file.path(out_dir, paste0("FigureS_CellComposition_CofactorModules_", TAG))
W <- 18; H <- 12
ggsave(paste0(base, ".pdf"), p, width = W, height = H, units = "cm", device = if (capabilities("cairo")) cairo_pdf else "pdf")
ggsave(paste0(base, ".png"), p, width = W, height = H, units = "cm", dpi = 600, bg = "white")
ggsave(paste0(base, ".tiff"), p, width = W, height = H, units = "cm", dpi = 600, bg = "white", compression = "lzw")
cat("Written to", out_dir, "\n")
print(R2[R2$Group == "ASD", ], digits = 2, row.names = FALSE)
