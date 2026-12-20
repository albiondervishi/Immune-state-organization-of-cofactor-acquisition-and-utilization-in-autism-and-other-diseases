# =============================================================================
# FigureS_ASD_CrossCohort_Concordance_v2.R
#
# v2 (cosmetic only): p printed as decimals (p = 0.0002, not 2e-04); panel B labels
#     placed clear of the bars; panel A colour bar moved to the right.
#
# Supplementary figure: is the cofactor-layer organisation reproduced across the
# four ASD dataset arms? (GSE18123 GPL570, GSE18123 GPL6244, GSE42133, GSE6575)
#
#  A  Pairwise Spearman rho of the 86 cofactor-layer profiles between cohorts
#     lower triangle = CD4 pole contrast (g), upper triangle = ASD - control Delta
#     number = rho; stars = permutation p (cofactor labels shuffled within layer type)
#  B  Layers with 4/4 sign agreement: observed vs permutation null, for pole contrast
#     and for Delta (values rounding to 0.00 count as neither sign)
#  C  Discovery (mean of the two GSE18123 arms) vs each external cohort,
#     pole contrast per cofactor layer, Spearman rho
#  D  Agreement profile: share of layers with 4/4, 3/4, 2/4 or less, observed vs null
#
# INPUT : SourceData_FigureS_ASD_4Cohorts_v5.xlsx (sheet FigureS_ASD_A), written by
#         FigureS_ASD_4Cohorts_PoleContrast_Delta_v5.R (v1-v4 source data also work)
# OUTPUT: COF_ROOT/FigureS_ASD_CrossCohort_Concordance_v2/ (pdf, png, tiff, xlsx)
# =============================================================================
suppressPackageStartupMessages({ library(readxl); library(ggplot2); library(patchwork) })
set.seed(20261114)
N_PERM <- as.integer(Sys.getenv("CAS_N_PERM", unset = "5000"))
COF_ROOT <- Sys.getenv("COF_ROOT", path.expand("~/Desktop/TAO/Cofactors/Chat GPT Cofactors /Data_Excel_v5"))
cand <- c(file.path(COF_ROOT, "FigureS_ASD_4Cohorts_v5", "SourceData_FigureS_ASD_4Cohorts_v5.xlsx"),
          Sys.getenv("CAS_SOURCE_XLSX", unset = ""))
IN <- cand[file.exists(cand)][1]
if (is.na(IN)) stop("Source data not found. Run FigureS_ASD_4Cohorts_PoleContrast_Delta_v5.R first, ",
                    "or set CAS_SOURCE_XLSX to the SourceData xlsx.")
message("Input: ", IN)
OUT_DIR <- file.path(COF_ROOT, "FigureS_ASD_CrossCohort_Concordance_v2"); dir.create(OUT_DIR, showWarnings = FALSE)

COH <- c("GSE18123 GPL570", "GSE18123 GPL6244", "GSE42133", "GSE6575")
LAB <- c("18123\n570", "18123\n6244", "42133", "6575")
d <- as.data.frame(read_excel(IN, sheet = 1))
d <- d[d$Cohort %in% COH, ]
wide <- function(v) { w <- reshape(d[, c("Cofactor", "Layer", "Cohort", v)], idvar = c("Cofactor", "Layer"),
                                   timevar = "Cohort", direction = "wide")
  names(w) <- sub(paste0("^", v, "\\."), "", names(w)); w <- w[stats::complete.cases(w[, COH]), ]; w }
G <- wide("g_pole_ASD"); D <- wide("Delta")
message("Cofactor layers: pole contrast ", nrow(G), ", Delta ", nrow(D))

## ---- helpers --------------------------------------------------------------------
sgn <- function(x) sign(round(x, 2))
n_agree <- function(M) { S <- sgn(M); pmax(rowSums(S > 0), rowSums(S < 0)) }   # majority count per layer
shuffle_within <- function(x, lay) { for (L in unique(lay)) { i <- which(lay == L); x[i] <- x[i[sample.int(length(i))]] }; x }
perm_null <- function(W) {
  M <- as.matrix(W[, COH]); lay <- W$Layer
  replicate(N_PERM, { X <- M; for (j in 2:ncol(X)) X[, j] <- shuffle_within(X[, j], lay); n_agree(X) }) }
fmt_p <- function(p) ifelse(p < 0.001, sprintf("%.4f", p), sprintf("%.3f", p))
stars <- function(p) ifelse(p < .001, "***", ifelse(p < .01, "**", ifelse(p < .05, "*", "")))

## ---- A pairwise rho ---------------------------------------------------------------
pair_rho <- function(W, measure) {
  pr <- t(combn(COH, 2))
  do.call(rbind, lapply(seq_len(nrow(pr)), function(i) {
    a <- W[[pr[i, 1]]]; b <- W[[pr[i, 2]]]; r <- cor(a, b, method = "spearman")
    nr <- replicate(2000, cor(a, shuffle_within(b, W$Layer), method = "spearman"))
    data.frame(Measure = measure, A = pr[i, 1], B = pr[i, 2], rho = r, p_perm = (1 + sum(abs(nr) >= abs(r))) / 2001) })) }
RHO <- rbind(pair_rho(G, "Pole contrast"), pair_rho(D, "Delta"))
print(RHO, digits = 3, row.names = FALSE)
tileA <- rbind(
  transform(RHO[RHO$Measure == "Pole contrast", ], x = match(A, COH), y = match(B, COH)),   # lower triangle
  transform(RHO[RHO$Measure == "Delta", ], x = match(B, COH), y = match(A, COH)))           # upper triangle
tileA$lab <- paste0(sprintf("%+.2f", tileA$rho), "\n", stars(tileA$p_perm))
pA <- ggplot(tileA, aes(x, y, fill = rho)) +
  geom_tile(colour = "white", linewidth = 1) +
  annotate("tile", x = 1:4, y = 1:4, fill = "grey95", colour = "white") +
  annotate("text", x = 1:4, y = 1:4, label = "—", colour = "grey60") +
  geom_text(aes(label = lab), size = 2.8, lineheight = .85) +
  scale_fill_gradient2(low = "#B45432", mid = "white", high = "#24588D", limits = c(-1, 1), name = "Spearman rho") +
  scale_x_continuous(breaks = 1:4, labels = LAB, expand = c(0, 0)) +
  scale_y_reverse(breaks = 1:4, labels = LAB, expand = c(0, 0)) + coord_equal(clip = "off") +
  labs(title = "A  Profile concordance between cohorts",
       subtitle = "Spearman rho over 86 cofactor layers\nlower-left: CD4 pole contrast  |  upper-right: Delta\n* p<.05 ** p<.01 *** p<.001 (permutation)", x = NULL, y = NULL) +
  theme_minimal(base_size = 10) + theme(panel.grid = element_blank(), plot.title = element_text(face = "bold"),
                                        plot.subtitle = element_text(colour = "grey35", size = 8.5), legend.position = "right",
                                        legend.key.height = unit(1.2, "cm"), legend.key.width = unit(.3, "cm"),
                                        legend.title = element_text(size = 8.5), legend.text = element_text(size = 8))

## ---- B observed 4/4 vs null -----------------------------------------------------
NG <- perm_null(G); ND <- perm_null(D)
obsG <- sum(n_agree(as.matrix(G[, COH])) == 4); obsD <- sum(n_agree(as.matrix(D[, COH])) == 4)
nullG <- colSums(NG == 4); nullD <- colSums(ND == 4)
pval_G <- (1 + sum(nullG >= obsG)) / (N_PERM + 1); pval_D <- (1 + sum(nullD >= obsD)) / (N_PERM + 1)
B <- rbind(data.frame(Measure = "CD4 pole contrast", n = nullG), data.frame(Measure = "ASD - control Delta", n = nullD))
B$Measure <- factor(B$Measure, c("CD4 pole contrast", "ASD - control Delta"))
X_MAX <- max(c(obsG, obsD, B$n)) + 25
## labels at the right edge, clear of the null bars and the red line
lab_x <- function(o, nl) X_MAX
obsB <- data.frame(Measure = factor(levels(B$Measure), levels(B$Measure)), obs = c(obsG, obsD),
                   lab = c(sprintf("observed %d\nnull %.1f\np = %s", obsG, mean(nullG), fmt_p(pval_G)),
                           sprintf("observed %d\nnull %.1f\np = %s", obsD, mean(nullD), fmt_p(pval_D))),
                   lx = c(lab_x(obsG, nullG), lab_x(obsD, nullD)))
pB <- ggplot(B, aes(n)) + geom_histogram(binwidth = 1, fill = "grey80", colour = "white") +
  geom_vline(data = obsB, aes(xintercept = obs), colour = "#d0453a", linewidth = 1.1) +
  geom_text(data = obsB, aes(x = lx, y = Inf, label = lab), hjust = 1, vjust = 1.2, size = 3,
            colour = "#d0453a", lineheight = .95) +
  facet_wrap(~ Measure, ncol = 1, scales = "free_y") +
  scale_x_continuous(limits = c(0, X_MAX + 1)) +
  labs(title = "B  Agreement vs chance", subtitle = paste0("Grey = ", N_PERM, " permutations\nred = observed"),
       x = "Layers, same sign in all 4 arms", y = "Permutations") +
  theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"),
                                        plot.subtitle = element_text(colour = "grey35", size = 8.5), strip.text = element_text(face = "bold"))

## ---- C discovery vs external -----------------------------------------------------
C <- rbind(data.frame(Cohort = "GSE42133", disc = rowMeans(G[, COH[1:2]]), ext = G$GSE42133, Layer = G$Layer),
           data.frame(Cohort = "GSE6575", disc = rowMeans(G[, COH[1:2]]), ext = G$GSE6575, Layer = G$Layer))
rC <- do.call(rbind, lapply(split(C, C$Cohort), function(z) {
  s <- sgn(z$disc) != 0 & sgn(z$ext) != 0
  data.frame(Cohort = z$Cohort[1], lab = sprintf("rho = %.2f\nsign match %d/%d (%.0f%%)", cor(z$disc, z$ext, method = "spearman"),
             sum(sgn(z$disc)[s] == sgn(z$ext)[s]), sum(s), 100 * mean(sgn(z$disc)[s] == sgn(z$ext)[s]))) }))
C$Layer <- factor(C$Layer, c("CAS", "CPS", "CUS", "CRS", "CUSG"))
pC <- ggplot(C, aes(disc, ext, colour = Layer)) +
  annotate("rect", xmin = 0, xmax = Inf, ymin = 0, ymax = Inf, fill = "#24588D", alpha = .05) +
  annotate("rect", xmin = -Inf, xmax = 0, ymin = -Inf, ymax = 0, fill = "#24588D", alpha = .05) +
  geom_hline(yintercept = 0, colour = "grey75") + geom_vline(xintercept = 0, colour = "grey75") +
  geom_point(size = 1.8, alpha = .85) + geom_smooth(aes(group = 1), method = "lm", formula = y ~ x, se = FALSE, colour = "grey25", linewidth = .6) +
  geom_text(data = rC, aes(x = -Inf, y = Inf, label = lab), inherit.aes = FALSE, hjust = -.05, vjust = 1.2, size = 3.1) +
  facet_wrap(~ Cohort, nrow = 1) +
  scale_colour_manual(values = c(CAS = "#4C9F70", CPS = "#9CC9A9", CUS = "#C8553D", CRS = "#7570B3", CUSG = "#222222"), name = NULL) +
  labs(title = "C  External cohorts reproduce the discovery pole contrasts",
       subtitle = "Each point = one cofactor layer; shaded = same direction as discovery (mean of the two GSE18123 arms)",
       x = "Discovery pole contrast (g)", y = "External cohort pole contrast (g)") +
  theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"),
                                        plot.subtitle = element_text(colour = "grey35", size = 8.5), legend.position = "bottom",
                                        strip.text = element_text(face = "bold"))

## ---- D agreement profile ---------------------------------------------------------
prof <- function(cnt) c(`4/4` = mean(cnt == 4), `3/4` = mean(cnt == 3), `2/4 or less` = mean(cnt <= 2))
Dd <- rbind(data.frame(Measure = "CD4 pole contrast", Set = "Observed", Cat = names(prof(n_agree(as.matrix(G[, COH])))), share = prof(n_agree(as.matrix(G[, COH])))),
            data.frame(Measure = "CD4 pole contrast", Set = "Null (mean)", Cat = names(prof(NG)), share = prof(NG)),
            data.frame(Measure = "ASD - control Delta", Set = "Observed", Cat = names(prof(n_agree(as.matrix(D[, COH])))), share = prof(n_agree(as.matrix(D[, COH])))),
            data.frame(Measure = "ASD - control Delta", Set = "Null (mean)", Cat = names(prof(ND)), share = prof(ND)))
Dd$Cat <- factor(Dd$Cat, rev(c("4/4", "3/4", "2/4 or less"))); Dd$Set <- factor(Dd$Set, c("Null (mean)", "Observed"))
Dd$Measure <- factor(Dd$Measure, c("CD4 pole contrast", "ASD - control Delta"))
pD <- ggplot(Dd, aes(share, Set, fill = Cat)) + geom_col(width = .65, colour = "white") +
  geom_text(aes(label = ifelse(share >= .06, sprintf("%.0f%%", 100 * share), "")), position = position_stack(vjust = .5), size = 3, colour = "white") +
  facet_wrap(~ Measure, ncol = 1) +
  scale_fill_manual(values = c(`4/4` = "#24588D", `3/4` = "#7FA3C8", `2/4 or less` = "#BDBDBD"), breaks = c("4/4", "3/4", "2/4 or less"), name = "Cohorts agreeing") +
  scale_x_continuous(labels = function(x) paste0(100 * x, "%")) +
  labs(title = "D  Agreement profile", x = "Share of cofactor layers", y = NULL) +
  theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"),
                                        legend.position = "bottom", strip.text = element_text(face = "bold"))

fig <- ((pA | pB) + plot_layout(widths = c(1.25, 1))) / pC / pD + plot_layout(heights = c(1.25, 1, .8)) +
  plot_annotation(title = "Cross-cohort reproducibility in four ASD dataset arms",
                  caption = paste0("Four ASD dataset arms from three studies (GSE18123 GPL570 and GPL6244 are two platform arms of one study).\n",
                                   "Pole contrast = Hedges' g, TH1/Tfh/FOXP3+ Treg/Tr1-like minus TH2/TH17, in ASD children.\n",
                                   "Permutations shuffle cofactor labels within layer type, independently per cohort.\n",
                                   "Values rounding to 0.00 count as neither sign."),
                  theme = theme(plot.title = element_text(face = "bold", size = 13), plot.caption = element_text(hjust = 0, colour = "grey35", size = 8)))
for (ext in c("pdf", "png", "tiff")) {
  f <- file.path(OUT_DIR, paste0("FigureS_ASD_CrossCohort_Concordance_v2.", ext))
  if (ext == "pdf") ggsave(f, fig, width = 18, height = 26, units = "cm", device = if (capabilities("cairo")) cairo_pdf else "pdf")
  else if (ext == "tiff") ggsave(f, fig, width = 18, height = 26, units = "cm", dpi = 600, bg = "white", compression = "lzw")
  else ggsave(f, fig, width = 18, height = 26, units = "cm", dpi = 600, bg = "white") }

TAB <- rbind(
  data.frame(Test = "Layers with 4/4 sign agreement", Measure = c("CD4 pole contrast", "ASD - control Delta"),
             Estimate = c(obsG, obsD), Null_mean = c(mean(nullG), mean(nullD)), p_perm = c(pval_G, pval_D), n_layers = c(nrow(G), nrow(D))),
  data.frame(Test = paste0("Spearman rho: ", RHO$A, " vs ", RHO$B), Measure = RHO$Measure, Estimate = RHO$rho,
             Null_mean = NA, p_perm = RHO$p_perm, n_layers = ifelse(RHO$Measure == "Delta", nrow(D), nrow(G))))
if (requireNamespace("writexl", quietly = TRUE)) writexl::write_xlsx(list(Concordance_tests = TAB), file.path(OUT_DIR, "Table_CrossCohort_Concordance_v2.xlsx"))
print(TAB, digits = 3, row.names = FALSE)
message("Saved: ", OUT_DIR)
