###############################################################################
# Figures_S21_S22_EnergyCUS_GAMT_v2.R
#
# Draws Figures S21 and S22 for section 3.10. No new statistics: it only reads
# the two workbooks written by your own runs and redraws what is in them.
#   Verification_CUS_GAMT_4Arms_v1.xlsx           (Verification_CUS_GAMT_4Arms_v1.R)
#   Chain_Propionate_GAMT_Creatine_DNMT_4Arms_v1.xlsx (Chain_Propionate_GAMT_Creatine_DNMT_4Arms_v1.R)
#
# S21  Energy - CUS coupling in ASD and in controls (sheets V2_coupling_per_arm,
#      V2_pooled): cell-adjusted Spearman partial r, shared genes removed.
#      Small points = single arms, large point + 95% CI = random-effects pool.
#
# S22  Mitochondrial propionate / B12 module and GAMT
#   A  Coupling with GAMT in ASD and in controls, per arm (Links_per_arm, L1):
#      the sign reversal.
#   B  ASD - control interaction, per arm, pooled, and pooled without GSE18123
#      (Links_per_arm / Links_pooled, L1 = 6-gene module, x4 = MMAA + MMUT).
#      Pooled CI is rebuilt from the pooled estimate and its z, both in the sheet.
#   C  Which B12 gene carries it: GAMT x gene interaction for MTR, MMAA, MMUT
#      and the 3-gene B12_CUS score (V4_pooled; all arms and without GSE18123).
#   D  Levels, ASD - control: 6-gene module, MMAA + MMUT, GAMT (Level_pooled).
#
# CHANGES FROM v1
#  - S22 C: MMUT is named MUT on the GSE18123 arrays and MMUT on GSE42133 / GSE6575,
#    so V4_pooled holds two half-pools ("gene MUT" = GSE18123 only, "gene MMUT" =
#    the other two studies). v1 drew both at one position. v2 treats MUT and MMUT
#    as one gene and pools the four per-arm rows of V4_interaction_per_arm with the
#    same DerSimonian-Laird random-effects formula the Verification script uses
#    (re_pool, copied unchanged). The B12_CUS, MMAA and MTR pools are recomputed
#    the same way and match V4_pooled; the script prints both so you can check.
#  - S21 / S22 A: GSE6575 controls (n = 12) are too few for a partial r adjusted for
#    7 cell scores (+ proliferation in the Chain run): the analysis scripts return NA
#    there. The control estimates therefore come from 3 arms; subtitles say so.
#
# No `for` loops.
###############################################################################

suppressPackageStartupMessages({ library(readxl); library(ggplot2); library(patchwork) })

## 0. INPUT -------------------------------------------------------------------
TAO <- "/Users/albion/Desktop/TAO"
VER_PATH   <- ""     # optional: paste exact full paths here to skip the search
CHAIN_PATH <- ""
OUT_DIR <- file.path(TAO, "Figures_S21_S22_EnergyCUS_GAMT_v2")

find_wb <- function(manual, expected, fname) {
  if (nzchar(manual)) return(manual)
  if (file.exists(expected)) return(expected)
  hits <- list.files(TAO, pattern = paste0("^", gsub(".", "\\.", fname, fixed = TRUE), "$"),
                     recursive = TRUE, full.names = TRUE)
  hits <- hits[!startsWith(basename(hits), "~$")]
  if (!length(hits)) stop(sprintf("Could not find '%s' under %s. Paste its path into VER_PATH / CHAIN_PATH.", fname, TAO), call. = FALSE)
  hits <- hits[order(file.mtime(hits), decreasing = TRUE)]
  if (length(hits) > 1) message("Several copies of ", fname, "; using the newest:\n  ", paste(hits, collapse = "\n  "))
  hits[1]
}
FV <- find_wb(VER_PATH, file.path(TAO, "Verification_CUS_GAMT_4Arms_v1/Verification_CUS_GAMT_4Arms_v1.xlsx"),
              "Verification_CUS_GAMT_4Arms_v1.xlsx")
FC <- find_wb(CHAIN_PATH, file.path(TAO, "Chain_Propionate_GAMT_Creatine_DNMT_v1/Chain_Propionate_GAMT_Creatine_DNMT_4Arms_v1.xlsx"),
              "Chain_Propionate_GAMT_Creatine_DNMT_4Arms_v1.xlsx")
cat("Verification workbook:", FV, "\nChain workbook       :", FC, "\n")
need <- function(path, s) { miss <- setdiff(s, excel_sheets(path))
  if (length(miss)) stop(path, "\n  is missing sheet(s): ", paste(miss, collapse = ", "), call. = FALSE) }
need(FV, c("V2_coupling_per_arm", "V2_pooled", "V4_pooled", "V4_interaction_per_arm"))
need(FC, c("Links_per_arm", "Links_pooled", "Level_pooled"))
rd <- function(p, s) as.data.frame(read_excel(p, sheet = s))
V2 <- rd(FV, "V2_coupling_per_arm"); V2P <- rd(FV, "V2_pooled"); V4P <- rd(FV, "V4_pooled"); V4A <- rd(FV, "V4_interaction_per_arm")
LA <- rd(FC, "Links_per_arm");       LP  <- rd(FC, "Links_pooled"); LV  <- rd(FC, "Level_pooled")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

## shared look -------------------------------------------------------------------
GCOL <- c(ASD = "#B2182B", Control = "#2166AC")
ARM_LAB <- c(GPL570 = "GSE18123 GPL570", GPL6244 = "GSE18123 GPL6244", GSE42133 = "GSE42133", GSE6575 = "GSE6575")
EN_LAB  <- c(E_TCA_core = "TCA core", E_OXPHOS = "OXPHOS", E_FAO = "Fatty-acid oxidation",
             E_Glycolysis = "Glycolysis", E_mSLP = "Mitochondrial SLP", E_PDH = "PDH")
th <- theme_bw(base_size = 14) + theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 16),
                                      plot.title.position = "plot", plot.subtitle = element_text(size = 12, colour = "grey25"),
                                      legend.position = "bottom", strip.background = element_rect(fill = "grey95", colour = NA))
fmt_p <- function(p) ifelse(!is.finite(p), "", ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p)))

## S21  Energy - CUS coupling ------------------------------------------------------
V2$Energy  <- factor(EN_LAB[V2$Energy],  levels = rev(EN_LAB))
V2P$Energy <- factor(EN_LAB[V2P$Energy], levels = rev(EN_LAB))
dg <- 0.25   # vertical offset ASD / Control
yoff <- function(g) ifelse(g == "ASD", dg, -dg)
V2$y  <- as.numeric(V2$Energy)  + yoff(V2$Group)
V2P$y <- as.numeric(V2P$Energy) + yoff(V2P$Group)
V2P$lab <- sprintf("%.2f  (I² = %.0f%%)", V2P$r_pooled, V2P$I2)
s21 <- ggplot() + geom_vline(xintercept = 0, colour = "grey60") +
  geom_point(data = V2, aes(r, y, colour = Group), size = 2.2, alpha = 0.45) +
  geom_linerange(data = V2P, aes(xmin = lo, xmax = hi, y = y, colour = Group), linewidth = 1.1) +
  geom_point(data = V2P, aes(r_pooled, y, colour = Group), size = 4.2) +
  geom_text(data = V2P, aes(x = 1.02, y = y, label = lab, colour = Group), hjust = 0, size = 4, show.legend = FALSE) +
  scale_colour_manual(values = GCOL, name = NULL) +
  scale_y_continuous(breaks = seq_along(levels(V2P$Energy)), labels = levels(V2P$Energy)) +
  coord_cartesian(xlim = c(-0.4, 1), clip = "off") +
  labs(title = "Figure S21  Energy modules and CUS are coupled in ASD and in controls",
       subtitle = paste("Spearman partial r, adjusted for 7 immune-cell scores; genes shared by the two modules removed.",
                        "Small points = single arms (GSE18123 GPL570 / GPL6244, GSE42133, GSE6575); large point and bar = random-effects pool, 95% CI.",
                        "Controls: 3 arms (GSE6575 has 12 controls, too few for a partial r adjusted for 7 cell scores).",
                        sep = "\n"),
       x = "partial r (energy module vs CUS)", y = NULL) +
  th + theme(plot.margin = margin(10, 150, 10, 10), axis.text.y = element_text(size = 14))
ggsave(file.path(OUT_DIR, "Figure_S21_Energy_CUS_coupling.pdf"), s21, width = 11, height = 7.5)
ggsave(file.path(OUT_DIR, "Figure_S21_Energy_CUS_coupling.png"), s21, width = 11, height = 7.5, dpi = 300, bg = "white")

## S22  propionate / B12 module and GAMT -----------------------------------------------
MOD_LAB <- c(L1 = "6-gene module\n(PCCA PCCB MCEE MMUT MMAA MMAB)", x4 = "MMAA + MMUT")
first <- function(d) d[1, , drop = FALSE]
lp <- function(k) { r <- first(LP[LP$Link == k, ]); if (!nrow(r) || is.na(r$Link)) stop("Links_pooled has no row ", k, call. = FALSE); r }

# A: coupling with GAMT in each group, per arm (L1)
a <- LA[LA$Link == "L1", ]
A <- rbind(data.frame(Arm = a$Arm, Group = "ASD", r = a$r_ASD), data.frame(Arm = a$Arm, Group = "Control", r = a$r_Control))
A$Arm <- factor(ARM_LAB[A$Arm], levels = rev(ARM_LAB))
pA <- ggplot(A, aes(r, Arm, colour = Group)) + geom_vline(xintercept = 0, colour = "grey60") +
  geom_line(aes(group = Arm), colour = "grey70", linewidth = 0.8) + geom_point(size = 4.2) +
  scale_colour_manual(values = GCOL, name = NULL) + coord_cartesian(xlim = c(-1, 1)) +
  labs(title = "A   Module - GAMT coupling reverses in ASD",
       subtitle = "6-gene module vs GAMT, partial r per group\n(7 cell types + proliferation; GSE6575 controls: n = 12, not estimable)", x = "partial r", y = NULL) + th

# B: ASD - control interaction, per arm and pooled
b_arm <- LA[LA$Link %in% names(MOD_LAB), c("Link", "Arm", "interaction", "se_interaction")]
b_arm$row <- ARM_LAB[b_arm$Arm]; b_arm$lo <- b_arm$interaction - 1.96 * b_arm$se_interaction; b_arm$hi <- b_arm$interaction + 1.96 * b_arm$se_interaction
b_pool <- do.call(rbind, lapply(names(MOD_LAB), function(k) { r <- lp(k); se <- abs(r$interaction / qnorm(r$p_interaction_one_sided, lower.tail = FALSE))
  se2 <- abs(r$interaction_without_GSE18123 / qnorm(r$p_interaction_without_GSE18123_one_sided, lower.tail = FALSE))
  data.frame(Link = k, Arm = c("pool", "pool_wo"), row = c("Pooled, 4 arms", "Pooled without GSE18123"),
             interaction = c(r$interaction, r$interaction_without_GSE18123), se_interaction = c(se, se2),
             lo = c(r$interaction - 1.96 * se, r$interaction_without_GSE18123 - 1.96 * se2),
             hi = c(r$interaction + 1.96 * se, r$interaction_without_GSE18123 + 1.96 * se2)) }))
B <- rbind(b_arm, b_pool)
B$row  <- factor(B$row, levels = rev(c(ARM_LAB, "Pooled, 4 arms", "Pooled without GSE18123")))
B$kind <- ifelse(B$Arm %in% c("pool", "pool_wo"), "pooled", "arm")
B$Panel <- factor(MOD_LAB[B$Link], levels = MOD_LAB)
qlab <- data.frame(Panel = factor(MOD_LAB, levels = MOD_LAB),
                   lab = vapply(names(MOD_LAB), function(k) { q <- lp(k)$q_interaction
                     if (is.finite(q)) sprintf("q = %.3f", q) else "not in BH family" }, character(1)))
pB <- ggplot(B, aes(interaction, row)) + geom_vline(xintercept = 0, colour = "grey60") +
  geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.9, colour = "grey30") +
  geom_point(aes(shape = kind, size = kind), fill = GCOL[["ASD"]], colour = "black") +
  scale_shape_manual(values = c(arm = 21, pooled = 23), guide = "none") + scale_size_manual(values = c(arm = 3.4, pooled = 5), guide = "none") +
  geom_text(data = qlab, aes(x = Inf, y = Inf, label = lab), hjust = 1.1, vjust = 1.5, size = 4.3, inherit.aes = FALSE) +
  facet_wrap(~ Panel, nrow = 1) +
  labs(title = "B   ASD - control difference in coupling",
       subtitle = "Interaction term (slope in ASD minus slope in controls), 95% CI; q = BH over the pre-specified links",
       x = "interaction (rank-z)", y = NULL) + th

# C: which B12 gene carries it (V4, gene alone vs GAMT)
# MUT (GSE18123 arrays) and MMUT (GSE42133, GSE6575) are the same gene: merged, then
# pooled with the Verification script's own random-effects formula (copied unchanged).
re_pool <- function(b, s) { ok <- is.finite(b) & is.finite(s); b <- b[ok]; s <- s[ok]; k <- length(b)
  if (!k) return(c(est = NA, se = NA, p = NA, I2 = NA))
  w <- 1 / s^2; fe <- sum(w * b) / sum(w); Q <- sum(w * (b - fe)^2); t2 <- if (k > 1) max(0, (Q - (k - 1)) / (sum(w) - sum(w^2) / sum(w))) else 0
  wr <- 1 / (s^2 + t2); e <- sum(wr * b) / sum(wr); se <- sqrt(1 / sum(wr))
  c(est = e, se = se, p = 2 * pnorm(-abs(e / se)), I2 = if (k > 1 && Q > 0) max(0, 100 * (Q - (k - 1)) / Q) else 0) }
V4A$Gene <- sub("^gene ", "", V4A$Predictor); V4A$Gene[V4A$Gene == "MUT"] <- "MMUT"
V4A$Gene[grepl("^B12_CUS", V4A$Gene)] <- "B12_CUS\n(MTR + MMAA + MMUT)"
pool_gene <- function(z, keep, label) { P <- re_pool(z$interaction[keep], z$se[keep])
  data.frame(Gene = z$Gene[1], Pool = label, k = sum(keep), est = P[["est"]], lo = P[["est"]] - 1.96 * P[["se"]],
             hi = P[["est"]] + 1.96 * P[["se"]], p = P[["p"]], I2 = P[["I2"]]) }
C <- do.call(rbind, lapply(split(V4A, V4A$Gene), function(z) rbind(pool_gene(z, rep(TRUE, nrow(z)), "4 arms"),
                                                                    pool_gene(z, z$Study != "GSE18123", "without GSE18123"))))
cat("\nS22 C pooled GAMT x gene interaction (MUT + MMUT merged):\n"); print(C, digits = 2, row.names = FALSE)
cat("V4_pooled 'all 4 arms' rows from the workbook, for comparison (MUT / MMUT there are half-pools):\n")
print(V4P[V4P$Pool == "all 4 arms", c("Predictor", "est", "lo", "hi", "p")], digits = 2, row.names = FALSE)
C$Gene <- factor(C$Gene, levels = rev(c("MMAA", "MMUT", "MTR", "B12_CUS\n(MTR + MMAA + MMUT)")))
C$Pool <- factor(C$Pool, levels = c("4 arms", "without GSE18123"))
C$lab  <- ifelse(C$Pool == "4 arms", ifelse(C$p < 0.001, "p < 0.001", sprintf("p = %.3f", C$p)), "")
pC <- ggplot(C, aes(est, Gene, colour = Pool)) + geom_vline(xintercept = 0, colour = "grey60") +
  geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.9, position = position_dodge(0.55)) +
  geom_point(size = 3.8, position = position_dodge(0.55)) +
  geom_text(aes(x = hi, label = lab), hjust = -0.15, size = 4, position = position_dodge(0.55), show.legend = FALSE) +
  scale_colour_manual(values = c(`4 arms` = "black", `without GSE18123` = "grey55"), name = NULL) +
  labs(title = "C   Which B12 gene carries the GAMT coupling",
       subtitle = "GAMT x gene interaction, each gene alone (7 cell types; Verification V4).\nMMUT = MUT on the GSE18123 arrays; pooled over all arms here", x = "interaction (rank-z)", y = NULL) + th

# D: levels
LV_LAB <- c(LOAD = "6-gene module", B12_mito = "MMAA + MMUT", GAMT = "GAMT")
D <- LV[LV$Feature %in% names(LV_LAB), ]
D$Feature <- factor(LV_LAB[D$Feature], levels = rev(LV_LAB)); D$lab <- fmt_p(D$p)
pD <- ggplot(D, aes(pooled, Feature)) + geom_vline(xintercept = 0, colour = "grey60") +
  geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.9) + geom_point(size = 4, colour = GCOL[["ASD"]]) +
  geom_text(aes(label = lab), vjust = -1.1, size = 4.2) +
  labs(title = "D   Level, ASD - control",
       subtitle = "Pooled group effect, 95% CI\n(7 cell types + proliferation)", x = "group effect (rank-z)", y = NULL) + th

s22 <- (pA | pB) / (pC | pD) + plot_layout(widths = c(1, 1.6)) +
  plot_annotation(title = "Figure S22  Mitochondrial propionate / B12 module and GAMT in ASD",
                  subtitle = "Four blood arms (GSE18123 GPL570 / GPL6244, GSE42133, GSE6575). Exploratory; discovery data.",
                  theme = theme(plot.title = element_text(face = "bold", size = 18), plot.subtitle = element_text(size = 13)))
ggsave(file.path(OUT_DIR, "Figure_S22_Propionate_B12_GAMT.pdf"), s22, width = 17, height = 12)
ggsave(file.path(OUT_DIR, "Figure_S22_Propionate_B12_GAMT.png"), s22, width = 17, height = 12, dpi = 300, bg = "white")

## source data ----------------------------------------------------------------------------
write.csv(V2P, file.path(OUT_DIR, "S21_source_pooled.csv"), row.names = FALSE)
write.csv(B,   file.path(OUT_DIR, "S22B_source.csv"),       row.names = FALSE)
write.csv(C,   file.path(OUT_DIR, "S22C_source_MUT_MMUT_merged.csv"), row.names = FALSE)
write.csv(D,   file.path(OUT_DIR, "S22D_source.csv"),       row.names = FALSE)
cat("Done:", normalizePath(OUT_DIR), "\n")
