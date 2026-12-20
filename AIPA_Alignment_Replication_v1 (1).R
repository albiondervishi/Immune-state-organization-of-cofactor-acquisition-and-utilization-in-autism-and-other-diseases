#!/usr/bin/env Rscript
## =====================================================================================
## AIPA_Alignment_Replication_v1.R
##
## Question: is the POSITIVE alignment between the disease shift of cofactor genes and
## their AIPA-H association (seen in GSE18123, negative in the other diseases) present
## in the independent ASD cohorts GSE42133 and GSE6575?
##
## Same quantities as the "Disease shift versus AIPA-H association" figure:
##   Delta = log2 disease - Control per cofactor gene      (sheet Gene_Disease_vs_Control)
##   rho   = Spearman(gene, AIPA-H) within disease samples (sheet Sample_Cofactor_Scores)
##   A  per cofactor system: Spearman r across genes of Delta vs rho (grey if < 5 genes)
##   B  overall r (all cofactor genes) vs AIPA-H displacement (Hedges g, disease - Control)
##   C  AIPA-significant genes (BH-FDR < 0.05 per cohort): share with same sign of Delta, rho
## NEW
##   D  label-permutation test of the overall r. Genes are not independent, so the plain
##      Spearman p across genes is not valid. Disease / control labels are shuffled
##      (N_PERM times); Delta and rho are recomputed for every gene; p = share of
##      permutations with r at least as extreme (two-sided). The null keeps all gene-gene
##      correlations.
##   Pooled ASD validation: Fisher-z of overall r, SE from the permutation null, fixed
##   effect, for (i) GSE42133 + GSE6575 and (ii) all four ASD cohorts.
##
## Everything is read from each cohort's v5 workbook; no expression file needed.
##   Sample_Cofactor_Scores gene columns are per-gene z-scores of the log2 expression, so
##   Spearman rho is identical to log2, and the log2 Delta of a permuted split is
##   b_gene * (z-mean difference), with b_gene = Delta_log2 / Delta_z from the observed
##   split (exact, because z is a linear transform of log2 expression).
##   LDHA: the cofactor copy (column LDHA.y) is used.
##
##   E  AIPA-adjusted alignment: gene shift estimated at the same AIPA-H
##      (lm(gene ~ group + AIPA-H)), so a pure AIPA-H displacement of the disease group
##      cannot create the alignment by itself; permutation-tested the same way.
##   Cohort-level sign test: Fisher exact test of positive overall r, ASD vs other diseases.
##
## Prespecified: PASS for an ASD validation cohort = overall r > 0 AND permutation p < 0.05.
## Requires: readxl, ggplot2, patchwork, openxlsx
## =====================================================================================
suppressPackageStartupMessages({ library(readxl); library(ggplot2); library(patchwork); library(openxlsx) })
set.seed(20261114)
N_PERM <- as.integer(Sys.getenv("CAS_N_PERM", unset = "2000"))
INCLUDE_GSE25507 <- FALSE        # supplement cohort; TRUE adds it as a fifth ASD row

data_dir <- Sys.getenv("CAS_DATA_DIR", unset = path.expand("~/Desktop/TAO/Cofactors/Chat GPT Cofactors /Data_Excel_v5"))
SEARCH_DIRS <- unique(c(data_dir, path.expand("~/Desktop/TAO/GSE42133"), path.expand("~/Desktop/TAO/GSE6576"),
                        path.expand("~/Desktop/TAO/GSE25507"), path.expand("~/Desktop/TAO/Cofactors"), path.expand("~/Desktop/TAO")))
COHORTS <- data.frame(rbind(
  c("ASD (GSE18123 GPL570)",  "Cofactor_Architecture_GSE18123_GPL570_v5_0.xlsx",   "ASD discovery"),
  c("ASD (GSE18123 GPL6244)", "Cofactor_Architecture_GSE18123_GPL6244_v5_0.xlsx",  "ASD discovery"),
  c("ASD (GSE42133)",         "Cofactor_Architecture_GSE42133_v5_0.xlsx",          "ASD validation"),
  c("ASD (GSE6575)",          "Cofactor_Architecture_GSE6575_v5_0.xlsx",           "ASD validation"),
  c("ASD (GSE25507)",         "Cofactor_Architecture_GSE25507_v5_0.xlsx",          "ASD supplement"),
  c("Allergy",                "Cofactor_Architecture_GSE141631_GPL17586_v5_0.xlsx","Other disease"),
  c("Sepsis",                 "Cofactor_Architecture_GSE185263_RNAseq_v5_0.xlsx",  "Other disease"),
  c("Dementia",               "Cofactor_Architecture_GSE140829_GPL15988_v5_0.xlsx","Other disease"),
  c("Crohn",                  "Cofactor_Architecture_GSE3365_GPL96_v5_0.xlsx",     "Other disease"),
  c("SLE",                    "Cofactor_Architecture_GSE65391_GPL10558_v5_0.xlsx", "Other disease")),
  stringsAsFactors = FALSE)
names(COHORTS) <- c("Cohort", "File", "Role")
if (!INCLUDE_GSE25507) COHORTS <- COHORTS[COHORTS$Role != "ASD supplement", ]

find_file <- function(fn) {
  for (d in SEARCH_DIRS[dir.exists(SEARCH_DIRS)]) {
    p <- file.path(d, fn); if (file.exists(p)) return(p)
    h <- list.files(d, pattern = paste0("^", gsub(".", "\\.", fn, fixed = TRUE), "$"), recursive = TRUE, full.names = TRUE)
    h <- h[!grepl("~\\$", basename(h))]; if (length(h)) return(h[1]) }
  NA_character_ }
COHORTS$Path <- vapply(COHORTS$File, find_file, character(1))
message("Workbooks used:"); for (i in seq_len(nrow(COHORTS))) message("  ", COHORTS$Cohort[i], ": ", ifelse(is.na(COHORTS$Path[i]), "NOT FOUND -- skipped", COHORTS$Path[i]))
COHORTS <- COHORTS[!is.na(COHORTS$Path), ]
out_dir <- file.path(data_dir, "AIPA_Alignment_Replication_v1"); dir.create(out_dir, showWarnings = FALSE)

SYSTEM_ORDER <- c("Vitamin B1 (Thiamine)", "Vitamin B2 (Riboflavin)", "Vitamin B3 / NAD", "Vitamin B5 / CoA", "Vitamin B6",
                  "Vitamin B7 (Biotin)", "Vitamin B9 (Folate)", "Vitamin B12", "Vitamin A", "Vitamin C", "Vitamin D",
                  "Vitamin E", "Vitamin K1/K2", "Copper", "Iron", "Magnesium", "Manganese", "Selenium", "Zinc")
SYS_LAB <- c("B1", "B2", "B3", "B5", "B6", "B7", "B9", "B12", "Vit A", "Vit C", "Vit D", "Vit E", "Vit K",
             "Cu", "Fe", "Mg", "Mn", "Se", "Zn"); names(SYS_LAB) <- SYSTEM_ORDER

hedges_g <- function(a, b) { na <- length(a); nb <- length(b)
  (mean(a) - mean(b)) / sqrt(((na - 1) * var(a) + (nb - 1) * var(b)) / (na + nb - 2)) * (1 - 3 / (4 * (na + nb) - 9)) }
spear <- function(x, y) suppressWarnings(cor(x, y, method = "spearman", use = "complete.obs"))
## Spearman of every column of Z with y, on the rows in idx (vectorised: Pearson of ranks)
rho_cols <- function(Z, y, idx) {
  R <- apply(Z[idx, , drop = FALSE], 2, rank); ry <- rank(y[idx])
  R <- sweep(R, 2, colMeans(R)); ry <- ry - mean(ry)
  out <- colSums(R * ry) / sqrt(colSums(R^2) * sum(ry^2)); out[!is.finite(out)] <- NA_real_; out }
## Group coefficient of lm(gene_z ~ group + AIPA-H) for all genes at once (AIPA-adjusted shift)
adj_shift <- function(Z, grp, y) { X <- cbind(1, as.numeric(grp), y); qr.coef(qr(X), Z)[2, ] }

GENE <- list(); SYS <- list(); OVR <- list(); SHARE <- list(); NULLS <- list()
for (i in seq_len(nrow(COHORTS))) {
  co <- COHORTS$Cohort[i]; message("\n== ", co)
  gdc <- as.data.frame(read_excel(COHORTS$Path[i], sheet = "Gene_Disease_vs_Control"))
  S   <- as.data.frame(read_excel(COHORTS$Path[i], sheet = "Sample_Cofactor_Scores"))
  dcol <- grep("^Diff_log2_.*_minus_Control$", names(gdc), value = TRUE)[1]
  gcol <- if ("Group2" %in% names(S)) "Group2" else "Group"
  isD <- S[[gcol]] != "Control"
  col_of <- function(g) if (g %in% names(S)) g else if (paste0(g, ".y") %in% names(S)) paste0(g, ".y") else NA_character_
  gdc$Column <- vapply(gdc$GeneSymbol, col_of, character(1))
  gdc <- gdc[!is.na(gdc$Column) & is.finite(gdc[[dcol]]), ]
  Z <- as.matrix(S[, gdc$Column]); colnames(Z) <- gdc$GeneSymbol
  keep <- apply(Z, 2, function(v) all(is.finite(v)) && sd(v) > 0); Z <- Z[, keep, drop = FALSE]; gdc <- gdc[keep, ]
  y <- S$AIPA_H
  delta <- gdc[[dcol]]
  dz <- colMeans(Z[isD, , drop = FALSE]) - colMeans(Z[!isD, , drop = FALSE])
  ## log2 units per z unit, per gene: SD of log2 expression over the analysed samples
  ## (from the group means / SDs / Ns in the sheet) divided by the SD of the z column.
  dis <- sub("^Diff_log2_(.*)_minus_Control$", "\\1", dcol)
  n1 <- gdc$N_Control; n2 <- gdc[[paste0("N_", dis)]]; m1 <- gdc$Mean_Control; m2 <- gdc[[paste0("Mean_", dis)]]
  s1 <- gdc$SD_Control; s2 <- gdc[[paste0("SD_", dis)]]
  sd_x <- sqrt(((n1 - 1) * s1^2 + (n2 - 1) * s2^2 + n1 * n2 / (n1 + n2) * (m1 - m2)^2) / (n1 + n2 - 1))
  b <- sd_x / apply(Z, 2, sd)
  if (any(!is.finite(b))) stop(co, ": could not derive log2 scale for some genes")
  rho <- rho_cols(Z, y, which(isD))
  n_d <- sum(isD); tt <- rho * sqrt((n_d - 2) / pmax(1e-12, 1 - rho^2))
  p_rho <- 2 * pt(-abs(tt), n_d - 2); fdr <- p.adjust(p_rho, "BH")
  GENE[[co]] <- data.frame(Cohort = co, Gene = gdc$GeneSymbol, Systems = gdc$Systems, Delta_log2 = delta,
                           rho_AIPA_H = rho, p_rho = p_rho, FDR_rho = fdr, Same_sign = sign(delta) == sign(rho))
  r_obs <- spear(delta, rho)
  ## AIPA-adjusted alignment: shift of each gene at the SAME AIPA-H (lm gene ~ group + AIPA-H)
  r_adj <- spear(b * adj_shift(Z, isD, y), rho)
  ## permutation null of both: shuffle disease / control labels
  PN <- replicate(N_PERM, { pd <- sample(isD); rp <- rho_cols(Z, y, which(pd))
    d_p <- b * (colMeans(Z[pd, , drop = FALSE]) - colMeans(Z[!pd, , drop = FALSE]))
    c(spear(d_p, rp), spear(b * adj_shift(Z, pd, y), rp)) })
  rn <- PN[1, ]; rn <- rn[is.finite(rn)]; ra <- PN[2, ]; ra <- ra[is.finite(ra)]
  p_adj_perm <- (1 + sum(abs(ra) >= abs(r_adj))) / (length(ra) + 1)
  p_perm <- (1 + sum(abs(rn) >= abs(r_obs))) / (length(rn) + 1)
  p_perm_pos <- (1 + sum(rn >= r_obs)) / (length(rn) + 1)
  NULLS[[co]] <- data.frame(Cohort = co, r_null = rn)
  OVR[[co]] <- data.frame(Cohort = co, Role = COHORTS$Role[i], n_Disease = n_d, n_Control = sum(!isD), n_genes = length(delta),
                          AIPA_H_g = hedges_g(y[isD], y[!isD]), r_overall = r_obs,
                          null_mean = mean(rn), null_sd = sd(rn), null_q025 = quantile(rn, .025), null_q975 = quantile(rn, .975),
                          p_perm_two_sided = p_perm, p_perm_positive = p_perm_pos,
                          r_adjusted_for_AIPA_H = r_adj, p_perm_adjusted = p_adj_perm,
                          PASS_validation = if (COHORTS$Role[i] == "ASD validation") r_obs > 0 && p_perm < .05 else NA)
  message(sprintf("  overall r = %+.2f, permutation null %+.2f [%+.2f, %+.2f], p = %.4f | AIPA-adjusted r = %+.2f, p = %.4f",
                  r_obs, mean(rn), quantile(rn, .025), quantile(rn, .975), p_perm, r_adj, p_adj_perm))
  ## per system
  gs <- strsplit(gdc$Systems, ";\\s*")
  SYS[[co]] <- do.call(rbind, lapply(SYSTEM_ORDER, function(s) { k <- vapply(gs, function(v) s %in% v, logical(1))
    data.frame(Cohort = co, System = s, n_genes = sum(k), r = if (sum(k) >= 5) spear(delta[k], rho[k]) else NA_real_) }))
  sig <- fdr < .05
  SHARE[[co]] <- data.frame(Cohort = co, n_sig = sum(sig), n_same = sum(sig & sign(delta) == sign(rho)),
                            share_same = if (sum(sig)) mean((sign(delta) == sign(rho))[sig]) else NA_real_)
}
GENE <- do.call(rbind, GENE); SYS <- do.call(rbind, SYS); OVR <- do.call(rbind, OVR); SHARE <- do.call(rbind, SHARE)
NULLS <- do.call(rbind, NULLS); rownames(OVR) <- NULL

## ---- pooled ASD (Fisher z; SE from the permutation null, mapped to the z scale) -------
pool_fz <- function(d, label) { if (nrow(d) < 1) return(NULL)
  z <- atanh(d$r_overall); se <- d$null_sd / (1 - d$null_mean^2)        # delta-method SE on the Fisher z scale
  w <- 1 / se^2; zp <- sum(w * z) / sum(w); sp <- sqrt(1 / sum(w))
  data.frame(Pool = label, k = nrow(d), Cohorts = paste(d$Cohort, collapse = "; "),
             r_pooled = tanh(zp), CI_low = tanh(zp - 1.96 * sp), CI_high = tanh(zp + 1.96 * sp),
             p = 2 * pnorm(-abs(zp / sp)), Q = sum(w * (z - zp)^2),
             p_Q = if (nrow(d) > 1) pchisq(sum(w * (z - zp)^2), nrow(d) - 1, lower.tail = FALSE) else NA_real_) }
POOL <- rbind(pool_fz(OVR[OVR$Role == "ASD validation", ], "ASD validation (GSE42133 + GSE6575)"),
              pool_fz(OVR[grepl("^ASD (discovery|validation)$", OVR$Role), ], "All ASD (four cohorts)"),
              pool_fz(OVR[OVR$Role == "Other disease", ], "Other diseases"))
SIGN <- with(OVR, table(ASD = grepl("^ASD", Role), Positive = r_overall > 0))
SIGN_P <- if (all(dim(SIGN) == 2)) fisher.test(SIGN)$p.value else NA_real_
message("\nOverall alignment and permutation test:")
print(OVR[, c("Cohort", "r_overall", "null_q025", "null_q975", "p_perm_two_sided", "r_adjusted_for_AIPA_H", "p_perm_adjusted", "AIPA_H_g", "PASS_validation")], digits = 2)
message("\nCohort-level sign test (positive r in ASD vs other diseases), Fisher p = ", signif(SIGN_P, 3)); print(SIGN)
message("\nPooled:"); print(POOL[, c("Pool", "k", "r_pooled", "CI_low", "CI_high", "p", "p_Q")], digits = 2)

## ---- figure ------------------------------------------------------------------------------
ord <- COHORTS$Cohort
ROLE_COL <- c(`ASD discovery` = "#6A3D9A", `ASD validation` = "#d0453a", `ASD supplement` = "#B07AA1", `Other disease` = "#555555")
th <- theme_minimal(base_size = 13) + theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"),
                                            plot.title.position = "plot", plot.subtitle = element_text(colour = "grey35"))
SYS$Cohort <- factor(SYS$Cohort, rev(ord)); SYS$Sys <- factor(SYS_LAB[SYS$System], SYS_LAB)
pA <- ggplot(SYS, aes(Sys, Cohort, fill = r)) + geom_tile(colour = "white") +
  geom_text(aes(label = ifelse(is.na(r), "", sub("^(-?)0", "\\1", sprintf("%.2f", r)))), size = 3.2) +
  scale_fill_gradient2(low = "#C0582F", mid = "white", high = "#2E5E9A", limits = c(-1, 1), na.value = "grey90", name = "Spearman r") +
  scale_x_discrete(position = "top") +
  labs(title = "A  Disease shift versus AIPA-H association, per cofactor system",
       subtitle = "Spearman r across genes of Delta (log2 disease - Control) vs rho (gene ~ AIPA-H, disease samples); grey = fewer than 5 genes",
       x = NULL, y = NULL) + th + theme(panel.grid = element_blank())

OVR$Cohort <- factor(OVR$Cohort, ord)
pB <- ggplot(OVR, aes(AIPA_H_g, r_overall, colour = Role)) +
  annotate("rect", xmin = 0, xmax = Inf, ymin = 0, ymax = Inf, fill = "#6A3D9A", alpha = .06) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey55") + geom_vline(xintercept = 0, linetype = "dashed", colour = "grey55") +
  geom_point(size = 3.5) + geom_text(aes(label = Cohort), vjust = -1, size = 3.3, show.legend = FALSE) +
  scale_colour_manual(values = ROLE_COL, name = NULL) + coord_cartesian(ylim = c(-1, 1.1), clip = "off") +
  scale_x_continuous(expand = expansion(mult = c(.12, .3))) +
  labs(title = "B  AIPA-H displacement vs overall alignment", x = "AIPA-H displacement (Hedges g, disease - Control)",
       y = "Overall alignment (Spearman r, Delta vs rho)") + th + theme(legend.position = "bottom")

NULLS$Cohort <- factor(NULLS$Cohort, rev(ord)); OVR2 <- OVR; OVR2$Cohort <- factor(OVR2$Cohort, rev(ord))
pD <- ggplot() + geom_vline(xintercept = 0, colour = "grey55") +
  geom_violin(data = NULLS, aes(r_null, Cohort), fill = "grey85", colour = NA, scale = "width", width = .8) +
  geom_point(data = OVR2, aes(r_overall, Cohort, colour = Role), size = 4) +
  geom_text(data = OVR2, aes(r_overall, Cohort, label = sprintf("r = %+.2f, p = %s", r_overall,
            ifelse(p_perm_two_sided < .001, "<0.001", sprintf("%.3f", p_perm_two_sided)))), vjust = -1.1, size = 3.3) +
  scale_colour_manual(values = ROLE_COL, guide = "none") + coord_cartesian(xlim = c(-1, 1)) +
  labs(title = "D  Permutation test of the overall alignment",
       subtitle = paste0("Grey = null from ", N_PERM, " shuffles of disease / control labels (gene-gene correlation kept); point = observed"),
       x = "Overall alignment r", y = NULL) + th

SHARE$Cohort <- factor(SHARE$Cohort, rev(ord))
pC <- ggplot(SHARE, aes(share_same, Cohort)) + geom_col(fill = "#2E5E9A", width = .7) +
  geom_vline(xintercept = .5, linetype = "dashed", colour = "grey40") +
  geom_text(aes(x = 1.02, label = paste0(n_same, "/", n_sig)), hjust = 0, size = 3.3) +
  scale_x_continuous(labels = function(x) paste0(100 * x, "%"), limits = c(0, 1.15), breaks = c(0, .5, 1)) +
  labs(title = "C  AIPA-significant genes (FDR < 0.05)", subtitle = "Share with the same sign of Delta and rho",
       x = "Share of genes", y = NULL) + th

fig <- pA / (pB | pC) / pD + plot_layout(heights = c(1.1, 1.2, 1.1)) +
  plot_annotation(caption = paste0("Delta from Gene_Disease_vs_Control; rho from Sample_Cofactor_Scores (gene z-scores) vs AIPA-H in disease samples. ",
                                   "Correlations across genes are descriptive; the permutation test (D) accounts for gene-gene dependence.\n",
                                   "ASD validation PASS (prespecified): r > 0 and permutation p < 0.05. GSE18123 GPL570 and GPL6244 are two platform arms of one study."),
                  theme = theme(plot.caption = element_text(hjust = 0, colour = "grey35", size = 9.5)))
ggsave(file.path(out_dir, "AIPA_Alignment_Replication_v1.png"), fig, width = 15, height = 17, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "AIPA_Alignment_Replication_v1.pdf"), fig, width = 15, height = 17,
       device = if (capabilities("cairo")) cairo_pdf else "pdf")

wb <- createWorkbook()
for (nm in names(L <- list(Overall_Permutation = OVR, Pooled_ASD = POOL,
                        Cohort_sign_test = data.frame(as.data.frame.matrix(SIGN), Fisher_p = SIGN_P, check.names = FALSE), Per_System = SYS, AIPA_sig_share = SHARE, Gene_level = GENE))) {
  addWorksheet(wb, nm); writeData(wb, nm, L[[nm]]) }
saveWorkbook(wb, file.path(out_dir, "AIPA_Alignment_Replication_v1.xlsx"), overwrite = TRUE)
message("\nSaved: ", out_dir)
