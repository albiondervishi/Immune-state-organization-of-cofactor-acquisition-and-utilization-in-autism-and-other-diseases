# =============================================================================
# FigureS_ASD_4Cohorts_PoleContrast_Delta_v5.R
#
# v5: both pooled columns count the MAJORITY direction across the four cohorts:
#     number = max(cohorts positive, cohorts negative) / 4, so a 2-2 split reads "2/4"
#     (cohort values that round to 0.00 count as neither sign).
#     AIPA-P colour = pooled g (unchanged); +/- colour = majority sign, white for a tie.
#
# v4: a pooled value that rounds to 0.00 is printed "0.00" (white), not "0/4".
#     Agreement tests added (sheet Agreement_tests, printed to console):
#       - number of layers with 4/4 sign agreement vs a permutation null
#         (cofactor labels shuffled within layer type, independently per cohort;
#          5000 permutations)
#       - pairwise Spearman rho of the 86-layer profiles between cohorts, same null
#       - sign match of each external cohort with the discovery mean (GSE18123 arms)
#     done for the pole contrast g and for Delta.
#
# v3: both pooled columns show agreement as a count ("3/4", "4/4"):
#   Pooled AIPA-P: number = cohorts whose pole contrast g has the sign of the pooled g;
#                  colour = pooled g; border = pooled BH-FDR q < 0.05
#   Pooled +/-   : number = cohorts whose Delta has the sign of the mean Delta;
#                  colour = sign of the mean Delta; border = 4/4
#   0.00 buffer: a cohort value that rounds to 0.00 counts as neither sign, and a pooled
#   value that rounds to 0.00 is shown white with "0/4".
#
# v2: the pooled column is split in two:
#   "Pooled AIPA-P" = pooled CD4 pole contrast (AIPA-pole alignment), Hedges' g, number + colour,
#                     border = pooled BH-FDR q < 0.05
#   "Pooled +/-"    = pooled Delta (mean of the four cohort Deltas, ASD - controls), number;
#                     colour = direction only (blue positive, orange negative,
#                     white when it rounds to 0.00 = buffer); border = same sign in all four cohorts
#
# Supplementary figure: Figure 7 layout, ASD only, four cohorts
#   GSE18123 GPL570, GSE18123 GPL6244 (discovery; two platform arms of one study),
#   GSE42133 (GPL10558), GSE6575 (GPL570) (external), + pooled column.
#
#  A  Five layers (CAS, CPS, CUS, CRS, CUSG) x 19 cofactors x cohorts
#     NUMBER = Delta = mean log2 difference of the layer's genes (ASD - controls);
#              CUSG: CUSG_ASD - CUSG_controls            (identical code to Figure 7)
#     COLOUR = CD4 pole contrast in ASD children, Hedges' g,
#              TH1/Tfh/FOXP3+ Treg/Tr1-like minus TH2/TH17 (pole = column Pole of the
#              v5 workbook; identical to the workbook sheet Pole_Comparisons)
#     BORDER = pole contrast Wilcoxon p, BH-FDR q < 0.05 within cohort (all layers)
#     POOLED column: COLOUR = fixed-effect pooled g over the four cohorts;
#              NUMBER = how many cohorts share the sign of the pooled g;
#              BORDER = pooled p, BH-FDR q < 0.05
#  B  Pole contrast in ASD vs in controls (controls split by the same dominant-
#     subtype rule), per cohort; each point = one cofactor layer; Pearson r
#
# Layer scores per child: sheet Sample_Cofactor_Scores, columns "<system>_<layer>";
#   CUSG per child = (CAS + CPS) / 2 - CUS.
# INPUT : the four v5 workbooks (searched in COF_ROOT and the cohort folders)
# OUTPUT: COF_ROOT/FigureS_ASD_4Cohorts_v1/  (pdf, png, tiff + source-data xlsx)
# =============================================================================
suppressPackageStartupMessages({ library(readxl); library(dplyr); library(tidyr); library(ggplot2); library(patchwork) })

COF_ROOT <- Sys.getenv("COF_ROOT", path.expand("~/Desktop/TAO/Cofactors/Chat GPT Cofactors /Data_Excel_v5"))
OUT_DIR <- file.path(COF_ROOT, "FigureS_ASD_4Cohorts_v5")
TAG <- "v5"
Q_CUT <- 0.05
LIM <- 1.2
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
SEARCH_DIRS <- unique(c(COF_ROOT, path.expand("~/Desktop/TAO/GSE42133"), path.expand("~/Desktop/TAO/GSE6576"),
                        path.expand("~/Desktop/TAO/Cofactors")))

cohort_files <- c("GSE18123 GPL570" = "GSE18123_GPL570", "GSE18123 GPL6244" = "GSE18123_GPL6244",
                  "GSE42133" = "GSE42133", "GSE6575" = "GSE6575")
coh_lv <- c(names(cohort_files), "Pooled_g", "Pooled_delta")
coh_short <- setNames(c("18123\n570", "18123\n6244", "42133", "6575", "Pooled\nAIPA-P", "Pooled\n+/−"), coh_lv)
find_wb <- function(cid) {
  fn <- paste0("Cofactor_Architecture_", cid, "_v5_0.xlsx")
  for (d in SEARCH_DIRS[dir.exists(SEARCH_DIRS)]) {
    p <- file.path(d, fn); if (file.exists(p)) return(p)
    h <- list.files(d, pattern = paste0("^", gsub(".", "\\.", fn, fixed = TRUE), "$"), recursive = TRUE, full.names = TRUE)
    h <- h[!grepl("~\\$", basename(h))]; if (length(h)) return(h[1]) }
  stop("Missing workbook: ", fn) }
wb <- sapply(cohort_files, find_wb)
message("Workbooks used:"); for (k in names(wb)) message("  ", k, ": ", wb[[k]])

cof_full <- c("Thiamine (B1)", "Riboflavin (B2)", "Niacin / NAD (B3)", "Pantothenate / CoA (B5)",
  "Vitamin B6", "Biotin (B7)", "Folate (B9)", "Vitamin B12", "Vitamin A", "Vitamin C", "Vitamin D",
  "Vitamin E", "Vitamin K1/K2", "Copper", "Iron", "Magnesium", "Manganese", "Selenium", "Zinc")
cof_short <- setNames(c("B1", "B2", "B3 / NAD", "B5 / CoA", "B6", "B7", "B9 / Folate", "B12",
  "Vit A", "Vit C", "Vit D", "Vit E", "Vit K", "Copper", "Iron", "Magnesium", "Manganese",
  "Selenium", "Zinc"), cof_full)
grp_lv <- c("B vitamins", "Vitamins\nA, C–E, K", "Minerals")
grp_of <- setNames(c(rep(grp_lv[1], 8), rep(grp_lv[2], 5), rep(grp_lv[3], 6)), unname(cof_short))
layer_lv <- c("CAS", "CPS", "CUS", "CRS", "CUSG")
layer_name <- c(CAS = "Acquisition (CAS)", CPS = "Processing (CPS)", CUS = "Utilization (CUS)",
                CRS = "Recycling / export (CRS)", CUSG = "Utilization-supply gap (CUSG)")
sys_of <- c("Thiamine (B1)" = "Vitamin B1 (Thiamine)", "Riboflavin (B2)" = "Vitamin B2 (Riboflavin)",
  "Niacin / NAD (B3)" = "Vitamin B3 / NAD", "Pantothenate / CoA (B5)" = "Vitamin B5 / CoA",
  "Vitamin B6" = "Vitamin B6", "Biotin (B7)" = "Vitamin B7 (Biotin)", "Folate (B9)" = "Vitamin B9 (Folate)",
  "Vitamin B12" = "Vitamin B12", "Vitamin A" = "Vitamin A", "Vitamin C" = "Vitamin C", "Vitamin D" = "Vitamin D",
  "Vitamin E" = "Vitamin E", "Vitamin K1/K2" = "Vitamin K1/K2", "Copper" = "Copper", "Iron" = "Iron",
  "Magnesium" = "Magnesium", "Manganese" = "Manganese", "Selenium" = "Selenium", "Zinc" = "Zinc")
POLE_A <- "TH1/Tfh/FOXP3-Treg/Tr1-like"; POLE_B <- "TH2/TH17"
Z6 <- c("TH1_z", "Tr1_like_z", "Tfh_z", "TH2_z", "FOXP3_Treg_z", "TH17_z")

hedges <- function(a, b) { a <- a[is.finite(a)]; b <- b[is.finite(b)]; na <- length(a); nb <- length(b)
  if (na < 3 || nb < 3) return(c(g = NA, se = NA, p = NA))
  sp <- sqrt(((na - 1) * var(a) + (nb - 1) * var(b)) / (na + nb - 2)); J <- 1 - 3 / (4 * (na + nb) - 9)
  g <- J * (mean(a) - mean(b)) / sp
  c(g = g, se = sqrt((na + nb) / (na * nb) + g^2 / (2 * (na + nb))), p = suppressWarnings(wilcox.test(a, b)$p.value)) }

## ---- per cohort: Delta (as Figure 7) and pole contrasts in ASD and in controls ----
PC <- list(); MEANS <- list()
for (lab in names(cohort_files)) {
  g <- read_excel(wb[[lab]], sheet = "Gene_Disease_vs_Control")
  mcol <- setdiff(grep("^Mean_", names(g), value = TRUE), "Mean_Control")[1]
  gl <- g %>% dplyr::transmute(GeneSymbol, Layers, m_ctl = as.numeric(Mean_Control), m_pat = as.numeric(.data[[mcol]])) %>%
    separate_rows(Layers, sep = ";\\s*") %>%
    tidyr::separate(Layers, into = c("System", "Layer"), sep = ":(?=[^:]+$)") %>%
    dplyr::mutate(System = trimws(System), Layer = trimws(Layer)) %>% dplyr::filter(is.finite(m_ctl), is.finite(m_pat))
  lm <- gl %>% dplyr::group_by(System, Layer) %>% dplyr::summarise(n_genes = n(), m_pat = mean(m_pat), m_ctl = mean(m_ctl), .groups = "drop")
  cusg <- lm %>% dplyr::filter(Layer %in% c("CAS", "CPS", "CUS")) %>% dplyr::select(System, Layer, m_pat, m_ctl) %>%
    pivot_wider(names_from = Layer, values_from = c(m_pat, m_ctl)) %>%
    dplyr::filter(is.finite(m_pat_CAS), is.finite(m_pat_CPS), is.finite(m_pat_CUS)) %>%
    dplyr::transmute(System, Layer = "CUSG", n_genes = NA_integer_,
              m_pat = (m_pat_CAS + m_pat_CPS) / 2 - m_pat_CUS, m_ctl = (m_ctl_CAS + m_ctl_CPS) / 2 - m_ctl_CUS)
  MEANS[[lab]] <- bind_rows(lm, cusg) %>% dplyr::mutate(Cohort = lab, delta = m_pat - m_ctl)

  S <- as.data.frame(read_excel(wb[[lab]], sheet = "Sample_Cofactor_Scores"))
  isC <- S$Group2 == "Control"
  ## controls split by the same dominant-subtype rule as the ASD poles
  win <- Z6[max.col(as.matrix(S[, Z6]), ties.method = "first")]
  pole <- ifelse(isC, ifelse(win %in% c("TH2_z", "TH17_z"), POLE_B, POLE_A), S$Pole)
  for (sys in unname(sys_of)) {
    for (L in layer_lv) {
      v <- if (L == "CUSG") {
        cc <- paste0(sys, "_", c("CAS", "CPS", "CUS")); if (!all(cc %in% names(S))) next
        (S[[cc[1]]] + S[[cc[2]]]) / 2 - S[[cc[3]]]
      } else { cc <- paste0(sys, "_", L); if (!cc %in% names(S)) next; S[[cc]] }
      hp <- hedges(v[!isC & pole == POLE_A], v[!isC & pole == POLE_B])
      hc <- hedges(v[isC & pole == POLE_A], v[isC & pole == POLE_B])
      PC[[length(PC) + 1]] <- data.frame(Cohort = lab, System = sys, Layer = L,
        n_A = sum(!isC & pole == POLE_A), n_B = sum(!isC & pole == POLE_B),
        g_pat = hp[["g"]], se_pat = hp[["se"]], p_pat = hp[["p"]],
        n_ctl_A = sum(isC & pole == POLE_A), n_ctl_B = sum(isC & pole == POLE_B), g_ctl = hc[["g"]], p_ctl = hc[["p"]])
    }
  }
}
PC <- bind_rows(PC) %>% dplyr::group_by(Cohort) %>% dplyr::mutate(q_pat = p.adjust(p_pat, "BH"), q_ctl = p.adjust(p_ctl, "BH")) %>% ungroup()
MEANS <- bind_rows(MEANS)
pcm <- PC %>% dplyr::left_join(MEANS %>% dplyr::select(Cohort, System, Layer, n_genes, m_pat, m_ctl, delta), by = c("Cohort", "System", "Layer")) %>%
  dplyr::mutate(Cofactor = names(sys_of)[match(System, sys_of)])

## ---- pooled column (fixed effect over the four cohorts) ----
POOL <- pcm %>% dplyr::filter(is.finite(g_pat), is.finite(se_pat)) %>% dplyr::group_by(Cofactor, System, Layer) %>%
  dplyr::summarise(k = n(), g = sum(g_pat / se_pat^2) / sum(1 / se_pat^2), se = sqrt(1 / sum(1 / se_pat^2)),
            n_same = max(sum(round(g_pat, 2) > 0), sum(round(g_pat, 2) < 0)),
            Q = sum((g_pat - sum(g_pat / se_pat^2) / sum(1 / se_pat^2))^2 / se_pat^2), .groups = "drop") %>%
  dplyr::mutate(p = 2 * pnorm(-abs(g / se)), q = p.adjust(p, "BH"),
         p_Q = ifelse(k > 1, pchisq(Q, k - 1, lower.tail = FALSE), NA_real_))
DPOOL <- pcm %>% dplyr::filter(is.finite(delta)) %>% dplyr::group_by(Cofactor, System, Layer) %>%
  dplyr::summarise(k_delta = dplyr::n(), delta_mean = mean(delta),
                   n_pos = sum(round(delta, 2) > 0), n_neg = sum(round(delta, 2) < 0),
                   .groups = "drop") %>%
  dplyr::mutate(n_delta_same = pmax(n_pos, n_neg), delta_major = sign(n_pos - n_neg)) %>%
  dplyr::mutate(delta_same_sign = k_delta == 4 & n_delta_same == 4)
POOL <- POOL %>% dplyr::left_join(DPOOL, by = c("Cofactor", "System", "Layer"))
message("Pooled pole contrast, BH q < 0.05: ", sum(POOL$q < Q_CUT), " of ", nrow(POOL), " cofactor layers; ",
        "same sign in all four cohorts: ", sum(POOL$n_same == POOL$k & POOL$k == 4))

## ---- agreement tests: is the cross-cohort match beyond chance? ----
set.seed(20261114); N_PERM_AGREE <- 5000
agree_tests <- function(var) {
  W <- pcm %>% dplyr::select(Cohort, Cofactor, Layer, v = dplyr::all_of(var)) %>%
    tidyr::pivot_wider(names_from = Cohort, values_from = v) %>% as.data.frame()
  W <- W[stats::complete.cases(W[, names(cohort_files)]), ]
  M <- as.matrix(W[, names(cohort_files)]); lay <- W$Layer
  n44 <- function(X) { S <- sign(round(X, 2)); m <- sign(round(rowMeans(X), 2))
    sum(rowSums(S == m & S != 0) == ncol(X)) }
  shuf <- function(x) { for (L in unique(lay)) { i <- which(lay == L); x[i] <- x[i[sample.int(length(i))]] }; x }
  obs <- n44(M)
  nul <- replicate(N_PERM_AGREE, { X <- M; for (j in 2:ncol(X)) X[, j] <- shuf(X[, j]); n44(X) })
  out <- data.frame(Measure = var, Test = "Layers with 4/4 sign agreement", Estimate = obs,
                    Null_mean = mean(nul), Null_q95 = unname(quantile(nul, .95)),
                    p_perm = (1 + sum(nul >= obs)) / (N_PERM_AGREE + 1), n_layers = nrow(M))
  pr <- t(combn(names(cohort_files), 2))
  for (i in seq_len(nrow(pr))) {
    a <- M[, pr[i, 1]]; b <- M[, pr[i, 2]]; r <- cor(a, b, method = "spearman")
    nr <- replicate(2000, cor(a, shuf(b), method = "spearman"))
    out <- rbind(out, data.frame(Measure = var, Test = paste0("Spearman rho: ", pr[i, 1], " vs ", pr[i, 2]), Estimate = r,
                                 Null_mean = mean(nr), Null_q95 = unname(quantile(abs(nr), .95)),
                                 p_perm = (1 + sum(abs(nr) >= abs(r))) / 2001, n_layers = nrow(M))) }
  disc <- sign(round(rowMeans(M[, 1:2]), 2))
  for (e in names(cohort_files)[3:4]) { s <- sign(round(M[, e], 2)); ok <- disc != 0 & s != 0
    out <- rbind(out, data.frame(Measure = var, Test = paste0("Sign match with discovery: ", e), Estimate = mean(s[ok] == disc[ok]),
                                 Null_mean = .5, Null_q95 = NA_real_, p_perm = binom.test(sum(s[ok] == disc[ok]), sum(ok))$p.value,
                                 n_layers = sum(ok))) }
  out }
AGREE <- rbind(agree_tests("g_pat"), agree_tests("delta"))
AGREE$Measure <- ifelse(AGREE$Measure == "g_pat", "Pole contrast g (AIPA-P)", "Delta (ASD - controls)")
message("\nAgreement across the four ASD cohorts:"); print(AGREE, digits = 3, row.names = FALSE)
message("Note: the sign-match binomial p treats layers as independent (optimistic); the permutation p does not.")

## source data
srcA <- bind_rows(
  pcm %>% dplyr::transmute(Cohort, Cofactor, Layer, n_genes, mean_log2_ASD = m_pat, mean_log2_controls = m_ctl, Delta = delta,
                    n_pole_TH1like = n_A, n_pole_TH2TH17 = n_B, g_pole_ASD = g_pat, q_pole_ASD = q_pat,
                    g_pole_controls = g_ctl, q_pole_controls = q_ctl),
  POOL %>% dplyr::transmute(Cohort = "Pooled (fixed effect)", Cofactor, Layer, g_pole_ASD = g, q_pole_ASD = q,
                     k_cohorts = k, n_same_sign = n_same, Heterogeneity_p = p_Q,
                     Delta = delta_mean, n_Delta_same_sign = n_delta_same, Delta_same_sign_all4 = delta_same_sign)) %>%
  dplyr::arrange(factor(Layer, levels = layer_lv), factor(Cofactor, levels = cof_full))
if (requireNamespace("writexl", quietly = TRUE)) {
  writexl::write_xlsx(list(FigureS_ASD_A = srcA %>% dplyr::mutate(across(where(is.numeric), ~ signif(.x, 4))),
                           Agreement_tests = AGREE),
                      file.path(OUT_DIR, paste0("SourceData_FigureS_ASD_4Cohorts_", TAG, ".xlsx")))
} else write.csv(srcA, file.path(OUT_DIR, paste0("SourceData_FigureS_ASD_4Cohorts_", TAG, ".csv")), row.names = FALSE)

# ---- shared style ----
FS_TILE <- 5.8          # tile text, pt (print 18 cm wide)
th <- theme_minimal(base_size = 7) +
  theme(panel.grid = element_blank(),
        plot.title = element_text(face = "bold", size = 8.5, margin = margin(b = 1)),
        plot.subtitle = element_text(size = 6.4, color = "grey30", margin = margin(b = 2)),
        strip.text.x = element_text(face = "bold", size = 7.2),
        strip.text.y.left = element_text(face = "bold", size = 6.3, angle = 90, lineheight = .9),
        strip.placement = "outside",
        axis.text.x.top = element_text(size = 6.3, angle = 45, hjust = 0, vjust = 0, color = "grey10"),
        axis.text.y = element_text(size = 6.5, color = "grey10"),
        panel.spacing.x = unit(7, "pt"), panel.spacing.y = unit(3, "pt"),
        legend.title = element_text(size = 6.6, face = "bold"), legend.text = element_text(size = 6.3),
        plot.margin = margin(3, 4, 3, 4))
fill_scale <- function(show_leg)
  scale_fill_gradient2(low = "#B45432", mid = "white", high = "#24588D", midpoint = 0,
                       limits = c(-LIM, LIM), oob = scales::squish, na.value = "grey93",
                       breaks = c(-1, -.5, 0, .5, 1), name = "Colour: pole contrast in patients\n(Hedges' g)",
                       guide = if (show_leg) guide_colorbar(barwidth = unit(80, "pt"), barheight = unit(5, "pt"),
                                                            title.vjust = .9) else "none")
fmt <- function(x) {                     # true minus sign; -0.00 shown as 0.00
  s <- sprintf("%.2f", round(x, 2)); s[s == "-0.00"] <- "0.00"
  ifelse(is.finite(x), sub("^-", "−", s), "")
}


# ============================================================================
# Panel A: Delta number, ASD pole-contrast colour, 5 layers, 4 cohorts + pooled
# ============================================================================
dA <- bind_rows(
  pcm %>% dplyr::transmute(Layer, Cof = unname(cof_short[Cofactor]), Cohort, g = g_pat, q = q_pat, lab = fmt(delta)),
  POOL %>% dplyr::transmute(Layer, Cof = unname(cof_short[Cofactor]), Cohort = "Pooled_g", g, q, lab = paste0(n_same, "/", k)),
  ## direction-only colour: +/-0.6 on the same scale; rounds to 0.00 -> white (buffer)
  POOL %>% dplyr::transmute(Layer, Cof = unname(cof_short[Cofactor]), Cohort = "Pooled_delta",
                            g = ifelse(!is.finite(delta_mean), NA_real_, .6 * delta_major),
                            q = ifelse(delta_same_sign %in% TRUE, 0, 1), lab = paste0(n_delta_same, "/", k_delta))) %>%
  complete(Layer = layer_lv, Cof = unname(cof_short), Cohort = coh_lv) %>%
  dplyr::mutate(Layer = factor(Layer, levels = layer_lv, labels = layer_name[layer_lv]),
         Cof = factor(Cof, levels = rev(unname(cof_short))),
         Grp = factor(grp_of[as.character(Cof)], levels = grp_lv),
         Cohort = factor(coh_short[as.character(Cohort)], levels = unname(coh_short)),
         sig = is.finite(q) & q < Q_CUT,
         lab = ifelse(is.na(lab), "", lab))

delta_heat <- function(layers) {
  d <- dA %>% dplyr::filter(Layer %in% layer_name[layers]) %>% dplyr::mutate(Layer = droplevels(Layer))
  ggplot(d, aes(Cohort, Cof, fill = g)) +
    geom_tile(color = "white", linewidth = .35) +
    geom_vline(xintercept = 4.5, color = "grey35", linewidth = .4) +
    geom_tile(data = d %>% dplyr::filter(sig), fill = NA, color = "black", linewidth = .45, width = .92, height = .88) +
    geom_text(aes(label = lab, color = is.finite(g) & abs(g) > .75 * LIM), size = FS_TILE / .pt, show.legend = FALSE) +
    facet_grid(Grp ~ Layer, scales = "free_y", space = "free_y", switch = "y") +
    fill_scale(FALSE) + scale_color_manual(values = c(`TRUE` = "white", `FALSE` = "grey10")) +
    scale_x_discrete(position = "top") + labs(x = NULL, y = NULL) + th +
    theme(axis.text.x.top = element_text(size = 6, angle = 0, hjust = .5, vjust = 0, lineheight = .85, color = "grey10"))
}
# colour legend as its own small plot (fills the free slot next to CRS | CUSG)
leg_plot <- ggplot(data.frame(x = 1, y = 1, g = 0), aes(x, y, fill = g)) + geom_tile() +
  fill_scale(TRUE) + theme_void(base_size = 7) +
  guides(fill = guide_colorbar(direction = "horizontal", title.position = "top",
                               barwidth = unit(95, "pt"), barheight = unit(6, "pt"))) +
  theme(legend.position = "inside", legend.position.inside = c(.5, .55), legend.direction = "horizontal",
        legend.title = element_text(size = 6.6, face = "bold"), legend.text = element_text(size = 6.3))
leg_txt <- ggplot() + theme_void() +
  annotate("text", x = 0, y = 1, hjust = 0, vjust = 1, size = 6.3 / .pt, lineheight = 1.05,
           label = paste0("Number: Delta (ASD − controls),\nmean log2 difference of the layer's genes;\n",
                          "for CUSG: CUSG ASD − CUSG controls.\n",
                          "Pooled: cohorts in the majority direction\n(2/4 = 2-2 split; 0.00 counts as neither sign).\nAIPA-P colour = pooled g.\n+/− colour = majority sign (white = tie);\nborder = 4/4.\n",
                          "Other borders: BH-FDR q < 0.05\n(within cohort; pooled across layers).\n",
                          "Grey: layer not defined.")) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), clip = "off")
legend_slot <- (leg_plot / leg_txt) + plot_layout(heights = c(1, 1.2))


pA <- (delta_heat(c("CAS", "CPS", "CUS")) / (delta_heat(c("CRS", "CUSG")) + legend_slot + plot_layout(widths = c(2, 1)))) +
  plot_layout(heights = c(1, 1))

# ============================================================================
# Panel B: pole contrast in ASD vs in controls, per cohort
# ============================================================================
pcs <- pcm %>% dplyr::filter(is.finite(g_pat), is.finite(g_ctl)) %>%
  dplyr::mutate(Cohort = factor(Cohort, levels = names(cohort_files)), Layer = factor(Layer, levels = layer_lv))
rlab <- pcs %>% dplyr::group_by(Cohort) %>% dplyr::summarise(r = cor(g_ctl, g_pat), nA = n_ctl_A[1], nB = n_ctl_B[1], .groups = "drop") %>%
  dplyr::mutate(lab = sub("-", "−", sprintf("r = %.2f", r)), lab2 = sprintf("controls %d / %d", nA, nB))
pB <- ggplot(pcs, aes(g_ctl, g_pat)) +
  geom_hline(yintercept = 0, color = "grey88", linewidth = .25) + geom_vline(xintercept = 0, color = "grey88", linewidth = .25) +
  geom_abline(slope = 1, intercept = 0, linetype = "22", color = "grey45", linewidth = .3) +
  geom_point(aes(color = Layer), size = .6, alpha = .8) +
  geom_text(data = rlab, aes(x = -2.2, y = 2.2, label = lab), hjust = 0, vjust = 1, size = 6 / .pt) +
  geom_text(data = rlab, aes(x = 2.2, y = -2.2, label = lab2), hjust = 1, vjust = 0, size = 5.2 / .pt, color = "grey40") +
  facet_wrap(~ Cohort, nrow = 1) +
  scale_color_manual(values = c(CAS = "#4C9F70", CPS = "#9CC9A9", CUS = "#C8553D", CRS = "#7570B3", CUSG = "#222222"),
                     breaks = layer_lv, name = NULL, drop = FALSE) +
  coord_equal(xlim = c(-2.4, 2.4), ylim = c(-2.4, 2.4)) +
  scale_x_continuous(breaks = c(-2, 0, 2)) + scale_y_continuous(breaks = c(-2, 0, 2)) +
  labs(x = "Pole contrast in controls (g; TH1-like / TH17-TH2 split by the same rule)", y = "In ASD (g)") +
  theme_minimal(base_size = 7) +
  theme(panel.grid.major = element_line(color = "grey95", linewidth = .2), panel.grid.minor = element_blank(),
        panel.border = element_rect(fill = NA, color = "grey85", linewidth = .3), strip.text = element_text(face = "bold", size = 6.8),
        axis.text = element_text(size = 6), axis.title = element_text(size = 6.6), legend.position = "bottom",
        legend.text = element_text(size = 6.4), legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(2, "pt"),
        plot.margin = margin(0, 4, 0, 4)) +
  guides(color = guide_legend(nrow = 1, override.aes = list(size = 1.8)))

title_A <- ggplot() + theme_void() +
  labs(title = "A  ASD cohorts: Delta (number) and CD4 pole contrast in ASD (colour) per cofactor layer",
       subtitle = "GSE18123 GPL570, GPL6244 (discovery, one study); GSE42133, GSE6575 (external). Pooled: fixed effect over the four") +
  theme(plot.title = element_text(face = "bold", size = 8.5, margin = margin(b = 1)), plot.subtitle = element_text(size = 6.4, color = "grey30"))
title_B <- ggplot() + theme_void() +
  labs(title = "B  Pole contrast in ASD vs in controls",
       subtitle = "Each point = one cofactor layer of one cofactor; dashed = identity; r = Pearson") +
  theme(plot.title = element_text(face = "bold", size = 8.5, margin = margin(b = 1)), plot.subtitle = element_text(size = 6.4, color = "grey30"))

figS <- (title_A / pA / title_B / pB) + plot_layout(heights = c(.04, 1.62, .05, .34)) &
  theme(plot.background = element_rect(fill = "white", color = NA))

W <- 18
save3 <- function(p, base, h) {
  ggsave(paste0(base, ".pdf"), p, width = W, height = h, units = "cm", device = "pdf", useDingbats = FALSE)
  ggsave(paste0(base, ".png"), p, width = W, height = h, units = "cm", dpi = 600, bg = "white")
  ggsave(paste0(base, ".tiff"), p, width = W, height = h, units = "cm", dpi = 600, bg = "white", compression = "lzw")
  cat("Saved", basename(base), "\n") }
save3(figS, file.path(OUT_DIR, paste0("FigureS_ASD_4Cohorts_Delta_PoleContrast_", TAG)), 24)
cat("Written to", OUT_DIR, "\n")
