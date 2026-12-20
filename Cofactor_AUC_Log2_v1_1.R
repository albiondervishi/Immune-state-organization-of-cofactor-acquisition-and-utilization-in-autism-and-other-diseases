# =============================================================================
# Cofactor_AUC_Log2_v1_1.R
# v1.1: figure = AUC heatmap only (rank-based effect size per cofactor layer); burden panel removed.
#
# Patients vs healthy controls on LOG2 EXPRESSION, without AIPA-H adjustment.
#
#  1. Per-sample log2 expression per gene is reconstructed from the v5.0 workbook:
#     the gene columns in Sample_Cofactor_Scores are linear rescalings of log2
#     expression, so log2 = Mean_Control + SD_Control * (z - mean(z_controls)) / sd(z_controls),
#     with Mean_Control / SD_Control from sheet Gene_Disease_vs_Control (exact; checked).
#  2. Layer value per sample = mean log2 expression of the layer's genes
#     (Layers column of Gene_Disease_vs_Control); CUSG = (CAS + CPS)/2 - CUS.
#  3. AUC patients vs controls (DeLong 95% CI and p; BH-FDR within cohort).
#     AUC > 0.5: higher in patients; < 0.5: lower in patients.
#  4. Healthy reference range = control mean +/- 1.96 SD (controls scored leave-one-out):
#     sensitivity = % patients outside, specificity = % controls inside; burden per sample.
#  5. Comparison with the AIPA-H-adjusted run (Cofactor_ReferenceInterval_AUC_v1_1), if present.
#
# OUTPUT: Data_Excel_v5/Cofactor_AUC_Log2_v1_0/
# =============================================================================
suppressPackageStartupMessages({
  library(readxl); library(dplyr); library(tidyr); library(ggplot2); library(patchwork); library(pROC)
})

COF_ROOT <- Sys.getenv("COF_ROOT",
  path.expand("~/Desktop/TAO/Cofactors/Chat GPT Cofactors /Data_Excel_v5"))
OUT_DIR <- file.path(COF_ROOT, "Cofactor_AUC_Log2_v1_1")
TAG <- "v1_1"; Q_CUT <- 0.05; Z_CUT <- qnorm(.975)
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

cohorts <- c("ASD (GPL570)" = "GSE18123_GPL570", "ASD (GPL6244)" = "GSE18123_GPL6244",
             "Allergy" = "GSE141631_GPL17586", "Sepsis" = "GSE185263_RNAseq",
             "Dementia" = "GSE140829_GPL15988", "Crohn" = "GSE3365_GPL96", "SLE" = "GSE65391_GPL10558")
coh_lv <- names(cohorts)
layers <- c("CAS", "CPS", "CUS", "CRS", "CUSG")
sys_of <- c("Thiamine (B1)" = "Vitamin B1 (Thiamine)", "Riboflavin (B2)" = "Vitamin B2 (Riboflavin)",
  "Niacin / NAD (B3)" = "Vitamin B3 / NAD", "Pantothenate / CoA (B5)" = "Vitamin B5 / CoA",
  "Vitamin B6" = "Vitamin B6", "Biotin (B7)" = "Vitamin B7 (Biotin)", "Folate (B9)" = "Vitamin B9 (Folate)",
  "Vitamin B12" = "Vitamin B12", "Vitamin A" = "Vitamin A", "Vitamin C" = "Vitamin C", "Vitamin D" = "Vitamin D",
  "Vitamin E" = "Vitamin E", "Vitamin K1/K2" = "Vitamin K1/K2", "Copper" = "Copper", "Iron" = "Iron",
  "Magnesium" = "Magnesium", "Manganese" = "Manganese", "Selenium" = "Selenium", "Zinc" = "Zinc")
cof_short <- setNames(c("B1", "B2", "B3", "B5", "B6", "B7", "B9", "B12", "Vit A", "Vit C", "Vit D",
  "Vit E", "Vit K", "Cu", "Fe", "Mg", "Mn", "Se", "Zn"), names(sys_of))
grp_lv <- c("B vitamins", "Vitamins A, C, D, E, K", "Minerals")
grp_of <- setNames(c(rep(grp_lv[1], 8), rep(grp_lv[2], 5), rep(grp_lv[3], 6)), unname(cof_short))

find_wb <- function(cid) {
  fn <- paste0("Cofactor_Architecture_", cid, "_v5_0.xlsx")
  cand <- c(file.path(COF_ROOT, paste0("Cofactor_Architecture_", cid, "_v5_0"), fn), file.path(COF_ROOT, fn))
  hit <- cand[file.exists(cand)]; if (!length(hit)) stop("Missing workbook: ", fn); hit[1]
}

# =============================================================================
# 1-2. per-sample log2 layer values
# =============================================================================
layer_vals <- bind_rows(lapply(coh_lv, function(lab) {
  wb <- find_wb(cohorts[[lab]])
  sc <- read_excel(wb, sheet = "Sample_Cofactor_Scores")
  gs <- read_excel(wb, sheet = "Gene_Disease_vs_Control")
  ctl <- as.character(sc$Group) == "Control"
  genes <- intersect(gs$GeneSymbol, names(sc))
  Z <- sapply(genes, function(g) suppressWarnings(as.numeric(sc[[g]])))
  gi <- gs[match(genes, gs$GeneSymbol), ]
  zc_m <- colMeans(Z[ctl, , drop = FALSE], na.rm = TRUE)
  zc_s <- apply(Z[ctl, , drop = FALSE], 2, sd, na.rm = TRUE)
  L2 <- sweep(sweep(Z, 2, zc_m, "-"), 2, as.numeric(gi$SD_Control) / zc_s, "*")
  L2 <- sweep(L2, 2, as.numeric(gi$Mean_Control), "+")
  # check: reconstructed control mean equals Mean_Control
  chk <- max(abs(colMeans(L2[ctl, , drop = FALSE], na.rm = TRUE) - as.numeric(gi$Mean_Control)), na.rm = TRUE)
  if (chk > 1e-6) warning(lab, ": log2 reconstruction check off by ", signif(chk, 3))
  map <- gi %>% select(GeneSymbol, Layers) %>% separate_rows(Layers, sep = ";\\s*") %>%
    tidyr::separate(Layers, into = c("System", "Layer"), sep = ":(?=[^:]+$)") %>%
    mutate(System = trimws(System), Layer = trimws(Layer)) %>% filter(System %in% sys_of)
  out <- list()
  for (sy in unique(map$System)) {
    S <- list()
    for (L in c("CAS", "CPS", "CUS", "CRS")) {
      gg <- map$GeneSymbol[map$System == sy & map$Layer == L]
      if (length(gg)) S[[L]] <- rowMeans(L2[, gg, drop = FALSE], na.rm = TRUE)
    }
    if (all(c("CAS", "CPS", "CUS") %in% names(S))) S$CUSG <- (S$CAS + S$CPS) / 2 - S$CUS
    for (L in names(S))
      out[[length(out) + 1]] <- tibble(Cohort = lab, Sample = sc$Sample,
                                       Status = ifelse(ctl, "Control", "Patient"),
                                       Cofactor = names(sys_of)[match(sy, sys_of)], Layer = L, log2 = S[[L]],
                                       n_genes = if (L == "CUSG") NA_integer_ else
                                         length(map$GeneSymbol[map$System == sy & map$Layer == L]))
  }
  bind_rows(out)
})) %>% filter(is.finite(log2))

# =============================================================================
# 3-4. AUC, reference range (control mean +/- 1.96 SD), sensitivity / specificity
# =============================================================================
cp <- function(x, n) if (n > 0) binom.test(x, n)$conf.int[1:2] else c(NA, NA)
zscored <- layer_vals %>% group_by(Cohort, Cofactor, Layer) %>%
  group_modify(~{
    y <- .x$log2; ct <- .x$Status == "Control"
    m <- mean(y[ct]); s <- sd(y[ct]); nC <- sum(ct)
    z <- (y - m) / s
    # leave-one-out for controls
    loo_m <- (m * nC - y[ct]) / (nC - 1)
    loo_s <- sqrt(pmax(((nC - 1) * s^2 - (y[ct] - m)^2 * nC / (nC - 1)) / (nC - 2), 1e-12))
    z[ct] <- (y[ct] - loo_m) / loo_s
    mutate(.x, z = z)
  }) %>% ungroup()

perf <- zscored %>% group_by(Cohort, Cofactor, Layer) %>%
  group_modify(~{
    yp <- .x$log2[.x$Status == "Patient"]; yc <- .x$log2[.x$Status == "Control"]
    zp <- .x$z[.x$Status == "Patient"];    zc <- .x$z[.x$Status == "Control"]
    if (length(yp) < 3 || length(yc) < 3) return(tibble())
    r <- roc(controls = yc, cases = yp, direction = "<", quiet = TRUE)
    ci <- as.numeric(ci.auc(r, method = "delong")); se <- sqrt(var(r, method = "delong"))
    xp <- sum(abs(zp) > Z_CUT); xc <- sum(abs(zc) <= Z_CUT)
    tibble(n_genes = .x$n_genes[1], n_patients = length(yp), n_controls = length(yc),
           Mean_log2_patients = mean(yp), Mean_log2_controls = mean(yc), Delta_log2 = mean(yp) - mean(yc),
           AUC = ci[2], AUC_low = ci[1], AUC_high = ci[3],
           p_AUC = if (is.finite(se) && se > 0) 2 * pnorm(-abs((ci[2] - .5) / se)) else NA_real_,
           Direction = ifelse(ci[2] >= .5, "higher in patients", "lower in patients"),
           Sensitivity = xp / length(zp), Sens_low = cp(xp, length(zp))[1], Sens_high = cp(xp, length(zp))[2],
           Specificity = xc / length(zc), Spec_low = cp(xc, length(zc))[1], Spec_high = cp(xc, length(zc))[2],
           Pct_patients_low = mean(zp < -Z_CUT), Pct_patients_high = mean(zp > Z_CUT))
  }) %>% ungroup() %>%
  group_by(Cohort) %>% mutate(q_AUC = p.adjust(p_AUC, "BH")) %>% ungroup()

burden <- zscored %>% group_by(Cohort, Sample, Status) %>%
  summarise(n_layers = n(), pct = 100 * mean(abs(z) > Z_CUT), .groups = "drop")
bperf <- burden %>% group_by(Cohort) %>% group_modify(~{
  bp <- .x$pct[.x$Status == "Patient"]; bc <- .x$pct[.x$Status == "Control"]
  r <- roc(controls = bc, cases = bp, direction = "<", quiet = TRUE)
  ci <- as.numeric(ci.auc(r, method = "delong")); cut <- quantile(bc, .95)
  tibble(n_patients = length(bp), n_controls = length(bc), AUC = ci[2], AUC_low = ci[1], AUC_high = ci[3],
         Burden_cutoff_pct = cut, Sensitivity_at_cutoff = mean(bp > cut), Specificity_at_cutoff = mean(bc <= cut))
}) %>% ungroup()

# =============================================================================
# 5. comparison with AIPA-H-adjusted run (if available)
# =============================================================================
adj_file <- file.path(COF_ROOT, "Cofactor_ReferenceInterval_AUC_v1_1", "Cofactor_ReferenceInterval_AUC_v1_1.xlsx")
cmp <- NULL
if (file.exists(adj_file)) {
  adj <- read_excel(adj_file, sheet = "Layer_performance") %>%
    select(Cohort, Cofactor, Layer, AUC_AIPA = AUC, q_AIPA = q_AUC)
  cmp <- perf %>% select(Cohort, Cofactor, Layer, AUC_log2 = AUC, q_log2 = q_AUC) %>%
    inner_join(adj, by = c("Cohort", "Cofactor", "Layer"))
}

round_df <- function(d) d %>% mutate(across(where(is.numeric), ~ signif(.x, 4)))
writexl::write_xlsx(c(list(
  README = data.frame(Note = c(
    "Log2 expression per sample reconstructed exactly from the workbook (Mean_Control / SD_Control of Gene_Disease_vs_Control).",
    "Layer value = mean log2 expression of the layer's genes; CUSG = (CAS+CPS)/2 - CUS. No AIPA-H adjustment.",
    "AUC = P(patient log2 > control log2), DeLong CI and p; q = BH within cohort. < 0.5 = lower in patients.",
    "Reference range = control mean +/- 1.96 SD (controls leave-one-out). Burden cut-off = 95th percentile of controls.")),
  Layer_performance = perf %>% arrange(match(Layer, layers), match(Cofactor, names(sys_of)), match(Cohort, coh_lv)) %>% round_df(),
  Burden_performance = bperf %>% round_df()),
  if (!is.null(cmp)) list(Compare_with_AIPA = cmp %>% round_df())),
  file.path(OUT_DIR, paste0("Cofactor_AUC_Log2_", TAG, ".xlsx")))

cat("\nBurden (log2, no AIPA):\n"); print(as.data.frame(bperf %>% mutate(across(where(is.numeric), ~ round(.x, 3)))))
cat("\nFDR-significant layers per cohort:\n")
print(perf %>% group_by(Cohort) %>% summarise(n = n(), sig = sum(q_AUC < Q_CUT, na.rm = TRUE)))
if (!is.null(cmp)) cat("\nCorrelation AUC log2 vs AUC AIPA-adjusted:", round(cor(cmp$AUC_log2, cmp$AUC_AIPA), 3), "\n")

# =============================================================================
# 6. figure (same layout as the AUC main figure)
# =============================================================================
FS <- 6.2
th <- theme_minimal(base_size = 7) +
  theme(panel.grid = element_blank(),
        plot.title = element_text(face = "bold", size = 8.5, margin = margin(b = 1.5)),
        plot.subtitle = element_text(size = 6.4, color = "grey30", lineheight = 1.08, margin = margin(b = 3)),
        strip.text = element_text(face = "bold", size = 7), axis.text = element_text(size = 6.3, color = "grey10"),
        legend.text = element_text(size = 6.4), legend.title = element_text(size = 6.6, face = "bold"),
        plot.margin = margin(3, 4, 3, 4))
bd <- burden %>% mutate(Cohort = factor(Cohort, levels = coh_lv), Status = factor(Status, levels = c("Control", "Patient")))
bl <- bperf %>% mutate(Cohort = factor(Cohort, levels = coh_lv),
                       lab = sprintf("AUC %.2f\nSens %d%%\nSpec %d%%", AUC, round(100 * Sensitivity_at_cutoff),
                                     round(100 * Specificity_at_cutoff)))
pA <- ggplot(bd, aes(Status, pct, fill = Status)) +
  geom_violin(color = NA, alpha = .35, scale = "width", width = .85) +
  geom_boxplot(width = .22, outlier.size = .25, linewidth = .3, fill = "white") +
  geom_hline(data = bl, aes(yintercept = Burden_cutoff_pct), linetype = "22", color = "grey40", linewidth = .3) +
  geom_text(data = bl, aes(x = 1.5, y = Inf, label = lab), inherit.aes = FALSE, vjust = 1.1, size = FS / .pt, lineheight = .95) +
  facet_wrap(~ Cohort, nrow = 1) +
  scale_fill_manual(values = c(Control = "#1B9E77", Patient = "#3B1F5E"), guide = "none") +
  scale_x_discrete(labels = c(Control = "Ctrl", Patient = "Pat")) +
  scale_y_continuous(expand = expansion(mult = c(.02, .42))) +
  labs(title = "A  Cofactor abnormality burden per sample (log2 expression, no AIPA adjustment)",
       subtitle = paste0("% of a sample's cofactor layers outside the healthy range (control mean +/- 1.96 SD of layer log2 expression);\n",
                         "dashed = 95th percentile of controls (cut-off for sensitivity / specificity; controls scored leave-one-out)"),
       x = NULL, y = "% layers outside range") +
  th + theme(panel.grid.major.y = element_line(color = "grey92", linewidth = .25))
d9 <- perf %>% mutate(Cof = unname(cof_short[Cofactor])) %>% select(Cohort, Cof, Layer, AUC, q_AUC) %>%
  complete(Cohort = coh_lv, Cof = unname(cof_short), Layer = layers) %>%
  mutate(Cohort = factor(Cohort, levels = rev(coh_lv)), Cof = factor(Cof, levels = unname(cof_short)),
         Grp = factor(grp_of[as.character(Cof)], levels = grp_lv), Layer = factor(Layer, levels = layers),
         lab = ifelse(is.finite(AUC), paste0(sub("^0", "", sprintf("%.2f", AUC)),
                                             ifelse(is.finite(q_AUC) & q_AUC < Q_CUT, "*", "")), ""))
pB <- ggplot(d9, aes(Cof, Cohort, fill = AUC)) +
  geom_tile(color = "white", linewidth = .3) +
  geom_text(aes(label = lab, color = is.finite(AUC) & abs(AUC - .5) > .22), size = FS / .pt, show.legend = FALSE) +
  facet_grid(Layer ~ Grp, scales = "free_x", space = "free_x", switch = "y") +
  scale_fill_gradient2(low = "#B45432", mid = "white", high = "#24588D", midpoint = .5, limits = c(.15, .85),
                       oob = scales::squish, na.value = "grey93", breaks = c(.2, .35, .5, .65, .8), name = "AUC",
                       guide = guide_colorbar(barwidth = unit(70, "pt"), barheight = unit(5, "pt"), title.vjust = .9)) +
  scale_color_manual(values = c(`TRUE` = "white", `FALSE` = "grey10")) +
  scale_x_discrete(position = "top") +
  labs(title = "Cofactor layer expression in patients vs healthy controls (AUC, log2 expression)",
       subtitle = paste0("AUC = rank-based effect size: probability that a patient's layer log2 expression exceeds a control's ",
                         "\n(blue > 0.5: higher in patients; orange < 0.5: lower in patients). ",
                         "* DeLong test, BH-FDR q < 0.05 within cohort. Grey = layer not defined."),
       x = NULL, y = NULL) +
  th + theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, hjust = 1),
             axis.text.x.top = element_text(size = 6.5, face = "bold"), axis.text.y = element_text(size = 6.2),
             panel.spacing.y = unit(4, "pt"), panel.spacing.x = unit(4, "pt"),
             legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))
fig <- pB
base <- file.path(OUT_DIR, paste0("Figure_AUC_Log2_", TAG))
ggsave(paste0(base, ".pdf"), fig, width = 18, height = 17, units = "cm", device = "pdf", useDingbats = FALSE)
ggsave(paste0(base, ".png"), fig, width = 18, height = 17, units = "cm", dpi = 600, bg = "white")
ggsave(paste0(base, ".tiff"), fig, width = 18, height = 17, units = "cm", dpi = 600, bg = "white", compression = "lzw")
cat("Written to", OUT_DIR, "\n")
