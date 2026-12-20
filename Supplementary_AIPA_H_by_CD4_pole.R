################################################################################
## Supplementary figure + tables:
##   AIPA-H by dominant CD4 pole, control vs disease, across seven cohorts
##
## Input : the seven Cofactor_Architecture_*_v5_0.xlsx workbooks
##         (sheets used: Sample_Cofactor_Scores, Compartment_Scores)
## Output: Supplementary_Figure_AIPA_H_by_CD4_pole.png / .pdf
##         Supplementary_Table_AIPA_H_by_CD4_pole.xlsx
##
## Pole rule (identical for controls and disease):
##   each sample is assigned to its highest-scoring CD4 subtype z-score
##   (TH1, TH2, TH17, Tfh, FOXP3 Treg, Tr1-like); samples whose best z <= 0
##   are left unclassified. TH1/Tfh/FOXP3 Treg/Tr1-like -> adaptive pole,
##   TH2/TH17 -> effector pole.
################################################################################

suppressPackageStartupMessages({
  library(readxl); library(dplyr); library(tidyr); library(ggplot2); library(writexl)
})
use_pattern <- requireNamespace("ggpattern", quietly = TRUE)

## 1. Settings ------------------------------------------------------------------
data_dir <- setwd("~/Desktop/TAO/Cofactors/AIPA_FIles")
out_dir  <- "Supplementary_AIPA_H_by_CD4_pole"
dir.create(out_dir, showWarnings = FALSE)

cohorts <- tibble::tribble(
  ~pattern,      ~Cohort,
  "GPL570",      "ASD GPL570",
  "GPL6244",     "ASD GPL6244",
  "GSE185263",   "Sepsis",
  "GSE141631",   "Allergy",
  "GSE65391",    "SLE",
  "GSE140829",   "Dementia (MCI + AD)",
  "GSE3365",     "Crohn"
)
z_cols   <- c("TH1_z", "TH2_z", "TH17_z", "Tfh_z", "FOXP3_Treg_z", "Tr1_like_z")
adaptive <- c("TH1_z", "Tfh_z", "FOXP3_Treg_z", "Tr1_like_z")
small_n  <- 10             # groups below this n are flagged as not interpretable

files <- list.files(data_dir, pattern = "Cofactor_Architecture_.*\\.xlsx$", full.names = TRUE)

## 2. Read and assign poles -----------------------------------------------------
read_cohort <- function(pattern, label) {
  f <- files[grepl(pattern, basename(files))]
  if (length(f) != 1) stop("Expected exactly one workbook for ", label, " (pattern '", pattern, "'), found ", length(f))
  sc <- read_excel(f, "Sample_Cofactor_Scores") %>% select(Sample, all_of(z_cols))
  cs <- read_excel(f, "Compartment_Scores")     %>% select(Sample, Group2, AIPA_H)
  d  <- inner_join(sc, cs, by = "Sample")
  z  <- as.matrix(d[, z_cols])
  best_val <- apply(z, 1, max, na.rm = TRUE)
  best_col <- z_cols[apply(z, 1, which.max)]
  d %>%
    mutate(Cohort = label,
           Group  = ifelse(Group2 == "Control", "Control", "Disease"),
           Pole   = case_when(best_val <= 0            ~ NA_character_,
                              best_col %in% adaptive   ~ "TH1/Tfh/Treg/Tr1-dominant",
                              TRUE                     ~ "TH2/TH17-dominant")) %>%
    select(Cohort, Sample, Group, Pole, AIPA_H)
}
dat <- bind_rows(Map(read_cohort, cohorts$pattern, cohorts$Cohort)) %>%
  mutate(Cohort = factor(Cohort, levels = cohorts$Cohort),
         Group  = factor(Group, levels = c("Control", "Disease")))

classified <- dat %>% filter(!is.na(Pole), !is.na(AIPA_H))

## 3. Table 1: AIPA-H by pole and group ----------------------------------------
desc <- classified %>%
  group_by(Cohort, Pole, Group) %>%
  summarise(n = n(), Mean = mean(AIPA_H), SD = sd(AIPA_H),
            CI_low  = Mean - qt(0.975, n - 1) * SD / sqrt(n),
            CI_high = Mean + qt(0.975, n - 1) * SD / sqrt(n), .groups = "drop")

hedges <- function(x, y) {            # disease (x) minus control (y)
  nx <- length(x); ny <- length(y)
  sp <- sqrt(((nx - 1) * var(x) + (ny - 1) * var(y)) / (nx + ny - 2))
  J  <- 1 - 3 / (4 * (nx + ny) - 9)
  g  <- J * (mean(x) - mean(y)) / sp
  se <- sqrt((nx + ny) / (nx * ny) + g^2 / (2 * (nx + ny)))
  c(g = g, lo = g - 1.96 * se, hi = g + 1.96 * se)
}
tests <- classified %>%
  group_by(Cohort, Pole) %>%
  group_modify(function(d, k) {
    x <- d$AIPA_H[d$Group == "Disease"]; y <- d$AIPA_H[d$Group == "Control"]
    tt <- t.test(x, y, var.equal = FALSE); h <- hedges(x, y)
    tibble(n_Control = length(y), n_Disease = length(x),
           Mean_diff = mean(x) - mean(y),
           Diff_CI_low = tt$conf.int[1], Diff_CI_high = tt$conf.int[2],
           Welch_t = unname(tt$statistic), df = unname(tt$parameter), p = tt$p.value,
           Hedges_g = h[["g"]], g_CI_low = h[["lo"]], g_CI_high = h[["hi"]])
  }) %>% ungroup() %>%
  mutate(p_BH = p.adjust(p, "BH"),
         Interpretable = ifelse(pmin(n_Control, n_Disease) < small_n,
                                paste0("No (group n < ", small_n, ")"), "Yes"))

table1 <- desc %>%
  pivot_wider(names_from = Group, values_from = c(n, Mean, SD, CI_low, CI_high), names_glue = "{Group}_{.value}") %>%
  left_join(tests %>% select(-n_Control, -n_Disease), by = c("Cohort", "Pole")) %>%
  arrange(Cohort, Pole)

## 4. Table 2: share of samples at each pole ------------------------------------
wilson <- function(k, n, z = 1.96) {
  p <- k / n; d <- 1 + z^2 / n
  c((p + z^2 / (2 * n)) / d - z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / d,
    (p + z^2 / (2 * n)) / d + z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / d)
}
share <- classified %>%
  count(Cohort, Group, Pole) %>%
  pivot_wider(names_from = Pole, values_from = n, values_fill = 0) %>%
  rename(n_adaptive = `TH1/Tfh/Treg/Tr1-dominant`, n_effector = `TH2/TH17-dominant`) %>%
  mutate(n_total = n_adaptive + n_effector,
         Pct_adaptive = 100 * n_adaptive / n_total,
         Pct_adaptive_CI_low  = 100 * mapply(function(k, n) wilson(k, n)[1], n_adaptive, n_total),
         Pct_adaptive_CI_high = 100 * mapply(function(k, n) wilson(k, n)[2], n_adaptive, n_total),
         Binomial_p_vs_chance_66.7 = mapply(function(k, n) binom.test(k, n, 4/6)$p.value, n_adaptive, n_total))
fisher_p <- share %>% group_by(Cohort) %>%
  summarise(Fisher_p_Disease_vs_Control = fisher.test(matrix(c(n_adaptive, n_effector), nrow = 2))$p.value, .groups = "drop")
unclassified <- dat %>% group_by(Cohort, Group) %>% summarise(n_unclassified = sum(is.na(Pole)), .groups = "drop")
table2 <- share %>% left_join(unclassified, by = c("Cohort", "Group")) %>%
  left_join(fisher_p, by = "Cohort") %>% arrange(Cohort, Group)

## 5. Export tables ---------------------------------------------------------------
methods <- tibble(Item = c("Pole rule", "AIPA-H", "Statistics", "Multiple testing", "Small groups", "Chance level"),
  Description = c(
    "Each sample assigned to its highest-scoring CD4 subtype z-score; best z <= 0 left unclassified. Same rule for controls and disease.",
    "AIPA_H as exported in Compartment_Scores of each Cofactor_Architecture workbook.",
    "Mean and t-based 95% CI per group; Welch t-test and Hedges g (disease minus control) within each pole.",
    "Benjamini-Hochberg across all 14 cohort x pole tests (p_BH).",
    paste0("Comparisons with a group n < ", small_n, " flagged as not interpretable."),
    "4 of 6 subtypes belong to the adaptive pole, so about 66.7% adaptive-pole assignment is expected without any biological bias."))
write_xlsx(list(Table_AIPA_H_by_pole = mutate(table1, across(where(is.numeric), ~ signif(.x, 4))),
                Table_pole_share     = mutate(table2, across(where(is.numeric), ~ signif(.x, 4))),
                Methods = methods),
           file.path(out_dir, "Supplementary_Table_AIPA_H_by_CD4_pole.xlsx"))

## 6. Figure ----------------------------------------------------------------------
dodge <- position_dodge(width = 0.8)
lab_df <- desc %>% mutate(lab_y = ifelse(Pole == "TH2/TH17-dominant", pmax(CI_low - 0.08, -2.1), CI_high + 0.08),
                          vjust = ifelse(Pole == "TH2/TH17-dominant", 1, 0))
p_df <- tests %>% mutate(y = ifelse(Pole == "TH2/TH17-dominant", -2.45, 2.1),
                         lab = ifelse(p < 0.001, "p<0.001", sprintf("p=%.2f", p)),
                         face = ifelse(p < 0.05, "bold", "plain"))
base <- ggplot(desc, aes(x = Cohort, y = Mean, group = Group))
bars <- if (use_pattern) {
  ggpattern::geom_col_pattern(aes(fill = Group, pattern = Pole), position = dodge, width = 0.75, colour = "white",
                              pattern_fill = "white", pattern_colour = "white", pattern_density = 0.05,
                              pattern_spacing = 0.02, pattern_angle = 45)
} else geom_col(aes(fill = Group, alpha = Pole), position = dodge, width = 0.75, colour = "white")
fig <- base + bars +
  geom_errorbar(aes(ymin = CI_low, ymax = CI_high), position = dodge, width = 0.25, linewidth = 0.4) +
  geom_hline(yintercept = 0, linewidth = 0.4) +
  geom_text(data = lab_df, aes(y = lab_y, label = paste0("n=", n), vjust = vjust), position = dodge, size = 2.8) +
  geom_text(data = p_df, aes(x = Cohort, y = y, label = lab, fontface = face), inherit.aes = FALSE, size = 3) +
  scale_fill_manual(values = c(Control = "#a7b6c5", Disease = "#d78b54")) +
  { if (use_pattern) ggpattern::scale_pattern_manual(values = c("TH1/Tfh/Treg/Tr1-dominant" = "none", "TH2/TH17-dominant" = "stripe"))
    else scale_alpha_manual(values = c("TH1/Tfh/Treg/Tr1-dominant" = 1, "TH2/TH17-dominant" = 0.55)) } +
  { if (use_pattern) guides(fill = guide_legend(override.aes = list(pattern = "none"))) } +
  coord_cartesian(ylim = c(-2.6, 2.3)) +
  labs(x = NULL, y = "AIPA-H score (mean, 95% CI)", fill = NULL, pattern = NULL, alpha = NULL,
       title = "AIPA-H by dominant CD4 pole: control vs disease",
       caption = "Samples assigned to their highest-scoring CD4 subtype (z > 0), same rule for controls and disease. p: Welch t-test, disease vs control within each pole.") +
  theme_classic(base_size = 11) +
  theme(legend.position = "top", axis.text.x = element_text(angle = 15, hjust = 1),
        plot.title = element_text(hjust = 0.5), plot.caption = element_text(size = 8, colour = "grey35", hjust = 0))
ggsave(file.path(out_dir, "Supplementary_Figure_AIPA_H_by_CD4_pole.png"), fig, width = 13, height = 6.4, dpi = 300)
ggsave(file.path(out_dir, "Supplementary_Figure_AIPA_H_by_CD4_pole.pdf"), fig, width = 13, height = 6.4)

cat("Done. Outputs in", normalizePath(out_dir), "\n")
print(table1 %>% select(Cohort, Pole, Control_n, Disease_n, Control_Mean, Disease_Mean, p, p_BH, Interpretable), n = 20)
