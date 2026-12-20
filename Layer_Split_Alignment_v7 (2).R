# =============================================================================
# Layer-split alignment of disease shift with the AIPA-H axis (7 cohorts)
# Input : Cofactor_Architecture_*_v5_0.xlsx (frozen v5.0 workbooks)
# Output: Layer_Split_Alignment_7cohorts_R.xlsx
# v7  : same computation as v6, plus
#       (1) MAIN combined alignment figure = DeltaAIPA alignment figure (A heatmap, C concordance)
#           with Panel B replaced by AIPA-H displacement vs overall alignment (computed here)
#       (2) SUPPLEMENT = former Figure 14 without the displacement panel (3 panels)
#       Extra input: Figures_DeltaAIPA_v1/DeltaAIPA_System_Alignment.csv and _Cohort_Alignment.csv
#
# Alignment = Spearman correlation across genes between
#   (a) disease-vs-Control Hedges g per gene, and
#   (b) the gene's Spearman correlation with AIPA-H.
# Versions:
#   Primary               : (b) computed within disease samples
#   Ctrl-derived axis     : (b) computed within control samples
#   AIPA-H-adjusted shift : (a) from expr ~ disease + AIPA_H (standardized)
# =============================================================================

suppressPackageStartupMessages({
  library(readxl); library(dplyr); library(writexl); library(ggplot2)
})

# Folder with the 7 v5.0 workbooks (set directly; setwd() returns the OLD directory)
in_dir  <- "~/Desktop/TAO/Cofactors/Chat GPT Cofactors /Data_Excel_v5"
in_dir  <- path.expand(in_dir)
out_dir <- file.path(in_dir, "Layer_Split_Alignment_v7")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
out_xls <- file.path(out_dir, "Layer_Split_Alignment_7cohorts.xlsx")
n_boot  <- 2000
n_perm  <- 2000
layers  <- c("CAS", "CPS", "CUS", "CRS")
set.seed(1)

files <- list.files(in_dir, pattern = "^.*Cofactor_Architecture_.*_v5_0\\.xlsx$", full.names = TRUE)
stopifnot(length(files) > 0)

# ---- helpers ----------------------------------------------------------------
hedges_g <- function(a, b) {
  a <- a[!is.na(a)]; b <- b[!is.na(b)]
  na <- length(a); nb <- length(b)
  sp <- sqrt(((na - 1) * var(a) + (nb - 1) * var(b)) / (na + nb - 2))
  if (!is.finite(sp) || sp == 0) return(NA_real_)
  (1 - 3 / (4 * (na + nb) - 9)) * (mean(a) - mean(b)) / sp
}

adj_effect <- function(y, case, aipa) {
  fit <- lm(y ~ case + aipa)
  s <- sigma(fit)
  if (!is.finite(s) || s == 0) return(NA_real_)
  unname(coef(fit)["case"]) / s
}

spear <- function(x, y) suppressWarnings(cor(x, y, method = "spearman", use = "complete.obs"))

align <- function(x, y) {
  ok <- is.finite(x) & is.finite(y); x <- x[ok]; y <- y[ok]; n <- length(x)
  if (n < 5) return(c(rho = NA, lo = NA, hi = NA, conc = NA, n = n))
  boots <- replicate(n_boot, { i <- sample.int(n, n, replace = TRUE); spear(x[i], y[i]) })
  ci <- quantile(boots, c(0.025, 0.975), na.rm = TRUE)
  c(rho = spear(x, y), lo = ci[[1]], hi = ci[[2]], conc = mean(sign(x) == sign(y)), n = n)
}

get_layers <- function(s) {
  m <- regmatches(s, gregexpr(":(CAS|CPS|CUS|CRS)", s))[[1]]
  sort(unique(sub(":", "", m)))
}

# ---- main loop --------------------------------------------------------------
res_rows  <- list()
gene_tabs <- list()

for (f in files) {
  meta     <- read_excel(f, sheet = "Run_Metadata")
  cohort   <- meta$Value[meta$Field == "Cohort_ID"]
  case_lab <- meta$Value[meta$Field == "Case_group_label"]
  message("Cohort: ", cohort)

  S <- read_excel(f, sheet = "Sample_Cofactor_Scores") %>%
    filter(Group %in% c(case_lab, "Control"), !is.na(AIPA_H))
  G <- read_excel(f, sheet = "Gene_Disease_vs_Control")

  case <- as.numeric(S$Group == case_lab)
  aipa <- S$AIPA_H
  aipa_disp <- hedges_g(aipa[case == 1], aipa[case == 0])

  recs <- list()
  for (k in seq_len(nrow(G))) {
    g <- G$GeneSymbol[k]
    if (!g %in% names(S)) next
    y <- suppressWarnings(as.numeric(S[[g]]))
    if (mean(is.na(y)) > 0.2) next
    lay <- get_layers(G$Layers[k])
    m  <- !is.na(y)
    ic <- m & case == 1; ik <- m & case == 0
    recs[[length(recs) + 1]] <- data.frame(
      cohort    = cohort, gene = g,
      layers    = paste(lay, collapse = ";"),
      n_layers  = length(lay),
      shared    = (G$N_systems[k] > 1) | (length(lay) > 1),
      delta     = hedges_g(y[ic], y[ik]),
      delta_adj = adj_effect(y[m], case[m], aipa[m]),
      r_case    = spear(y[ic], aipa[ic]),
      r_ctrl    = spear(y[ik], aipa[ik]))
  }
  D <- bind_rows(recs)
  gene_tabs[[cohort]] <- D

  add <- function(label, sub) {
    versions <- list(c("delta", "r_case", "Primary"),
                     c("delta", "r_ctrl", "Ctrl-derived axis"),
                     c("delta_adj", "r_case", "AIPA-H-adjusted shift"))
    for (v in versions) {
      a <- align(sub[[v[1]]], sub[[v[2]]])
      res_rows[[length(res_rows) + 1]] <<- data.frame(
        Cohort = cohort, Disease = case_lab, AIPA_H_displacement_g = round(aipa_disp, 2),
        Layer = label, Version = v[3], N_genes = a[["n"]],
        Alignment_rho = a[["rho"]], CI95_low = a[["lo"]], CI95_high = a[["hi"]],
        Sign_concordance = a[["conc"]], Perm_p = NA_real_)
    }
  }

  has_layer <- function(L) grepl(L, D$layers)
  add("All genes", D)
  add("All genes, no shared", D[!D$shared, ])
  for (L in layers) {
    add(L, D[has_layer(L), ])
    add(paste0(L, ", no shared"), D[has_layer(L) & !D$shared, ])
  }

  # Permutation: CUS alignment minus mean(CAS, CPS); single-layer, non-shared genes
  U <- D %>% filter(!shared, n_layers == 1, layers %in% c("CAS", "CPS", "CUS"),
                    is.finite(delta), is.finite(r_case))
  diff_stat <- function(lbl) {
    a <- sapply(c("CAS", "CPS", "CUS"), function(L) spear(U$delta[lbl == L], U$r_case[lbl == L]))
    a[["CUS"]] - (a[["CAS"]] + a[["CPS"]]) / 2
  }
  obs  <- diff_stat(U$layers)
  null <- replicate(n_perm, diff_stat(sample(U$layers)))
  p    <- (sum(abs(null) >= abs(obs)) + 1) / (n_perm + 1)
  res_rows[[length(res_rows) + 1]] <- data.frame(
    Cohort = cohort, Disease = case_lab, AIPA_H_displacement_g = round(aipa_disp, 2),
    Layer = "CUS minus mean(CAS,CPS)", Version = "Permutation, no shared",
    N_genes = nrow(U), Alignment_rho = obs, CI95_low = NA, CI95_high = NA,
    Sign_concordance = NA, Perm_p = p)
}

R_res <- bind_rows(res_rows)
genes <- bind_rows(gene_tabs)

# ---- direction per layer (single-layer, non-shared genes) -------------------
direction <- genes %>%
  filter(!shared, n_layers == 1) %>%
  group_by(cohort, Layer = layers) %>%
  summarise(N_genes = n(),
            Mean_delta = mean(delta, na.rm = TRUE),
            Mean_r_case = mean(r_case, na.rm = TRUE),
            Mean_r_ctrl = mean(r_ctrl, na.rm = TRUE),
            Frac_r_case_negative = mean(r_case < 0, na.rm = TRUE),
            .groups = "drop")

readme <- data.frame(
  Item = c("Alignment_rho", "Primary", "Ctrl-derived axis", "AIPA-H-adjusted shift",
           "no shared", "Permutation", "Sign_concordance", "AIPA_H_displacement_g"),
  Meaning = c(
    "Spearman correlation across genes between disease-vs-Control Hedges g and the gene's Spearman correlation with AIPA-H; 95% CI from 2000 gene bootstraps",
    "Gene-AIPA-H correlation computed within disease samples",
    "Gene-AIPA-H correlation computed within control samples only",
    "Disease shift per gene from expr ~ disease + AIPA_H (standardized): shift not explained by AIPA-H position",
    "Genes in more than one system or layer removed",
    "CUS alignment minus mean of CAS and CPS alignment; p from 2000 layer-label permutations (single-layer, non-shared genes)",
    "Fraction of genes where disease shift and AIPA-H correlation have the same sign",
    "Hedges g of AIPA-H, disease minus Control"))

# ---- export: workbook + CSVs ------------------------------------------------
write_xlsx(list(README = readme, Layer_Alignment = R_res,
                Layer_Direction = direction, Gene_Level = genes), out_xls)
write.csv(R_res,     file.path(out_dir, "Layer_Alignment.csv"), row.names = FALSE)
write.csv(direction, file.path(out_dir, "Layer_Direction.csv"), row.names = FALSE)
write.csv(genes,     file.path(out_dir, "Gene_Level.csv"),      row.names = FALSE)


# =============================================================================
# FIGURES (v7)
# =============================================================================
suppressPackageStartupMessages({ library(tidyr); library(patchwork) })

## DeltaAIPA CSVs (from Cofactor_DeltaAIPA_Figures_v1.R): expected path first, otherwise searched
## under SEARCH_ROOT; if several copies exist, the most recently modified one is used (printed below).
SEARCH_ROOT <- path.expand("~/Desktop/TAO")
find_csv <- function(fn) {
  p <- file.path(in_dir, "Figures_DeltaAIPA_v1", fn)
  if (file.exists(p)) return(p)
  hits <- list.files(SEARCH_ROOT, pattern = paste0("^", fn, "$"), recursive = TRUE, full.names = TRUE)
  if (!length(hits)) stop("Not found anywhere under ", SEARCH_ROOT, ": ", fn,
                          "\nRun Cofactor_DeltaAIPA_Figures_v1.R first.")
  hits <- hits[order(file.mtime(hits), decreasing = TRUE)]
  if (length(hits) > 1) message("Several copies of ", fn, ":\n  ", paste(hits, collapse = "\n  "))
  hits[1]
}
ALIGN_CSV        <- find_csv("DeltaAIPA_System_Alignment.csv")
ALIGN_COHORT_CSV <- find_csv("DeltaAIPA_Cohort_Alignment.csv")
message("Using:\n  ", ALIGN_CSV, "\n  ", ALIGN_COHORT_CSV)

## Panel B y-axis: "log2"   = Spearman(Delta log2, rho) from DeltaAIPA, same metric as Panels A and C (no CI)
##                 "hedges" = Spearman(Hedges g, rho) computed above, with 95% bootstrap CI
B_Y_SOURCE      <- "log2"
MIN_GENES_ALIGN <- 5    # Panel A: grey if fewer genes per system
MIN_SIG_GENES   <- 10   # Panel C: faded + dagger if fewer AIPA-significant genes

## ---- labels ----------------------------------------------------------------
LABEL_GSE3365 <- "Crohn"
COH_ORDER <- c("ASD (GPL570)", "ASD (GPL6244)", "Allergy", "Sepsis", "Dementia", LABEL_GSE3365, "SLE")
ALIGN_LABELS <- c("ASD 570" = "ASD (GPL570)", "ASD 6244" = "ASD (GPL6244)", "Allergy" = "Allergy",
                  "Sepsis" = "Sepsis", "Dementia" = "Dementia", "IBD" = LABEL_GSE3365, "SLE" = "SLE")
ID_LABELS <- c(GSE18123_GPL570 = "ASD (GPL570)", GSE18123_GPL6244 = "ASD (GPL6244)",
               GSE141631_GPL17586 = "Allergy", GSE185263_RNAseq = "Sepsis",
               GSE140829_GPL15988 = "Dementia", GSE3365_GPL96 = LABEL_GSE3365, GSE65391_GPL10558 = "SLE")
SYS_SHORT <- c("Vitamin B1 (Thiamine)" = "B1", "Vitamin B2 (Riboflavin)" = "B2", "Vitamin B3 / NAD" = "B3",
  "Vitamin B5 / CoA" = "B5", "Vitamin B6" = "B6", "Vitamin B7 (Biotin)" = "B7", "Vitamin B9 (Folate)" = "B9",
  "Vitamin B12" = "B12", "Vitamin A" = "Vit A", "Vitamin C" = "Vit C", "Vitamin D" = "Vit D",
  "Vitamin E" = "Vit E", "Vitamin K1/K2" = "Vit K", "Copper" = "Cu", "Iron" = "Fe", "Magnesium" = "Mg",
  "Manganese" = "Mn", "Selenium" = "Se", "Zinc" = "Zn")
check_map <- function(x, map, what) {
  unk <- setdiff(unique(x), names(map)); if (length(unk)) stop("Unmapped ", what, ": ", paste(unk, collapse = ", "))
}

## ---- style (18 cm print style, as in Figures_ASD_Divergence) -----------------
COL_ASD <- "#6A3D9A"; COL_OTH <- "grey35"; BAND <- "#F1ECF6"
COL_NEG <- "#B45432"; COL_POS <- "#24588D"
PLAT_COL <- c(GPL570 = "#2B4C8C", GPL6244 = "#4E8A47")
fs_mm <- function(x) x / ggplot2::.pt
th <- theme_minimal(base_size = 7) +
  theme(panel.grid = element_blank(), axis.text = element_text(size = 6.5, color = "grey10"),
        axis.title = element_text(size = 7), plot.title = element_text(face = "bold", size = 8.5, margin = margin(b = 2)),
        plot.subtitle = element_text(size = 6.5, color = "grey30", margin = margin(b = 3)),
        legend.text = element_text(size = 6.5), legend.title = element_text(size = 6.6),
        strip.text = element_text(size = 6.8, face = "bold"),
        legend.key.size = unit(8, "pt"), plot.margin = margin(4, 6, 4, 4))
wrap_cap <- function(x, w = 150) paste(strwrap(x, w), collapse = "\n")
y_asd <- which(rev(COH_ORDER) %in% COH_ORDER[1:2])
save_fig <- function(p, name, h) {
  base <- file.path(out_dir, name)
  ggsave(paste0(base, ".pdf"), p, width = 18, height = h, units = "cm", device = cairo_pdf)
  ggsave(paste0(base, ".png"), p, width = 18, height = h, units = "cm", dpi = 600, bg = "white")
  ggsave(paste0(base, ".tiff"), p, width = 18, height = h, units = "cm", dpi = 600, bg = "white", compression = "lzw")
  message("Saved ", basename(base))
}

# =============================================================================
# 1  MAIN: combined alignment figure
# =============================================================================
## A: heatmap per cofactor system
al <- read.csv(ALIGN_CSV, check.names = FALSE)
check_map(al$Cohort, ALIGN_LABELS, "cohorts (system table)"); check_map(al$System, SYS_SHORT, "systems")
dA <- al %>% mutate(Label = unname(ALIGN_LABELS[Cohort]), Sys = unname(SYS_SHORT[System]),
                    r = ifelse(N_genes >= MIN_GENES_ALIGN, Spearman_Delta_vs_Rho, NA_real_)) %>%
  complete(Label = COH_ORDER, Sys = unname(SYS_SHORT)) %>%
  mutate(Label = factor(Label, levels = rev(COH_ORDER)), Sys = factor(Sys, levels = unname(SYS_SHORT)),
         lab = ifelse(is.finite(r), sub("^(-?)0\\.", "\\1.", sprintf("%.2f", r)), ""))
mA <- ggplot(dA, aes(Sys, Label)) +
  geom_tile(aes(fill = r), color = "white", linewidth = .5) +
  geom_text(aes(label = lab, color = is.finite(r) & abs(r) > .6), size = fs_mm(5.8), show.legend = FALSE) +
  geom_vline(xintercept = c(8.5, 13.5), color = "grey30", linewidth = .35) +
  annotate("rect", xmin = .5, xmax = length(SYS_SHORT) + .5, ymin = min(y_asd) - .5, ymax = max(y_asd) + .5,
           fill = NA, color = COL_ASD, linewidth = .7) +
  scale_fill_gradient2(low = COL_NEG, mid = "white", high = COL_POS, limits = c(-1, 1), na.value = "grey95",
                       name = "Spearman r\n(Delta vs rho)",
                       guide = guide_colorbar(barheight = unit(40, "pt"), barwidth = unit(6, "pt"))) +
  scale_color_manual(values = c(`TRUE` = "white", `FALSE` = "grey10")) +
  scale_x_discrete(position = "top") +
  labs(title = "A  Disease shift versus AIPA-H association, per cofactor system",
       subtitle = paste0("Spearman r across genes: disease shift (Delta, log2 disease - Control) vs gene-AIPA-H association ",
                         "(rho, disease samples).\nPositive = genes higher in disease are linked to the TH1/Tfh/Treg/Tr1-like pole. ",
                         "Descriptive; grey = fewer than ", MIN_GENES_ALIGN, " genes."),
       x = NULL, y = NULL) +
  th + theme(axis.text.x.top = element_text(face = "bold", size = 6.5))

## cohort-level table
ca <- read.csv(ALIGN_COHORT_CSV, check.names = FALSE)
check_map(ca$Cohort, ALIGN_LABELS, "cohorts (cohort table)")
ca <- ca %>% mutate(Label = unname(ALIGN_LABELS[Cohort]), IsASD = Label %in% COH_ORDER[1:2],
                    N_disc = N_RhoSig - N_RhoSig_Agree)

## B: AIPA-H displacement vs overall alignment (displacement from R_res, this run)
check_map(R_res$Cohort, ID_LABELS, "cohorts (this run)")
disp <- R_res %>% filter(Version == "Primary", Layer == "All genes") %>%
  transmute(Label = unname(ID_LABELS[Cohort]), Disp_g = AIPA_H_displacement_g,
            rho_g = Alignment_rho, lo_g = CI95_low, hi_g = CI95_high)
sc <- ca %>% left_join(disp, by = "Label")
if (any(!is.finite(sc$Disp_g))) stop("AIPA-H displacement missing for: ", paste(sc$Label[!is.finite(sc$Disp_g)], collapse = ", "))
if (B_Y_SOURCE == "hedges") {
  sc <- sc %>% mutate(y = rho_g, lo = lo_g, hi = hi_g)
  yl <- "Overall alignment, Spearman r\n(Hedges' g vs AIPA-H r; 95% CI)"
} else {
  sc <- sc %>% mutate(y = Spearman_Delta_vs_Rho)
  yl <- "Overall alignment, Spearman r (Delta vs rho)"
}
xl <- ceiling(max(abs(sc$Disp_g)) * 1.3 * 10) / 10
mB <- ggplot(sc, aes(Disp_g, y)) +
  annotate("rect", xmin = 0, xmax = Inf, ymin = 0, ymax = Inf, fill = BAND) +
  geom_hline(yintercept = 0, linetype = "22", color = "grey45", linewidth = .3) +
  geom_vline(xintercept = 0, linetype = "22", color = "grey45", linewidth = .3) +
  {if (B_Y_SOURCE == "hedges") geom_errorbar(aes(ymin = lo, ymax = hi, color = IsASD), width = 0, linewidth = .45, alpha = .6)} +
  geom_point(aes(color = IsASD), size = 2) +
  {if (requireNamespace("ggrepel", quietly = TRUE))
     ggrepel::geom_text_repel(aes(label = Label, color = IsASD), size = fs_mm(6), seed = 1,
                              box.padding = .4, point.padding = .3, min.segment.length = .2,
                              segment.color = "grey60", segment.size = .25)
   else geom_text(aes(label = Label, color = IsASD), vjust = -1, size = fs_mm(6))} +
  scale_color_manual(values = c(`TRUE` = COL_ASD, `FALSE` = COL_OTH), guide = "none") +
  coord_cartesian(xlim = c(-xl, xl), ylim = c(-1, 1)) +
  labs(title = "B  AIPA-H displacement vs overall alignment",
       subtitle = "Per cohort, all cofactor genes; shaded = shifted toward and\naligned with the TH1/Tfh/Treg/Tr1-like pole",
       x = "AIPA-H displacement (Hedges' g, disease - Control)", y = yl) + th

## C: sign concordance of AIPA-significant genes
cc <- ca %>% select(Label, IsASD, Concordant = N_RhoSig_Agree, Discordant = N_disc) %>%
  pivot_longer(c(Concordant, Discordant), names_to = "Sign", values_to = "n") %>%
  group_by(Label) %>% mutate(frac = n / sum(n), tot = sum(n), few = tot < MIN_SIG_GENES) %>% ungroup() %>%
  mutate(Label = factor(Label, levels = rev(COH_ORDER)))
mC <- ggplot(cc, aes(frac, Label, fill = Sign)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = min(y_asd) - .5, ymax = max(y_asd) + .5, fill = BAND) +
  geom_col(aes(alpha = few), width = .7, color = "white", linewidth = .3) +
  scale_alpha_manual(values = c(`FALSE` = 1, `TRUE` = .4), guide = "none") +
  geom_vline(xintercept = .5, linetype = "22", color = "grey30", linewidth = .3) +
  geom_text(data = cc %>% filter(Sign == "Concordant"),
            aes(x = 1.03, label = paste0(n, "/", tot, ifelse(few, " †", ""))),
            hjust = 0, size = fs_mm(6), color = "grey30") +
  scale_fill_manual(values = c(Concordant = COL_POS, Discordant = COL_NEG), name = NULL,
                    labels = c(Concordant = "Same sign (Delta, rho)", Discordant = "Opposite sign")) +
  scale_x_continuous(labels = scales::percent, breaks = c(0, .5, 1)) +
  scale_y_discrete(drop = FALSE) + coord_cartesian(xlim = c(0, 1), clip = "off") +
  labs(title = "C  AIPA-significant genes (FDR < 0.05)",
       subtitle = "Share with the same sign of Delta and rho",
       x = "Share of genes", y = NULL) +
  th + theme(legend.position = "bottom", plot.margin = margin(4, 30, 4, 4))

main_fig <- mA / (mB | mC) + plot_layout(heights = c(1, 1.05)) +
  plot_annotation(caption = wrap_cap(paste0(
    "Delta = log2 disease - Control (Volcano_Labeled_Genes, completed from Gene_Disease_vs_Control); ",
    "rho = Spearman correlation of each gene with AIPA-H within disease samples (BH-FDR per cohort). ",
    "Positive alignment: genes higher in disease are those linked to the TH1/Tfh/Treg/Tr1-like pole. ",
    "AIPA-H displacement = Hedges' g of AIPA-H, disease - Control. ",
    "† fewer than ", MIN_SIG_GENES, " AIPA-significant genes (share unstable, faded). ",
    "Correlations across genes are descriptive (genes are not independent).")),
    theme = theme(plot.caption = element_text(size = 6.2, color = "grey35", hjust = 0)))
save_fig(main_fig, "Figure_DeltaAIPA_Alignment_Combined_v7", 16)

# =============================================================================
# 2  SUPPLEMENT: ASD layer alignment (former Figure 14 without displacement panel)
# =============================================================================
lay4 <- c("CAS", "CPS", "CUS", "CRS")
lay_lev <- c("All genes", lay4)

## A: ASD alignment by layer, grouped by platform
pp <- R_res %>% filter(grepl("GSE18123", Cohort), grepl("Permutation", Version))
perm_lab <- paste0("CUS vs mean(CAS, CPS): ",
  paste(sprintf("%s p = %.2f", sub("GSE18123_", "", pp$Cohort), pp$Perm_p), collapse = "; "),
  " (layer-label permutation)")
dE <- R_res %>% filter(grepl("GSE18123", Cohort), Version == "Primary", Layer %in% lay4) %>%
  mutate(Platform = sub("GSE18123_", "", Cohort), Layer = factor(Layer, levels = lay4))
sA <- ggplot(dE, aes(Layer, Alignment_rho, fill = Platform)) +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  geom_errorbar(aes(ymin = CI95_low, ymax = CI95_high),
                position = position_dodge(width = 0.8), width = 0.18, linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.2f", Alignment_rho), y = -0.2, colour = Platform),
            position = position_dodge(width = 0.8), size = fs_mm(6.2), fontface = "bold", show.legend = FALSE) +
  scale_colour_manual(values = PLAT_COL, guide = "none") +
  scale_fill_manual(values = PLAT_COL, name = NULL) +
  scale_y_continuous(limits = c(-0.25, 0.9), breaks = seq(0, 0.8, 0.2)) +
  labs(x = NULL, y = expression("Gene-level alignment " * rho * " (95% CI)"),
       title = "A  ASD: alignment by layer", subtitle = perm_lab) +
  th + theme(legend.position = "bottom")

## B: robustness (AIPA-H-adjusted shift; control-derived axis)
dB <- R_res %>% filter(grepl("GSE18123", Cohort), Layer %in% lay_lev,
                       Version %in% c("AIPA-H-adjusted shift", "Ctrl-derived axis")) %>%
  mutate(Cohort = unname(ID_LABELS[Cohort]),
         Layer = factor(Layer, levels = lay_lev, labels = c("All", lay4)),
         Version = factor(Version, levels = c("AIPA-H-adjusted shift", "Ctrl-derived axis"),
                          labels = c("Shift adjusted for AIPA-H position",
                                     "AIPA-H coupling from healthy controls")))
sB <- ggplot(dB, aes(Layer, Alignment_rho, colour = Version)) +
  geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.3) +
  geom_pointrange(aes(ymin = CI95_low, ymax = CI95_high),
                  position = position_dodge(width = 0.55), size = 0.25, linewidth = 0.5) +
  facet_wrap(~Cohort) +
  scale_colour_manual(values = c("Shift adjusted for AIPA-H position" = "#8FB4D9",
                                 "AIPA-H coupling from healthy controls" = "#D9A441"), name = NULL) +
  labs(x = NULL, y = expression("Alignment " * rho * " (95% CI)"),
       title = "B  ASD: robustness of layer alignment") +
  th + theme(legend.position = "bottom", axis.text.x = element_text(size = 6))

## C: mean disease shift per layer (single-layer, non-shared genes)
dC <- direction %>% filter(grepl("GSE18123", cohort), Layer %in% lay4) %>%
  mutate(Cohort = unname(ID_LABELS[cohort]), Layer = factor(Layer, levels = lay4))
sC <- ggplot(dC, aes(Layer, Mean_delta, fill = Mean_delta > 0)) +
  geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.3) +
  geom_col(width = 0.6) + facet_wrap(~Cohort) +
  scale_fill_manual(values = c(`TRUE` = COL_POS, `FALSE` = COL_NEG), guide = "none") +
  labs(x = NULL, y = "Mean ASD vs Control Hedges' g",
       title = "C  ASD: mean shift per layer") + th

supp_fig <- sA / (sB | sC) + plot_layout(heights = c(1, 1)) +
  plot_annotation(caption = wrap_cap(paste0(
    "Alignment = Spearman correlation across genes between disease-vs-Control Hedges' g and the gene's Spearman ",
    "correlation with AIPA-H (disease samples); 95% CI from ", n_boot, " gene bootstraps. ",
    "CAS acquisition, CPS processing, CUS utilization, CRS (define). ",
    "Panel C: single-layer, non-shared genes.")),
    theme = theme(plot.caption = element_text(size = 6.2, color = "grey35", hjust = 0)))
save_fig(supp_fig, "Figure_Supp_ASD_Layer_Alignment_v7", 15)

message("All outputs in: ", out_dir)
