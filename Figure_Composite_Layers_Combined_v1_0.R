# =============================================================================
# Figure_Composite_Layers_Combined_v1_0.R
#
# Standalone: merges manuscript Figure 12 (five-cofactor composite) and Figure 13
# (layer profiles Vit A, D, K, Fe) into ONE figure. Nothing is recalculated.
#   A  Composite CUSG, disease vs Control (forest)
#   B  Direct pole contrast, composite (heatmap)
#   C  Which layer moves: composite
#   D  Vit A   E  Vit D   F  Vit K   G  Fe   (which layer moves)
#
# INPUTS: Figure_ASD_vs_Cohorts_CUSG_<Set>_Log2_v1_0_Tables.xlsx for
#         Composite5, VitA, VitD, VitK, Iron (from ASD_vs_Cohorts_CUSG_Log2_v1_1.R).
#         Expected under COF_ROOT/ASD_vs_Cohorts_CUSG_Log2_v1_0/<Set>/; if not there,
#         searched under SEARCH_ROOT (newest copy used, all copies printed).
# OUTPUT: COF_ROOT/Figure_Composite_Layers_Combined_v1_0/ (pdf, png, tiff)
# =============================================================================
suppressPackageStartupMessages({
  library(readxl); library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
})

COF_ROOT    <- Sys.getenv("COF_ROOT", path.expand("~/Desktop/TAO/Cofactors/Chat GPT Cofactors /Data_Excel_v5"))
CUSG_ROOT   <- file.path(COF_ROOT, "ASD_vs_Cohorts_CUSG_Log2_v1_0")
SEARCH_ROOT <- path.expand("~/Desktop/TAO")
OUT_DIR     <- file.path(COF_ROOT, "Figure_Composite_Layers_Combined_v1_0")
TAG <- "v1_0"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

FIG_W_CM <- 18
ROW_H    <- c(top = 6.0, comp = 4.6, vit = 3.6)   # cm per row; total height computed below
LAYER_SETS <- c(VitA = "Vit A", VitD = "Vit D", VitK = "Vit K", Iron = "Fe")

## ---- labels ---------------------------------------------------------------------
LABEL_GSE3365 <- "Crohn"
COH_ORDER <- c("ASD (GPL570)", "ASD (GPL6244)", "Allergy", "Sepsis", "Dementia", LABEL_GSE3365, "SLE")
G_LIM <- 1.2

## ---- style (same as Figures_ASD_Divergence) ---------------------------------------
COL_ASD <- "#6A3D9A"; COL_OTH <- "grey35"; COL_POOL <- "#3B1F5E"; BAND <- "#F1ECF6"
COL_NEG <- "#B45432"; COL_POS <- "#24588D"
pole_cols <- c(Adaptive = COL_POS, Effector = COL_NEG)
fs_mm <- function(x) x / ggplot2::.pt
th <- theme_minimal(base_size = 7) +
  theme(panel.grid = element_blank(), axis.text = element_text(size = 6.5, color = "grey10"),
        axis.title = element_text(size = 7), plot.title = element_text(face = "bold", size = 8.5, margin = margin(b = 2)),
        plot.subtitle = element_text(size = 6.5, color = "grey30", margin = margin(b = 3)),
        legend.text = element_text(size = 6.5), legend.title = element_text(size = 6.6),
        legend.key.size = unit(8, "pt"), plot.margin = margin(4, 6, 4, 4))
plab <- function(p) ifelse(!is.finite(p), "", ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p)))
wrap_cap <- function(x, w = 150) paste(strwrap(x, w), collapse = "\n")
relabel <- function(x) ifelse(x == "Crohn", LABEL_GSE3365, x)

## ---- inputs ------------------------------------------------------------------------
find_table <- function(set) {
  fn <- paste0("Figure_ASD_vs_Cohorts_CUSG_", set, "_Log2_v1_0_Tables.xlsx")
  p <- file.path(CUSG_ROOT, set, fn)
  if (file.exists(p)) return(p)
  hits <- list.files(SEARCH_ROOT, pattern = paste0("^", fn, "$"), recursive = TRUE, full.names = TRUE)
  if (!length(hits)) stop("Not found under ", SEARCH_ROOT, ": ", fn, "\nRun ASD_vs_Cohorts_CUSG_Log2_v1_1.R first.")
  hits <- hits[order(file.mtime(hits), decreasing = TRUE)]
  if (length(hits) > 1) message("Several copies of ", fn, ":\n  ", paste(hits, collapse = "\n  "))
  hits[1]
}
read_set <- function(set) {
  f <- find_table(set); message("Using ", f)
  list(A = read_excel(f, "A_CUSG_disease_vs_control"), C = read_excel(f, "C_Layer_profile"),
       D = read_excel(f, "D_Direct_pole_contrast"))
}

## ---- panel builders (from Figures_ASD_Divergence_v1_1.R) -----------------------------
forest <- function(tabA, title, subtitle) {
  lv <- c(COH_ORDER[1:2], "ASD pooled", COH_ORDER[-(1:2)])
  d <- tabA %>% mutate(Label = relabel(Label), pooled = Label == "ASD pooled",
                       IsASD = as.logical(IsASD) | pooled) %>%
    complete(Label = lv) %>%
    mutate(Label = factor(Label, levels = rev(lv)), col = ifelse(IsASD %in% TRUE, COL_ASD, COL_OTH))
  y_asd <- which(rev(lv) %in% c(COH_ORDER[1:2], "ASD pooled"))
  xA <- max(1, ceiling(max(abs(c(d$CI_low, d$CI_high)), na.rm = TRUE) * 2) / 2)
  ggplot(d, aes(y = Label)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = min(y_asd) - .5, ymax = max(y_asd) + .5, fill = BAND) +
    geom_vline(xintercept = 0, linetype = "22", color = "grey45", linewidth = .3) +
    geom_segment(data = filter(d, is.finite(g)), aes(x = CI_low, xend = CI_high, yend = Label, color = col), linewidth = .55) +
    geom_point(data = filter(d, is.finite(g)), aes(x = g, color = col, shape = pooled, size = pooled), fill = COL_POOL) +
    geom_text(data = filter(d, is.finite(g)), aes(x = xA * 1.06, label = plab(p)), hjust = 0, size = fs_mm(6.0), color = "grey20") +
    scale_color_identity() + scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 23), guide = "none") +
    scale_size_manual(values = c(`FALSE` = 1.5, `TRUE` = 2.3), guide = "none") +
    scale_y_discrete(drop = FALSE) +
    scale_x_continuous(breaks = seq(-xA, xA, if (xA > 1.5) 1 else .5)) + coord_cartesian(xlim = c(-xA, xA), clip = "off") +
    labs(title = title, subtitle = subtitle,
         x = "Hedges' g, disease vs Control\n<- utilization > supply      supply > utilization ->", y = NULL) +
    th + theme(plot.margin = margin(4, 40, 4, 4))
}

pole_heat <- function(tabD, title, subtitle = "TH1/Tfh/Treg/Tr1-like vs TH2/TH17; * p < 0.05") {
  d <- tabD %>% mutate(Label = relabel(Label)) %>%
    complete(Label = COH_ORDER, Layer = c("CAS", "CPS", "CUS", "CUSG")) %>%
    mutate(Label = factor(Label, levels = rev(COH_ORDER)), Layer = factor(Layer, levels = c("CAS", "CPS", "CUS", "CUSG")),
           lab = ifelse(is.finite(g), paste0(sprintf("%.2f", g), ifelse(is.finite(p) & p < .05, "*", "")), ""))
  y_asd <- which(rev(COH_ORDER) %in% COH_ORDER[1:2])
  ggplot(d, aes(Layer, Label)) +
    geom_tile(aes(fill = g), color = "white", linewidth = .5) +
    geom_text(aes(label = lab, color = is.finite(g) & abs(g) > .7), size = fs_mm(6.0), show.legend = FALSE) +
    annotate("rect", xmin = .5, xmax = 4.5, ymin = min(y_asd) - .5, ymax = max(y_asd) + .5,
             fill = NA, color = COL_ASD, linewidth = .7) +
    scale_fill_gradient2(low = COL_NEG, mid = "white", high = COL_POS, limits = c(-G_LIM, G_LIM),
                         oob = scales::squish, na.value = "grey95", name = "Hedges' g",
                         guide = guide_colorbar(barheight = unit(40, "pt"), barwidth = unit(6, "pt"))) +
    scale_color_manual(values = c(`TRUE` = "white", `FALSE` = "grey10")) +
    scale_x_discrete(position = "top") +
    labs(title = title, subtitle = subtitle, x = NULL, y = NULL) +
    th + theme(axis.text.x.top = element_text(face = "bold"))
}

layer_profile <- function(tabC, title, subtitle = NULL, legend = FALSE, strips = TRUE) {
  d <- tabC %>% mutate(Label = factor(relabel(Label), levels = COH_ORDER),
                       Layer = factor(Layer, levels = c("CAS", "CPS", "CUS")), sig = as.logical(sig))
  miss <- tibble(Label = factor(setdiff(COH_ORDER, as.character(unique(d$Label))), levels = COH_ORDER))
  ggplot(d, aes(Layer, mean, color = Class, group = Class)) +
    {if (nrow(miss)) geom_text(data = miss, aes(x = 2, y = 0, label = "layer not\ndefined"), inherit.aes = FALSE,
                               size = fs_mm(6), color = "grey55", fontface = "italic", lineheight = .9)} +
    geom_rect(data = d %>% filter(as.logical(IsASD)) %>% distinct(Label),
              aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf), inherit.aes = FALSE, fill = BAND) +
    geom_hline(yintercept = 0, linetype = "22", color = "grey40", linewidth = .3) +
    geom_line(position = position_dodge(.45), linewidth = .35, alpha = .6) +
    geom_errorbar(aes(ymin = CI_low, ymax = CI_high), width = 0, position = position_dodge(.45), linewidth = .45) +
    geom_point(aes(fill = ifelse(sig, as.character(Class), "none")), shape = 23, size = 1.6, stroke = .5,
               position = position_dodge(.45)) +
    facet_wrap(~ Label, nrow = 1, drop = FALSE) +
    scale_color_manual(values = pole_cols, name = NULL, labels = c(Adaptive = "TH1/Tfh/Treg/Tr1-like", Effector = "TH2/TH17")) +
    scale_fill_manual(values = c(pole_cols, none = "white"), guide = "none") +
    scale_x_discrete(drop = FALSE) +
    labs(title = title, subtitle = subtitle, x = NULL, y = "Log2 FC vs Control") +
    th + theme(legend.position = if (legend) "bottom" else "none",
               strip.text = if (strips) element_text(size = 6.8, face = "bold") else element_blank(),
               panel.spacing.x = unit(3, "pt"), axis.text.x = element_text(size = 6.0))
}

## ---- build -------------------------------------------------------------------------
comp <- read_set("Composite5")
pA <- forest(comp$A, "A  Five-cofactor composite CUSG (log2)", "Mean log2 CUSG of B2, B3, B5, B9, B12; disease vs Control")
pB <- pole_heat(comp$D, "B  Direct pole contrast, composite")
pC <- layer_profile(comp$C, "C  Which layer moves: composite (B2, B3, B5, B9, B12)",
                    subtitle = "Log2 difference to the Control mean per pole; mean, 95% CI; filled: p < 0.05 vs Control")

vit_rows <- lapply(seq_along(LAYER_SETS), function(i) {
  s <- read_set(names(LAYER_SETS)[i])
  layer_profile(s$C, paste0(LETTERS[3 + i], "  ", LAYER_SETS[i], ": which layer moves"),
                legend = i == length(LAYER_SETS))
})

fig <- wrap_plots(c(list((pA | pB) + plot_layout(widths = c(1.15, 1)), pC), vit_rows), ncol = 1) +
  plot_layout(heights = c(ROW_H[["top"]], ROW_H[["comp"]], rep(ROW_H[["vit"]], length(vit_rows)))) +
  plot_annotation(caption = wrap_cap(paste0(
    "CUSG = (CAS + CPS)/2 - CUS on mean log2 layer expression; positive = supply above utilization. ",
    "CAS acquisition, CPS processing, CUS utilization; layer value = mean log2 expression of the layer's genes. ",
    "ASD (GPL570) and ASD (GPL6244) are two platforms of GSE18123; ASD pooled = fixed-effect estimate. ",
    "Pole contrast and layer profiles: TH1/Tfh/Treg/Tr1-like vs TH2/TH17 disease samples; reference = Control mean. ",
    "'Layer not defined' = no measured genes for that cofactor layer in the cohort. Disease = all non-Control samples.")),
    theme = theme(plot.caption = element_text(size = 6.2, color = "grey35", hjust = 0)))

H_CM <- sum(ROW_H[["top"]], ROW_H[["comp"]], ROW_H[["vit"]] * length(vit_rows)) + 1.6
base <- file.path(OUT_DIR, paste0("Figure_Composite_Layers_Combined_", TAG))
ggsave(paste0(base, ".pdf"), fig, width = FIG_W_CM, height = H_CM, units = "cm", device = "pdf", useDingbats = FALSE)
ggsave(paste0(base, ".png"), fig, width = FIG_W_CM, height = H_CM, units = "cm", dpi = 600, bg = "white")
ggsave(paste0(base, ".tiff"), fig, width = FIG_W_CM, height = H_CM, units = "cm", dpi = 600, bg = "white", compression = "lzw")
message("Saved ", basename(base), " (", FIG_W_CM, " x ", H_CM, " cm) in ", OUT_DIR)
