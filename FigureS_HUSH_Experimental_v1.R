#!/usr/bin/env Rscript
###############################################################################
# FigureS_HUSH_Experimental_v1.R
#
# Supplementary figure: experimental HUSH depletion raises SLC52A2 and SLC5A6,
# by a mechanism that is not direct H3K9me3 repression of either locus.
#
#   A  SLC52A2 and SLC5A6 across the HUSH contrasts, with BH q
#   B  Promoter partners (FBXL6, ATRAID) and neutral genes, same contrasts
#   C  Distance from each locus to the nearest H3K9me3 domain in HeLa
#   D  Proposed indirect mechanism, intermediate labelled unknown
#
# ONE CORRECTION TO THE PANEL PLAN, deliberate and visible in the output.
#   There are not five HUSH knockdown contrasts. shTASOR is a failed
#   perturbation: it reproduces 28% of the MPP8 signature against an
#   empty-vector null that already reproduces 15%, and it shares control
#   samples with the arms it would be compared to, which inflates its
#   apparent agreement. It is plotted, in grey, under its own heading, so a
#   reader sees it and sees why it is not counted. Calling it a fifth
#   confirming contrast would not survive a reviewer who opens GSE135765.
#   Genuine contrasts: shMPP8 (batch 2), shPPHLN1 (batch 2), shMPP8 (batch 1),
#   plus shMPP8 in HeLa as a second cell type.
#
# INPUTS
#   GSE135765 full per-contrast tables (gene, logFC, P, adjP, pctile)
#   GSE63116_HeLa_H3K9me3_windowScores.txt.gz   (hg19, 1 kb windows)
#
# Author: Albion Dervishi
###############################################################################

options(stringsAsFactors = FALSE, width = 180)
suppressPackageStartupMessages({
  library(ggplot2); library(patchwork)
})

KD_DIR  <- path.expand("~/Desktop/TAO/GSE135765/HUSH_KD_SLC52A2_v2")
K9_FILE <- path.expand("~/Desktop/TAO/GSE63116/GSE63116_HeLa_H3K9me3_windowScores.txt.gz")
OUT_DIR <- path.expand("~/Desktop/TAO/GSE135765/FigureS_HUSH_Experimental_v1")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

## ===========================================================================
## CONTRASTS  (order, label and status all explicit)
## ===========================================================================

CONTRASTS <- data.frame(
  file  = c("GSE135765_full_shMPP8_v2.csv",
            "GSE135765_full_shPPHLN1_v2.csv",
            "GSE135765_full_shMPP8_B1_v2.csv",
            "GSE135765_full_shMPP8_HeLa_v2.csv",
            "GSE135765_full_shTASOR_v2.csv",
            "GSE135765_full_NULL_Empty_vs_Control_v2.csv"),
  label = c("shMPP8\nHFF b2", "shPPHLN1\nHFF b2", "shMPP8\nHFF b1",
            "shMPP8\nHeLa", "shTASOR\nHFF b2", "empty vector\ncontrol"),
  status = c("HUSH depleted", "HUSH depleted", "HUSH depleted",
             "HUSH depleted", "failed knockdown", "control")
)
CONTRASTS$label <- factor(CONTRASTS$label, levels = CONTRASTS$label)

TRANSPORTERS <- c("SLC52A2", "SLC5A6")
PARTNERS     <- c("FBXL6", "ATRAID")
NEUTRAL      <- c("ACTB","GAPDH","TUBB","RPL13A","PPIA","B2M","SDHA","YWHAZ","HPRT1","TBP")

ACCENT <- "#2563EB"; GREY <- "#9CA3AF"; PALE <- "#D1D5DB"
INK    <- "#111827"; QUIET <- "#6B7280"; WARN <- "#B45309"

## ===========================================================================
## LOAD
## ===========================================================================

read_one <- function(f) {
  p <- file.path(KD_DIR, f)
  if (!file.exists(p)) stop("not found: ", p)
  tb <- read.csv(p)
  stopifnot(all(c("gene","logFC","adjP") %in% colnames(tb)))
  tb
}
RES <- lapply(CONTRASTS$file, read_one); names(RES) <- as.character(CONTRASTS$label)

pull <- function(genes) {
  do.call(rbind, lapply(names(RES), function(k) {
    tb <- RES[[k]]; i <- match(genes, tb$gene)
    data.frame(contrast = k, gene = genes,
               logFC = tb$logFC[i], q = tb$adjP[i],
               status = CONTRASTS$status[match(k, as.character(CONTRASTS$label))])
  }))
}

A <- pull(TRANSPORTERS)
B <- pull(PARTNERS)

Nraw <- pull(NEUTRAL)
Nsum <- do.call(rbind, lapply(split(Nraw, Nraw$contrast), function(d)
  data.frame(contrast = d$contrast[1], gene = "neutral genes (n=10)",
             logFC = median(d$logFC, na.rm = TRUE), q = NA_real_,
             status = d$status[1])))
B <- rbind(B, Nsum)

for (d in list(A, B)) if (any(is.na(d$logFC)))
  warning("missing genes: ", paste(unique(d$gene[is.na(d$logFC)]), collapse = ", "))

A$contrast <- factor(A$contrast, levels = levels(CONTRASTS$label))
B$contrast <- factor(B$contrast, levels = levels(CONTRASTS$label))
B$gene     <- factor(B$gene, levels = c(PARTNERS, "neutral genes (n=10)"))

qlab <- function(q) ifelse(is.na(q), "", sprintf("%.3g", q))

## ===========================================================================
## PANEL A / B
## ===========================================================================

bar_panel <- function(d, pal, title, subtitle, show_q) {
  p <- ggplot(d, aes(x = contrast, y = logFC, fill = gene)) +
    geom_hline(yintercept = 0, linewidth = 0.4, colour = INK) +
    geom_col(position = position_dodge(width = 0.75), width = 0.66) +
    scale_fill_manual(values = pal, name = NULL) +
    labs(title = title, subtitle = subtitle, x = NULL, y = "log2 fold change") +
    theme_minimal(base_size = 9.5) +
    theme(panel.grid.major.x = element_blank(),
          panel.grid.minor = element_blank(),
          plot.title = element_text(face = "bold", size = 11),
          plot.subtitle = element_text(colour = QUIET, size = 8.5),
          axis.text.x = element_text(size = 7.6, lineheight = 0.95),
          legend.position = "top", legend.text = element_text(size = 8))
  if (show_q)
    p <- p + geom_text(aes(label = qlab(q),
                           y = pmax(logFC, 0) + 0.035),
                       position = position_dodge(width = 0.75),
                       size = 2.3, colour = QUIET, vjust = 0)
  ## mark the two columns that are not evidence
  p + annotate("rect", xmin = 4.5, xmax = 6.5, ymin = -Inf, ymax = Inf,
               fill = "grey70", alpha = 0.10)
}

pA <- bar_panel(A, setNames(c(ACCENT, GREY), TRANSPORTERS),
                "A  Vitamin transporters rise on HUSH depletion",
                "BH-adjusted p above each bar; shaded columns are not confirming contrasts",
                TRUE)

pB <- bar_panel(B, setNames(c("#60A5FA", "#A7B0BB", PALE), levels(B$gene)),
                "B  Promoter partners move with them",
                "FBXL6 lies 141 bp from SLC52A2, ATRAID 228 bp from SLC5A6, both divergent",
                FALSE)

## ===========================================================================
## PANEL C -- distance to the nearest H3K9me3 domain (hg19)
## ===========================================================================

REGIONS <- data.frame(
  name = c("SLC52A2", "SLC5A6", "ACTB", "GAPDH", "ZNF cluster chr19"),
  kind = c("test", "test", "negative control", "negative control", "positive control"),
  chr  = c("8", "2", "7", "12", "19"),
  start= c(145582273, 27422455, 5566779, 6643585, 52000000),
  end  = c(145584932, 27435136, 5570232, 6647537, 53000000)
)

k9 <- read.delim(gzfile(K9_FILE), check.names = FALSE)
names(k9)[1:3] <- c("Chr","Start","End")
k9$Chr <- sub("^chr", "", as.character(k9$Chr))

REGIONS$n_windows <- NA_integer_
REGIONS$dist_kb   <- NA_real_
for (i in seq_len(nrow(REGIONS))) {
  w <- k9[k9$Chr == REGIONS$chr[i], ]
  inside <- sum(w$End > REGIONS$start[i] & w$Start < REGIONS$end[i])
  REGIONS$n_windows[i] <- inside
  if (inside > 0) { REGIONS$dist_kb[i] <- 0 } else {
    mid <- (REGIONS$start[i] + REGIONS$end[i]) / 2
    REGIONS$dist_kb[i] <- min(pmin(abs(w$Start - mid), abs(w$End - mid))) / 1000
  }
}
print(REGIONS)
write.csv(REGIONS, file.path(OUT_DIR, "PanelC_H3K9me3_distance_v1.csv"), row.names = FALSE)

REGIONS$name <- factor(REGIONS$name, levels = rev(REGIONS$name))
pC <- ggplot(REGIONS, aes(x = dist_kb, y = name, colour = kind)) +
  geom_segment(aes(x = 0, xend = dist_kb, yend = name), linewidth = 0.7) +
  geom_point(size = 3) +
  geom_text(aes(label = ifelse(n_windows > 0,
                               sprintf("%d windows", n_windows),
                               sprintf("%.0f kb", dist_kb))),
            hjust = -0.25, size = 2.9, colour = INK) +
  scale_colour_manual(values = c("test" = ACCENT, "negative control" = GREY,
                                 "positive control" = "#047857"), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.28))) +
  labs(title = "C  Neither locus carries an H3K9me3 domain in HeLa",
       subtitle = "distance from each region to the nearest domain, GSE63116 wild-type, 1 kb windows",
       x = "distance to nearest H3K9me3 domain (kb)", y = NULL) +
  theme_minimal(base_size = 9.5) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", size = 11),
        plot.subtitle = element_text(colour = QUIET, size = 8.5),
        legend.position = "top", legend.text = element_text(size = 8))

## ===========================================================================
## PANEL D -- the mechanism, with the intermediate named as unknown
## ===========================================================================

bxs <- data.frame(
  id   = c("hush","unk","out","direct"),
  x    = c(0.5, 3.1, 5.9, 3.1),
  y    = c(2.0, 2.0, 2.0, 0.55),
  w    = c(2.0, 2.2, 2.0, 2.2),
  h    = c(0.95, 0.95, 0.95, 0.80),
  lab  = c("HUSH depleted",
           "?\nintermediate unknown",
           "SLC52A2, SLC5A6\nup ~1.3x",
           "direct H3K9me3 repression"),
  kind = c("plain","unknown","plain","excluded")
)
arrows <- data.frame(x = c(1.5, 4.2), xend = c(2.0, 4.9), y = c(2.0, 2.0), yend = c(2.0, 2.0))

pD <- ggplot() +
  geom_rect(data = bxs,
            aes(xmin = x - w/2, xmax = x + w/2, ymin = y - h/2, ymax = y + h/2,
                colour = kind, fill = kind, linetype = kind), linewidth = 0.6) +
  geom_segment(data = arrows, aes(x = x, xend = xend, y = y, yend = yend),
               arrow = arrow(length = unit(0.16, "cm"), type = "closed"),
               linewidth = 0.5, colour = INK) +
  geom_text(data = bxs, aes(x = x, y = y, label = lab), size = 2.95,
            colour = INK, lineheight = 0.95) +
  annotate("segment", x = 2.1, xend = 4.1, y = 0.95, yend = 0.15,
           colour = WARN, linewidth = 0.6) +
  annotate("segment", x = 4.1, xend = 2.1, y = 0.95, yend = 0.15,
           colour = WARN, linewidth = 0.6) +
  annotate("text", x = 5.9, y = 0.55, size = 2.8, colour = WARN,
           label = "excluded: no domain\nwithin 300 kb") +
  annotate("text", x = 3.1, y = 2.80, size = 2.7, colour = QUIET,
           label = "candidates not separable here: interferon (ISG +6.5 in the same arms),\nglobal transcriptional state, long-range contact with the 3' LTR cluster") +
  scale_colour_manual(values = c(plain = INK, unknown = WARN, excluded = GREY)) +
  scale_fill_manual(values = c(plain = "white", unknown = "#FEF3C7", excluded = "#F3F4F6")) +
  scale_linetype_manual(values = c(plain = "solid", unknown = "dashed", excluded = "dashed")) +
  coord_cartesian(xlim = c(-0.7, 7.2), ylim = c(0, 3.2)) +
  labs(title = "D  Proposed mechanism: HUSH-associated but indirect",
       subtitle = "no step between HUSH loss and the transporters is established by these data") +
  theme_void(base_size = 9.5) +
  theme(legend.position = "none",
        plot.title = element_text(face = "bold", size = 11, hjust = 0),
        plot.subtitle = element_text(colour = QUIET, size = 8.5, hjust = 0))

## ===========================================================================
## ASSEMBLE
## ===========================================================================

fig <- (pA | pB) / (pC | pD) +
  plot_annotation(
    caption = paste(
      "GSE135765 (HUSH knockdown RNA-seq, HFF and HeLa) and GSE63116 (H3K9me3 ChIP-seq, HeLa).",
      "shTASOR is shown for completeness but is a failed knockdown and is not counted as a confirming contrast.",
      "GSE135765 contains no JAK-inhibitor arm, so de-repression and interferon response cannot be separated within it.",
      sep = "\n"),
    theme = theme(plot.caption = element_text(colour = QUIET, size = 7.4, hjust = 0)))

ggsave(file.path(OUT_DIR, "FigureS_HUSH_Experimental_v1.pdf"), fig,
       width = 11.2, height = 8.4, useDingbats = FALSE)
ggsave(file.path(OUT_DIR, "FigureS_HUSH_Experimental_v1.png"), fig,
       width = 11.2, height = 8.4, dpi = 300)

write.csv(rbind(A, B), file.path(OUT_DIR, "PanelAB_values_v1.csv"), row.names = FALSE)
cat("\nwritten to:", OUT_DIR, "\n")
print(fig)
###############################################################################
