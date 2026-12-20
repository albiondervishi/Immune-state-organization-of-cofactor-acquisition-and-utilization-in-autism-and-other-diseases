###############################################################################
# FIGURE 1 + FIGURE 2 VERSION
#  Figure1_AIPA_HUSH_Main_LogitA.pdf/.png  (manuscript Figure 13)
#     GSE18123 only (GPL570 discovery, GPL6244 internal cross-platform) in all panels
#     A logistic, p = GSE18123 both arms pooled (arm-adjusted); D bar = mean of GPL570 + GPL6244
#  Figure2_AIPA_HUSH_FourCohorts_Validation.pdf/.png (+ _tables.xlsx)
#     same analyses, each cohort shown separately (GSE18123 GPL570, GSE18123 GPL6244, GSE42133, GSE6575)
#     A logistic, B HUSH-ISG coupling, C HUSH by pole, D HUSH by fuel, E HUSH AUC (bar = mean of four cohorts)
#     logistic p in A = pooled four-arm model (arm-adjusted)
###############################################################################
# LOGISTIC PANEL A VERSION (Figure_AIPA_HUSH_Main_Tiers_2col_LogitA.pdf/.png)
# Panel A of the tier figure = logistic regression, outcome ASD (1) vs Control (0):
#   ASD ~ (arm) + z_module + AIPA_z per tier; p = pooled four-arm model.
# Panels B-E unchanged. Old ASD x AIPA-H interaction still saved (sheet Tier_A_interaction_old).
###############################################################################
# Figure: frozen AIPA-H x diagnosis (standard analysis) — UNADJUSTED panel A version
# In the tier figure, panel A shows the ASD x AIPA-H interaction WITHOUT cell proxies (arm only).
# Cell-adjusted estimates are still computed and saved (sheet Tier_A_interaction, column Adjustment).
#
# Input : AIPA_Frozen_CUSG_Validation.xlsx (your AIPA frozen-CD4 + CUSG v1.0 run)
#         sheets Interactions, Studies, SampleData  (CSV 04/05/08 used as fallback)
# Output: Figure_AIPA_Frozen.pdf / .png (180 x 175 mm, 300 dpi)
#         Figure_AIPA_Frozen_FourLines.png (standalone panel C)
#         Figure_AIPA_Frozen_tables.xlsx (data behind panels C and D)
#         Figure_AIPA_Frozen_HUSHbyFuel.png, Figure_AIPA_Frozen_PoleAUC.png (standalone)
#
# A  ASD x AIPA-H interaction (HC3 95% CI), adjusted for arm vs arm + cell proxies
# B  Same interaction per independent study (GSE18123 = GPL570 + GPL6244)
# C  SAM supply and TCA/OXPHOS across frozen AIPA-H thirds, Control vs ASD
# D  HUSH/H3K9 effect on ASD across thirds of SAM supply and TCA/OXPHOS
#    (pole-matched AUC panel saved separately: Figure_AIPA_Frozen_PoleAUC.png)
#
# Note: Mito5_CUS shares genes with SAM_supply / TCA_OXPHOS (NDUFV1, SDHA, MDH2,
# IDH3A, MTHFR, SHMT1/2, MTHFD1, MTR, MTRR), so Mito5_CUSG is not independent
# of them.
###############################################################################
suppressPackageStartupMessages({ library(readxl); library(ggplot2); library(patchwork) })

DIR  <- Sys.getenv("AIPA_OUT", file.path(path.expand("~/Desktop/TAO"), "AIPA_Frozen_CUSG_Validation"))
XLSX <- file.path(DIR, "AIPA_Frozen_CUSG_Validation.xlsx")
rd <- function(sheet, csv) {
  if (file.exists(XLSX) && sheet %in% excel_sheets(XLSX)) return(as.data.frame(read_excel(XLSX, sheet = sheet)))
  f <- file.path(DIR, csv); if (!file.exists(f)) stop("Not found: ", sheet, " / ", f); read.csv(f)
}
R <- rd("Interactions", "04_HC3_ASD_AIPA_Interactions.csv")
S <- rd("Studies", "05_Three_Study_HC3_Effects.csv")
X <- rd("SampleData", "08_Analysis_Sample_Level.csv")
MIN_PER_GROUP <- 5

TS <- as.numeric(Sys.getenv("TEXT_SCALE", "1.68"))  # text size multiplier (1 = original)
HS <- 1 + 0.5 * (TS - 1)                             # figure height grows with text
BLUE <- "#2a78d6"; ORANGE <- "#eb6834"; INK <- "#0b0b0b"; INK2 <- "#52514e"; MUTED <- "#8a8984"; GRID <- "#e6e5e0"
theme_fig <- theme_minimal(base_size = 8.5 * TS) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        panel.grid.major.x = element_line(colour = GRID, linewidth = 0.3),
        axis.text = element_text(colour = INK2), axis.title = element_text(colour = INK2),
        plot.title = element_text(face = "bold", colour = INK, size = 9 * TS), plot.tag = element_text(face = "bold", size = 11 * TS),
        legend.title = element_text(colour = INK2), legend.text = element_text(colour = INK2),
        legend.key.size = unit(3, "mm"), plot.caption = element_text(colour = INK2, size = 6.5 * TS, hjust = 0))
pretty <- c(SAM_supply = "SAM supply", TCA_OXPHOS = "TCA / OXPHOS", HUSH_H3K9 = "HUSH / H3K9",
            NA_sensors = "NA sensors", Sensor_signal = "Sensor signalling",
            IFN_ISG = "IFN-I / ISG", ISG6 = "ISG6 (core ISG)",
            Mito5_CAS = "Mito5 CAS (uptake)", Mito5_CPS = "Mito5 CPS (processing)",
            Mito5_CUS = "Mito5 CUS (utilisation)", Mito5_CUSG = "Mito5 CUSG")
main_feats <- names(pretty)  # features absent from your output are skipped
plab <- function(p) ifelse(p < 0.001, "p<0.001", sprintf("p=%.3f", p))

# ---------------------------------------------------------------- A
A <- R[R$Feature %in% main_feats, ]
A$Feature <- factor(pretty[A$Feature], levels = rev(pretty))
A$Adjustment <- factor(ifelse(A$Adjustment == "Arm", "Arm", "Arm + cell proxies"), levels = c("Arm", "Arm + cell proxies"))
ACOL <- c("Arm" = MUTED, "Arm + cell proxies" = INK)
lab <- A[A$Adjustment == "Arm + cell proxies", ]
xmaxA <- max(A$CI_high, na.rm = TRUE)
pA <- ggplot(A, aes(Beta, Feature, colour = Adjustment)) +
  geom_vline(xintercept = 0, colour = MUTED, linewidth = 0.3, linetype = "dashed") +
  geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0, linewidth = 0.6, position = position_dodge(width = 0.55)) +
  geom_point(size = 2.4, position = position_dodge(width = 0.55)) +
  geom_text(data = lab, aes(x = xmaxA + 0.04, y = Feature, label = plab(P)), hjust = 0, size = 2.3 * TS, colour = INK2,
            inherit.aes = FALSE) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.28))) +
  scale_colour_manual(values = ACOL, name = NULL) +
  labs(x = "ASD x AIPA-H interaction (beta, HC3 95% CI)", y = NULL,
       title = "Does the AIPA-H slope differ in ASD?") +
  theme_fig + theme(legend.position = "bottom")

# ---------------------------------------------------------------- B
Bf <- intersect(c("SAM_supply", "TCA_OXPHOS", "HUSH_H3K9", "IFN_ISG", "Mito5_CUSG"), S$Feature)
B <- S[S$Feature %in% Bf, ]
B$Feature <- factor(pretty[B$Feature], levels = rev(pretty[Bf]))
B$Study <- factor(B$Study)
SCOL <- setNames(c(BLUE, ORANGE, "#1baf7a")[seq_along(levels(B$Study))], levels(B$Study))
pB <- ggplot(B, aes(Beta, Feature, colour = Study)) +
  geom_vline(xintercept = 0, colour = MUTED, linewidth = 0.3, linetype = "dashed") +
  geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0, linewidth = 0.5, position = position_dodge(width = 0.6)) +
  geom_point(aes(size = N), position = position_dodge(width = 0.6)) +
  scale_colour_manual(values = SCOL, name = NULL) + scale_size_continuous(range = c(1.5, 3.2), guide = "none") +
  labs(x = "ASD x AIPA-H interaction (beta, HC3 95% CI)", y = NULL, title = "Per independent study") +
  theme_fig + theme(legend.position = "bottom")

# ---------------------------------------------------------------- C
X$GroupF <- factor(X$Group, levels = c("Control", "ASD"))
X$Third <- NA_character_
for (a in unique(X$Arm)) { i <- which(X$Arm == a & is.finite(X$AIPA_H_FROZEN))
  q <- quantile(X$AIPA_H_FROZEN[i], c(1/3, 2/3))
  X$Third[i] <- ifelse(X$AIPA_H_FROZEN[i] <= q[1], "low", ifelse(X$AIPA_H_FROZEN[i] <= q[2], "mid", "high")) }
X$Third <- factor(X$Third, levels = c("low", "mid", "high"))
LF <- c(SAM_supply = "SAM supply", TCA_OXPHOS = "TCA / OXPHOS")
Cl <- do.call(rbind, lapply(names(LF), function(f) do.call(rbind, lapply(levels(X$GroupF), function(g)
  do.call(rbind, lapply(levels(X$Third), function(t) { v <- X[[paste0("z_", f)]][X$GroupF == g & X$Third == t & !is.na(X$Third)]
    v <- v[is.finite(v)]
    data.frame(Feature = LF[[f]], Group = g, Third = t, N = length(v), Mean = mean(v), SE = sd(v) / sqrt(length(v))) }))))))
Cl$Third <- factor(Cl$Third, levels = c("low", "mid", "high")); Cl$Group <- factor(Cl$Group, levels = c("Control", "ASD"))
Cl$Line <- paste(Cl$Feature, Cl$Group, sep = ", ")
pc <- R[R$Feature %in% names(LF) & R$Adjustment != "Arm", ]
cap <- paste0("Continuous ASD x AIPA-H interaction, arm + cell proxies (HC3): ",
              paste(sprintf("%s %s", LF[pc$Feature], plab(pc$P)), collapse = "; "))
pC <- ggplot(Cl, aes(Third, Mean, colour = Feature, linetype = Group, group = Line)) +
  geom_hline(yintercept = 0, colour = MUTED, linewidth = 0.3) +
  geom_errorbar(aes(ymin = Mean - SE, ymax = Mean + SE), width = 0.06, linewidth = 0.4, linetype = "solid",
                position = position_dodge(width = 0.12)) +
  geom_line(linewidth = 0.8, position = position_dodge(width = 0.12)) +
  geom_point(aes(shape = Group), size = 2.3, position = position_dodge(width = 0.12)) +
  scale_colour_manual(values = c("SAM supply" = BLUE, "TCA / OXPHOS" = ORANGE), name = NULL) +
  scale_linetype_manual(values = c(Control = "22", ASD = "solid"), name = NULL) +
  scale_shape_manual(values = c(Control = 1, ASD = 16), name = NULL) +
  scale_x_discrete(labels = c(low = "low\n(TH2/TH17)", mid = "mid", high = "high\n(TH1/Tfh/Treg/Tr1)"),
                   expand = expansion(add = c(0.35, 0.35))) +
  labs(x = "Frozen AIPA-H third (within arm)", y = "Mean score (z), +/- SE",
       title = "Metabolic level along AIPA-H") +
  theme_fig + theme(legend.position = "bottom", legend.box = "vertical", legend.key.width = unit(7, "mm"),
                    panel.grid.major.x = element_blank(), panel.grid.major.y = element_line(colour = GRID, linewidth = 0.3)) +
  guides(colour = guide_legend(order = 1), linetype = guide_legend(order = 2), shape = guide_legend(order = 2))

# ---------------------------------------------------------------- D
auc_dir <- function(s, y) { ok <- is.finite(s); s <- s[ok]; y <- y[ok]; n1 <- sum(y == 1); n0 <- sum(y == 0)
  if (n1 < MIN_PER_GROUP || n0 < MIN_PER_GROUP) return(NA_real_)
  (sum(rank(s)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
Df <- intersect(c("HUSH_H3K9", "SAM_supply", "TCA_OXPHOS", "Mito5_CAS", "Mito5_CUS", "Mito5_CUSG"),
                sub("^z_", "", grep("^z_", names(X), value = TRUE)))
POLE <- c(AIPA_pos = "AIPA+ (TH1/Tfh/Treg/Tr1)", AIPA_neg = "AIPA- (TH2/TH17)")
Dt <- do.call(rbind, lapply(Df, function(f) do.call(rbind, lapply(names(POLE), function(p)
  do.call(rbind, lapply(unique(X$Study), function(s) { g <- X[X$Study == s & X$AIPA_binary == p, ]
    data.frame(Feature = f, Pole = POLE[[p]], Study = s, N_Control = sum(g$ASD == 0), N_ASD = sum(g$ASD == 1),
               AUC = auc_dir(g[[paste0("z_", f)]], g$ASD)) }))))))
Dt <- Dt[is.finite(Dt$AUC), ]
Dm <- aggregate(AUC ~ Feature + Pole, Dt, mean)
Dt$FeatureL <- factor(pretty[Dt$Feature], levels = rev(pretty[Df])); Dm$FeatureL <- factor(pretty[Dm$Feature], levels = rev(pretty[Df]))
Dt$Pole <- factor(Dt$Pole, levels = POLE); Dm$Pole <- factor(Dm$Pole, levels = POLE)
pPole <- ggplot() + geom_vline(xintercept = 0.5, colour = MUTED, linetype = "dashed", linewidth = 0.3) +
  geom_point(data = Dt, aes(AUC, FeatureL, colour = Pole, shape = Study), size = 1.5, alpha = 0.7,
             position = position_dodge(width = 0.6)) +
  geom_point(data = Dm, aes(AUC, FeatureL, colour = Pole), size = 3, position = position_dodge(width = 0.6)) +
  scale_colour_manual(values = setNames(c(BLUE, ORANGE), POLE), name = NULL, labels = c("AIPA+", "AIPA- (TH2/TH17)")) +
  scale_shape_manual(values = c(1, 2, 0), name = "Study") +
  scale_x_continuous(limits = c(0.25, 0.9), breaks = seq(0.3, 0.9, 0.1)) +
  labs(x = "AUC, ASD vs pole-matched Control", y = NULL, title = "ASD vs Control within each pole") +
  theme_fig + theme(legend.position = "bottom", legend.box = "vertical") +
  guides(colour = guide_legend(order = 1), shape = guide_legend(order = 2))


# ---------------------------------------------------------------- D (new)
# HUSH/H3K9 effect on ASD status within thirds of the fuel moderator (SAM supply, TCA/OXPHOS);
# thirds formed within arm. Effect = logistic beta of z_HUSH_H3K9 (per SD), ASD ~ arm + HUSH.
# Formal test: continuous ASD ~ arm + HUSH * moderator (+ cell proxies).
# Cell covariates: use the validation script's own covariates (cov_*: cell proxies standardised within arm,
# plus cov_proliferation if present) so p-values match 04_HC3_ASD_AIPA_Interactions.csv; raw cell_* only as fallback.
CELLS <- grep("^cov_", names(X), value = TRUE)
if (!length(CELLS)) CELLS <- grep("^cell_", names(X), value = TRUE)
message("Cell covariates used: ", paste(CELLS, collapse = ", "))
third_in_arm <- function(v) { out <- rep(NA_character_, length(v))
  for (a in unique(X$Arm)) { i <- which(X$Arm == a & is.finite(v)); q <- quantile(v[i], c(1/3, 2/3))
    out[i] <- ifelse(v[i] <= q[1], "low", ifelse(v[i] <= q[2], "mid", "high")) }
  factor(out, levels = c("low", "mid", "high")) }
fit_beta <- function(d) { d <- d[is.finite(d$z_HUSH_H3K9), ]
  f <- if (length(unique(d$Arm)) > 1) ASD ~ Arm + z_HUSH_H3K9 else ASD ~ z_HUSH_H3K9
  m <- suppressWarnings(glm(f, data = d, family = binomial)); co <- summary(m)$coefficients["z_HUSH_H3K9", ]
  c(Beta = co[[1]], SE = co[[2]], N = nrow(d), N_ASD = sum(d$ASD == 1)) }
MOD <- c(SAM_supply = "SAM supply", TCA_OXPHOS = "TCA / OXPHOS")
Hl <- do.call(rbind, lapply(names(MOD), function(m) { t3 <- third_in_arm(X[[paste0("z_", m)]])
  do.call(rbind, lapply(levels(t3), function(t) { b <- fit_beta(X[!is.na(t3) & t3 == t, ])
    data.frame(Moderator = MOD[[m]], Third = t, t(b)) })) }))
Hl$Third <- factor(Hl$Third, levels = c("low", "mid", "high"))
Hl$Moderator <- factor(Hl$Moderator, levels = MOD)
Hint <- do.call(rbind, lapply(names(MOD), function(m) do.call(rbind, lapply(c(FALSE, TRUE), function(cc) {
  rhs <- c("Arm", paste0("z_HUSH_H3K9 * z_", m), if (cc) CELLS)
  d <- X[complete.cases(X[, c("ASD", "Arm", "z_HUSH_H3K9", paste0("z_", m), if (cc) CELLS)]), ]
  mm <- suppressWarnings(glm(reformulate(rhs, "ASD"), data = d, family = binomial))
  co <- summary(mm)$coefficients[paste0("z_HUSH_H3K9:z_", m), ]
  data.frame(Moderator = MOD[[m]], Adjustment = if (cc) "Arm + cell proxies" else "Arm", N = nrow(d),
             Beta_interaction = co[[1]], SE = co[[2]], P = co[[4]]) }))))
hp <- Hint[Hint$Adjustment == (if (length(CELLS)) "Arm + cell proxies" else "Arm"), ]
capD <- paste0("HUSH x moderator interaction (logistic, ", hp$Adjustment[1], "): ",
               paste(sprintf("%s %s", hp$Moderator, plab(hp$P)), collapse = "; "))
endlab <- Hl[Hl$Third == "high", ]
pD <- ggplot(Hl, aes(Third, Beta, colour = Moderator, group = Moderator)) +
  geom_hline(yintercept = 0, colour = MUTED, linewidth = 0.3) +
  geom_errorbar(aes(ymin = Beta - SE, ymax = Beta + SE), width = 0.06, linewidth = 0.4, position = position_dodge(width = 0.12)) +
  geom_line(linewidth = 0.8, position = position_dodge(width = 0.12)) +
  geom_point(size = 2.4, position = position_dodge(width = 0.12)) +
  scale_colour_manual(values = c("SAM supply" = BLUE, "TCA / OXPHOS" = ORANGE), name = NULL) +
  scale_x_discrete(expand = expansion(add = c(0.35, 0.35))) +
  labs(x = "Third of moderator (within arm)", y = "HUSH / H3K9 effect on ASD\n(log-odds per SD, +/- SE)",
       title = "HUSH / H3K9 effect by fuel level") +
  theme_fig + theme(legend.position = "bottom", panel.grid.major.x = element_blank(),
                    panel.grid.major.y = element_line(colour = GRID, linewidth = 0.3))

# ---------------------------------------------------------------- D options (HUSH / H3K9 on y)
# D1: HUSH/H3K9 level by AIPA pole, Control vs ASD
# D2: HUSH/H3K9 level across SAM supply and TCA/OXPHOS thirds, Control vs ASD (four lines)
# D3: HUSH/H3K9 effect on ASD (log-odds per SD) by AIPA pole, low vs high fuel (four lines)
# Choose with Sys.setenv(D_OPTION = "1"/"2"/"3"/"0"); "0" = HUSH effect by fuel third (previous D).
D_OPTION <- Sys.getenv("D_OPTION", "2")
POLE2 <- c(AIPA_neg = "AIPA-\n(TH2/TH17)", AIPA_pos = "AIPA+\n(TH1/Tfh/Treg/Tr1)")
X$PoleF <- factor(POLE2[X$AIPA_binary], levels = POLE2)
msd <- function(v) { v <- v[is.finite(v)]; c(N = length(v), Mean = mean(v), SE = sd(v) / sqrt(length(v))) }
th_lines <- theme_fig + theme(legend.position = "bottom", legend.box = "vertical", legend.key.width = unit(7, "mm"),
  panel.grid.major.x = element_blank(), panel.grid.major.y = element_line(colour = GRID, linewidth = 0.3))
yH <- "HUSH / H3K9 score (z), +/- SE"
dg <- position_dodge(width = 0.12)

# D1
D1 <- do.call(rbind, lapply(levels(X$PoleF), function(p) do.call(rbind, lapply(levels(X$GroupF), function(g)
  data.frame(Pole = p, Group = g, t(msd(X$z_HUSH_H3K9[X$PoleF == p & X$GroupF == g & !is.na(X$PoleF)])))))))
D1$Pole <- factor(D1$Pole, levels = POLE2); D1$Group <- factor(D1$Group, levels = c("Control", "ASD"))
pD1 <- ggplot(D1, aes(Pole, Mean, colour = Group, shape = Group, linetype = Group, group = Group)) +
  geom_hline(yintercept = 0, colour = MUTED, linewidth = 0.3) +
  geom_errorbar(aes(ymin = Mean - SE, ymax = Mean + SE), width = 0.06, linewidth = 0.4, linetype = "solid", position = dg) +
  geom_line(linewidth = 0.8, position = dg) + geom_point(size = 2.6, position = dg) +
  scale_colour_manual(values = c(Control = MUTED, ASD = INK), name = NULL) +
  scale_shape_manual(values = c(Control = 1, ASD = 16), name = NULL) +
  scale_linetype_manual(values = c(Control = "22", ASD = "solid"), name = NULL) +
  scale_x_discrete(expand = expansion(add = c(0.4, 0.4))) +
  labs(x = "AIPA pole (frozen AIPA-H >= 0)", y = yH, title = "HUSH / H3K9 in each AIPA pole") + th_lines

# D2
D2 <- do.call(rbind, lapply(names(MOD), function(m) { t3 <- third_in_arm(X[[paste0("z_", m)]])
  do.call(rbind, lapply(levels(X$GroupF), function(g) do.call(rbind, lapply(levels(t3), function(t)
    data.frame(Moderator = MOD[[m]], Group = g, Third = t, t(msd(X$z_HUSH_H3K9[X$GroupF == g & !is.na(t3) & t3 == t])))))))}))
D2$Third <- factor(D2$Third, levels = c("low", "mid", "high")); D2$Group <- factor(D2$Group, levels = c("Control", "ASD"))
D2$Moderator <- factor(D2$Moderator, levels = MOD); D2$Line <- paste(D2$Moderator, D2$Group)
pD2 <- ggplot(D2, aes(Third, Mean, colour = Moderator, linetype = Group, group = Line)) +
  geom_hline(yintercept = 0, colour = MUTED, linewidth = 0.3) +
  geom_errorbar(aes(ymin = Mean - SE, ymax = Mean + SE), width = 0.06, linewidth = 0.4, linetype = "solid", position = dg) +
  geom_line(linewidth = 0.8, position = dg) + geom_point(aes(shape = Group), size = 2.3, position = dg) +
  scale_colour_manual(values = c("SAM supply" = BLUE, "TCA / OXPHOS" = ORANGE), name = NULL) +
  scale_linetype_manual(values = c(Control = "22", ASD = "solid"), name = NULL) +
  scale_shape_manual(values = c(Control = 1, ASD = 16), name = NULL) +
  scale_x_discrete(expand = expansion(add = c(0.35, 0.35))) +
  labs(x = "Third of SAM supply / TCA-OXPHOS (within arm)", y = yH, title = "HUSH / H3K9 along fuel level") +
  th_lines + guides(colour = guide_legend(order = 1), linetype = guide_legend(order = 2), shape = guide_legend(order = 2))

# D3
half_in_arm <- function(v) { out <- rep(NA_character_, length(v))
  for (a in unique(X$Arm)) { i <- which(X$Arm == a & is.finite(v)); out[i] <- ifelse(v[i] <= median(v[i]), "low", "high") }
  factor(out, levels = c("low", "high")) }
D3 <- do.call(rbind, lapply(names(MOD), function(m) { h2 <- half_in_arm(X[[paste0("z_", m)]])
  do.call(rbind, lapply(levels(X$PoleF), function(p) do.call(rbind, lapply(levels(h2), function(h) {
    d <- X[!is.na(X$PoleF) & X$PoleF == p & !is.na(h2) & h2 == h, ]
    b <- tryCatch(fit_beta(d), error = function(e) c(Beta = NA, SE = NA, N = nrow(d), N_ASD = sum(d$ASD == 1)))
    data.frame(Moderator = MOD[[m]], Pole = p, Fuel = paste(h, "fuel"), t(b)) })))) }))
D3$Pole <- factor(D3$Pole, levels = POLE2); D3$Fuel <- factor(D3$Fuel, levels = c("low fuel", "high fuel"))
D3$Moderator <- factor(D3$Moderator, levels = MOD); D3$Line <- paste(D3$Moderator, D3$Fuel)
pD3 <- ggplot(D3, aes(Pole, Beta, colour = Moderator, linetype = Fuel, group = Line)) +
  geom_hline(yintercept = 0, colour = MUTED, linewidth = 0.3) +
  geom_errorbar(aes(ymin = Beta - SE, ymax = Beta + SE), width = 0.06, linewidth = 0.4, linetype = "solid", position = position_dodge(width = 0.2)) +
  geom_line(linewidth = 0.8, position = position_dodge(width = 0.2)) +
  geom_point(aes(shape = Fuel), size = 2.3, position = position_dodge(width = 0.2)) +
  scale_colour_manual(values = c("SAM supply" = BLUE, "TCA / OXPHOS" = ORANGE), name = NULL) +
  scale_linetype_manual(values = c("low fuel" = "22", "high fuel" = "solid"), name = NULL) +
  scale_shape_manual(values = c("low fuel" = 1, "high fuel" = 16), name = NULL) +
  scale_x_discrete(expand = expansion(add = c(0.4, 0.4))) +
  labs(x = "AIPA pole (frozen AIPA-H >= 0)", y = "HUSH / H3K9 effect on ASD\n(log-odds per SD, +/- SE)",
       title = "HUSH / H3K9 effect by pole and fuel") +
  th_lines + guides(colour = guide_legend(order = 1), linetype = guide_legend(order = 2), shape = guide_legend(order = 2))

# D4 + full contrast figure: directional AUC (second group higher) per arm, 95% stratified bootstrap
N_BOOT <- as.integer(Sys.getenv("N_BOOT", "1000")); set.seed(20261115)
auc0 <- function(s, y) { n1 <- sum(y == 1); n0 <- sum(y == 0); (sum(rank(s)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
boot_auc <- function(s, y) { ok <- is.finite(s); s <- s[ok]; y <- y[ok]
  if (sum(y == 1) < 3 || sum(y == 0) < 3) return(c(AUC = NA, Low = NA, High = NA))
  i1 <- which(y == 1); i0 <- which(y == 0)
  b <- replicate(N_BOOT, { j <- c(sample(i1, replace = TRUE), sample(i0, replace = TRUE)); auc0(s[j], y[j]) })
  c(AUC = auc0(s, y), Low = unname(quantile(b, 0.025)), High = unname(quantile(b, 0.975))) }
CONTR <- list(
  "A  AIPA+ ASD vs AIPA- ASD"            = list(first = quote(ASD == 1 & AIPA_binary == "AIPA_neg"), second = quote(ASD == 1 & AIPA_binary == "AIPA_pos")),
  "A' AIPA+ Control vs AIPA- Control"    = list(first = quote(ASD == 0 & AIPA_binary == "AIPA_neg"), second = quote(ASD == 0 & AIPA_binary == "AIPA_pos")),
  "B  All ASD vs all Controls"           = list(first = quote(ASD == 0), second = quote(ASD == 1)),
  "C  AIPA+ ASD vs AIPA+ Controls"       = list(first = quote(ASD == 0 & AIPA_binary == "AIPA_pos"), second = quote(ASD == 1 & AIPA_binary == "AIPA_pos")),
  "D  AIPA- ASD vs AIPA- Controls"       = list(first = quote(ASD == 0 & AIPA_binary == "AIPA_neg"), second = quote(ASD == 1 & AIPA_binary == "AIPA_neg")))
CF <- intersect(c("HUSH_H3K9", "IFN_ISG", "TCA_OXPHOS", "SAM_supply", "Mito5_CUSG"), sub("^z_", "", grep("^z_", names(X), value = TRUE)))
ARMS <- unique(X$Arm)
K <- do.call(rbind, lapply(names(CONTR), function(cn) do.call(rbind, lapply(ARMS, function(a) {
  d <- X[X$Arm == a, ]; f1 <- eval(CONTR[[cn]]$first, d); f2 <- eval(CONTR[[cn]]$second, d)
  d <- d[f1 | f2, ]; y <- as.integer(eval(CONTR[[cn]]$second, d))
  do.call(rbind, lapply(CF, function(f) data.frame(Contrast = cn, Arm = a, Feature = f, N_second = sum(y == 1), N_first = sum(y == 0),
                                                    t(boot_auc(d[[paste0("z_", f)]], y))))) }))))
K$FeatureL <- factor(pretty[K$Feature], levels = pretty[CF]); K$Arm <- factor(K$Arm, levels = ARMS)
FCOL <- setNames(c(INK, "#7b5cd6", ORANGE, BLUE, "#1baf7a")[seq_along(CF)], pretty[CF])
FSHP <- setNames(c(17, 25, 16, 15, 18)[seq_along(CF)], pretty[CF])
kpanel <- function(cn) { d <- K[K$Contrast == cn, ]; nl <- unique(d[, c("Arm", "N_second", "N_first")])
  ggplot(d, aes(Arm, AUC, colour = FeatureL, shape = FeatureL)) +
    geom_hline(yintercept = 0.5, colour = MUTED, linetype = "dashed", linewidth = 0.3) +
    geom_errorbar(aes(ymin = Low, ymax = High), width = 0, linewidth = 0.5, position = position_dodge(width = 0.6)) +
    geom_point(size = 2.2, position = position_dodge(width = 0.6)) +
    geom_text(data = nl, aes(Arm, -0.05, label = paste0(N_second, ":", N_first)), inherit.aes = FALSE, size = 2.2 * TS, colour = MUTED) +
    scale_colour_manual(values = FCOL, name = NULL) + scale_shape_manual(values = FSHP, name = NULL) +
    scale_y_continuous(limits = c(-0.08, 1), breaks = seq(0, 1, 0.25)) +
    labs(x = NULL, y = "AUC (second group higher)", title = cn) +
    theme_fig + theme(panel.grid.major.x = element_blank(), panel.grid.major.y = element_line(colour = GRID, linewidth = 0.3)) }
kp <- lapply(names(CONTR), kpanel)
figK <- wrap_plots(kp[[3]], guide_area(), kp[[1]], kp[[2]], kp[[4]], kp[[5]], ncol = 2, byrow = TRUE) +
  plot_layout(guides = "collect", widths = c(1, 1)) +
  plot_annotation(title = "ASD-control contrasts after frozen AIPA-H stratification",
    caption = paste(strwrap(paste0("Per platform arm (GSE18123 = GPL570 + GPL6244). Bottom labels: n(second group):n(first group). ",
                     "95% stratified bootstrap intervals (", N_BOOT, " resamples). A' is the Control reference for A: ",
                     "if A' looks like A, the pole difference is not specific to ASD. Mito5 CUSG shares genes with SAM supply and TCA/OXPHOS."), round(150 / TS)), collapse = "\n"),
    theme = theme(plot.title = element_text(face = "bold", size = 10 * TS), plot.caption = element_text(colour = INK2, size = 6.5 * TS, hjust = 0)))
figK <- figK & theme(legend.position = "right", legend.text = element_text(size = 8.5 * TS))
ggsave(file.path(DIR, "Figure_AIPA_Frozen_Contrasts_AUC.png"), figK, width = 180, height = 190 * HS, units = "mm", dpi = 300, bg = "white")
ggsave(file.path(DIR, "Figure_AIPA_Frozen_Contrasts_AUC.pdf"), figK, width = 180, height = 190 * HS, units = "mm")

# D4: HUSH/H3K9 only, all contrasts in one panel (points = arms, bar = mean of arms)
K4 <- K[K$Feature == "HUSH_H3K9", ]
K4$ContrastS <- factor(c("A  AIPA+ ASD vs AIPA- ASD" = "AIPA+ vs AIPA-\nwithin ASD", "A' AIPA+ Control vs AIPA- Control" = "AIPA+ vs AIPA-\nwithin Control",
  "B  All ASD vs all Controls" = "ASD vs Control\nall", "C  AIPA+ ASD vs AIPA+ Controls" = "ASD vs Control\nAIPA+",
  "D  AIPA- ASD vs AIPA- Controls" = "ASD vs Control\nAIPA-")[K4$Contrast],
  levels = c("ASD vs Control\nall", "ASD vs Control\nAIPA+", "ASD vs Control\nAIPA-", "AIPA+ vs AIPA-\nwithin ASD", "AIPA+ vs AIPA-\nwithin Control"))
K4m <- aggregate(AUC ~ ContrastS, K4, mean)
ACOL4 <- setNames(c(BLUE, ORANGE, "#1baf7a", "#7b5cd6")[seq_along(ARMS)], ARMS)
pD4 <- ggplot(K4, aes(ContrastS, AUC)) +
  geom_hline(yintercept = 0.5, colour = MUTED, linetype = "dashed", linewidth = 0.3) +
  geom_errorbar(aes(ymin = Low, ymax = High, colour = Arm), width = 0, linewidth = 0.4, position = position_dodge(width = 0.6)) +
  geom_point(aes(colour = Arm), size = 1.8, position = position_dodge(width = 0.6)) +
  geom_crossbar(data = K4m, aes(y = AUC, ymin = AUC, ymax = AUC), width = 0.6, linewidth = 0.4, colour = INK) +
  scale_colour_manual(values = ACOL4, name = NULL) + scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  labs(x = NULL, y = "HUSH / H3K9 AUC (second group higher)", title = "HUSH / H3K9 across contrasts") +
  theme_fig + theme(legend.position = "bottom", panel.grid.major.x = element_blank(),
                    panel.grid.major.y = element_line(colour = GRID, linewidth = 0.3), axis.text.x = element_text(size = 6.5 * TS))

opts <- ((pD1 + labs(tag = "D1")) | (pD2 + labs(tag = "D2"))) / ((pD3 + labs(tag = "D3")) | (pD4 + labs(tag = "D4")))
ggsave(file.path(DIR, "Figure_D_options.png"), opts, width = 200, height = 200 * HS, units = "mm", dpi = 300, bg = "white")
pD0 <- pD
pD <- switch(D_OPTION, "1" = pD1, "2" = pD2, "3" = pD3, "4" = pD4, pD0)
capD <- switch(D_OPTION,
  "1" = "HUSH/H3K9 mean z by frozen AIPA pole (AIPA-H >= 0), Control vs ASD",
  "2" = "HUSH/H3K9 mean z across thirds of SAM supply or TCA/OXPHOS (within arm), Control vs ASD",
  "4" = paste0("HUSH/H3K9 directional AUC per arm (95% stratified bootstrap, ", N_BOOT, " resamples), bar = mean of arms"),
  "3" = "HUSH/H3K9 logistic effect on ASD (ASD ~ arm + HUSH) within AIPA pole x fuel half (median within arm)",
  paste0("logistic ASD ~ arm + HUSH/H3K9 within thirds of SAM supply or TCA/OXPHOS (thirds within arm); ", capD))
capD <- paste0(capD, "; HUSH x fuel interaction, logistic, ", hp$Adjustment[1], ": ",
               paste(sprintf("%s %s", hp$Moderator, plab(hp$P)), collapse = "; "))

# ---------------------------------------------------------------- Main combined figure
# A, B (interaction) + C = D1 (HUSH by pole) + D = D2 (HUSH by fuel) + E = D4 (HUSH AUC across contrasts)
# D3 (HUSH effect by pole x fuel) is unstable at these n and goes to the supplement.
pE <- ggplot(K4, aes(AUC, ContrastS)) +
  geom_vline(xintercept = 0.5, colour = MUTED, linetype = "dashed", linewidth = 0.3) +
  geom_errorbarh(aes(xmin = Low, xmax = High, colour = Arm), height = 0, linewidth = 0.4, position = position_dodge(width = 0.65)) +
  geom_point(aes(colour = Arm), size = 1.8, position = position_dodge(width = 0.65)) +
  geom_point(data = K4m, aes(AUC, ContrastS), shape = 124, size = 6, colour = INK) +
  geom_text(data = K4m, aes(x = 1.02, y = ContrastS, label = sprintf("%.2f", AUC)), hjust = 0, size = 2.4 * TS, colour = INK) +
  scale_colour_manual(values = ACOL4, name = NULL) +
  scale_y_discrete(limits = rev(levels(K4$ContrastS)), labels = function(x) gsub("\n", " ", x)) +
  scale_x_continuous(limits = c(0, 1.1), breaks = seq(0, 1, 0.25)) +
  labs(x = "HUSH / H3K9 AUC (second group higher), 95% bootstrap CI", y = NULL,
       title = "HUSH / H3K9 across contrasts (bar = mean of arms)") +
  theme_fig + theme(legend.position = "bottom")
# ============ Figure 2 (four cohorts, validation) is drawn first, then Figure 1 (tiers),
# so all tables written further below are the Figure 1 (tier) versions.
X0 <- X
for (FIG_MODE in c("arms", "tiers")) {
X <- if (FIG_MODE == "tiers") X0[X0$Arm %in% c("GPL570", "GPL6244"), ] else X0   # Figure 13 = GSE18123 only
POOL <- if (FIG_MODE == "tiers") "GSE18123 both arms" else "All four arms"
# ---------------------------------------------------------------- Main figure by analysis tier
# Discovery = GSE18123 GPL570; Internal cross-platform = GSE18123 GPL6244; External replication = GSE42133 + GSE6575
if (FIG_MODE == "tiers") {   # Figure 1: analysis tiers
TIER_OF <- c(GPL570 = "Discovery", GPL6244 = "Internal cross-platform")
TIERS <- c("Discovery", "Internal cross-platform")
TIER_LAB <- c("Discovery" = "Discovery\nGPL570", "Internal cross-platform" = "Internal\nGPL6244")
} else {                     # Figure 2: four cohorts (platform arms), each shown separately
TIER_OF <- c(GPL570 = "GPL570", GPL6244 = "GPL6244", GSE42133 = "GSE42133", GSE6575 = "GSE6575")
TIERS <- c("GPL570", "GPL6244", "GSE42133", "GSE6575")
TIER_LAB <- c(GPL570 = "GSE18123\nGPL570", GPL6244 = "GSE18123\nGPL6244", GSE42133 = "GSE42133", GSE6575 = "GSE6575")
}
if (!all(unique(X$Arm) %in% names(TIER_OF))) stop("Arm names not in TIER_OF: ", paste(setdiff(unique(X$Arm), names(TIER_OF)), collapse = ", "))
X$Tier <- factor(TIER_OF[X$Arm], levels = TIERS)
TCOL <- if (FIG_MODE == "tiers") c("Discovery" = "#7b5cd6", "Internal cross-platform" = "#1baf7a") else
  c(GPL570 = "#7b5cd6", GPL6244 = "#1baf7a", GSE42133 = INK, GSE6575 = "#d1477a")
ASHP <- c(GPL570 = 16, GPL6244 = 16, GSE42133 = 17, GSE6575 = 15)

hc3 <- function(m) { Xm <- model.matrix(m); e <- residuals(m); h <- hatvalues(m)
  B <- solve(crossprod(Xm)); V <- B %*% crossprod(Xm * (e / (1 - h))) %*% B; sqrt(diag(V)) }
# A: ASD x AIPA-H interaction per tier, z ~ (arm) + ASD * AIPA_H_FROZEN + cell proxies, HC3
TA <- do.call(rbind, lapply(c("Unadjusted", "Cell-adjusted"), function(adj) do.call(rbind, lapply(TIERS, function(t) do.call(rbind, lapply(main_feats, function(f) {
  CC <- if (adj == "Cell-adjusted") CELLS else character()
  y <- paste0("z_", f); d <- X[X$Tier == t, ]
  vars <- c(y, "ASD", "AIPA_H_FROZEN", CC, if (length(unique(d$Arm)) > 1) "Arm")
  if (!y %in% names(d)) return(NULL)
  d <- d[complete.cases(d[, vars]), ]
  rhs <- c(if (length(unique(d$Arm)) > 1) "Arm", "ASD * AIPA_H_FROZEN", CC)
  m <- lm(reformulate(rhs, y), data = d); b <- coef(m)[["ASD:AIPA_H_FROZEN"]]; se <- hc3(m)[["ASD:AIPA_H_FROZEN"]]
  dfr <- df.residual(m)
  data.frame(Adjustment = adj, Tier = t, Feature = f, N = nrow(d), Beta = b, SE = se, CI_low = b - qt(0.975, dfr) * se,
             CI_high = b + qt(0.975, dfr) * se, P = 2 * pt(-abs(b / se), dfr)) }))))))
TA_all <- TA
TA <- TA_all[TA_all$Adjustment == "Unadjusted", ]
TA$FeatureL <- factor(pretty[TA$Feature], levels = rev(pretty)); TA$Tier <- factor(TA$Tier, levels = TIERS)
labA <- TA[TA$Tier == "External replication", ]
xmaxT <- max(TA$CI_high, na.rm = TRUE)
pTA <- ggplot(TA, aes(Beta, FeatureL, colour = Tier)) +
  geom_vline(xintercept = 0, colour = MUTED, linewidth = 0.3, linetype = "dashed") +
  geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0, linewidth = 0.5, position = position_dodge(width = 0.65)) +
  geom_point(size = 2, position = position_dodge(width = 0.65)) +
  geom_text(data = labA, aes(x = xmaxT + 0.05, y = FeatureL, label = plab(P)), hjust = 0, size = 2.3 * TS, colour = INK2, inherit.aes = FALSE) +
  scale_colour_manual(values = TCOL, labels = TIER_LAB, name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.22))) +
  labs(x = "ASD x AIPA-H beta, (HC3 95% CI)", y = NULL,
       title = "Does the AIPA-H slope differ in ASD?") +
  theme_fig + theme(legend.position = "bottom", legend.text = element_text(size = 6.5 * TS, lineheight = 0.9)) +
  guides(colour = guide_legend(nrow = 1))

# A (LOGISTIC): ASD vs Control as OUTCOME, per module and tier
#   ASD ~ (arm) + z_module + AIPA_z      (glm binomial; Wald 95% CI)
#   z_module = within-arm z-score, AIPA_z = AIPA_H_FROZEN z-scored within arm -> beta = log-odds of ASD per SD
#   Arm is a covariate when a tier has more than one arm (External) and in the pooled four-arm model.
#   p printed = pooled four-arm model (arm-adjusted); per-tier p and BH-q in sheet Tier_A_logistic.
X$AIPA_z <- ave(X$AIPA_H_FROZEN, X$Arm, FUN = function(v) (v - mean(v, na.rm = TRUE)) / sd(v, na.rm = TRUE))
logit_fit <- function(d, f, grp) {
  z <- paste0("z_", f); if (!z %in% names(d)) return(NULL)
  multi <- length(unique(d$Arm)) > 1
  d <- d[complete.cases(d[, c("ASD", z, "AIPA_z", "Arm")]), ]
  if (nrow(d) < 15 || length(unique(d$ASD)) < 2) return(NULL)
  m <- suppressWarnings(glm(reformulate(c(if (multi) "Arm", z, "AIPA_z"), "ASD"), data = d, family = binomial))
  co <- summary(m)$coefficients; b <- co[z, 1]; se <- co[z, 2]
  data.frame(Group = grp, Feature = f, N = nrow(d), N_ASD = sum(d$ASD == 1), Beta_logOR = b, SE = se,
             CI_low = b - 1.96 * se, CI_high = b + 1.96 * se, OR = exp(b), P = co[z, 4])
}
TL <- do.call(rbind, lapply(c(TIERS, POOL), function(t) { d <- if (t == POOL) X else X[X$Tier == t, ]
  do.call(rbind, lapply(main_feats, function(f) logit_fit(d, f, t))) }))
TL$q_BH <- ave(TL$P, TL$Group, FUN = function(p) p.adjust(p, "BH"))
TLp <- TL[TL$Group %in% TIERS, ]
TLp$Tier <- factor(TLp$Group, levels = TIERS); TLp$FeatureL <- factor(pretty[TLp$Feature], levels = rev(pretty))
labL <- TL[TL$Group == POOL, ]; labL$FeatureL <- factor(pretty[labL$Feature], levels = rev(pretty))
xmaxL <- max(TLp$CI_high, na.rm = TRUE)
pTA <- ggplot(TLp, aes(Beta_logOR, FeatureL, colour = Tier)) +
  geom_vline(xintercept = 0, colour = MUTED, linewidth = 0.3, linetype = "dashed") +
  geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0, linewidth = 0.5, position = position_dodge(width = 0.65)) +
  geom_point(size = 2, position = position_dodge(width = 0.65)) +
  geom_text(data = labL, aes(x = xmaxL + 0.05, y = FeatureL, label = plab(P)), hjust = 0, size = 2.3 * TS, colour = INK2, inherit.aes = FALSE) +
  scale_colour_manual(values = TCOL, labels = TIER_LAB, name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.22))) +
  labs(x = "log-odds of ASD per SD (95% CI)", y = NULL,
       title = "Which modules are associated with ASD?") +
  theme_fig + theme(legend.position = "bottom", legend.text = element_text(size = 6.5 * TS, lineheight = 0.9)) +
  guides(colour = guide_legend(nrow = 1))
message("Panel A logistic, pooled (", POOL, "):"); print(labL[, c("Feature", "N", "OR", "P", "q_BH")], row.names = FALSE)

# B: HUSH/H3K9 by AIPA pole, Control vs ASD, per tier
TB <- do.call(rbind, lapply(TIERS, function(t) do.call(rbind, lapply(levels(X$PoleF), function(p) do.call(rbind, lapply(levels(X$GroupF), function(g)
  data.frame(Tier = t, Pole = p, Group = g, t(msd(X$z_HUSH_H3K9[X$Tier == t & X$PoleF == p & X$GroupF == g & !is.na(X$PoleF)])))))))))
TB$Tier <- factor(TB$Tier, levels = TIERS); TB$Pole <- factor(TB$Pole, levels = POLE2); TB$Group <- factor(TB$Group, levels = c("Control", "ASD"))
POLE3 <- setNames(c("AIPA-", "AIPA+"), POLE2)
nB <- aggregate(N ~ Tier + Pole, TB, function(v) paste(v, collapse = ":"))
pTB <- ggplot(TB, aes(Pole, Mean, colour = Group, shape = Group, linetype = Group, group = Group)) +
  geom_hline(yintercept = 0, colour = MUTED, linewidth = 0.3) +
  geom_errorbar(aes(ymin = Mean - SE, ymax = Mean + SE), width = 0.08, linewidth = 0.4, linetype = "solid", position = dg) +
  geom_line(linewidth = 0.7, position = dg) + geom_point(size = 2.2, position = dg) +
  geom_text(data = nB, aes(Pole, -Inf, label = N), inherit.aes = FALSE, vjust = -0.6, size = 2 * TS, colour = MUTED) +
  facet_wrap(~ Tier, nrow = 1, labeller = as_labeller(TIER_LAB)) +
  scale_colour_manual(values = c(Control = MUTED, ASD = INK), name = NULL) +
  scale_shape_manual(values = c(Control = 1, ASD = 16), name = NULL) +
  scale_linetype_manual(values = c(Control = "22", ASD = "solid"), name = NULL) +
  scale_x_discrete(labels = POLE3, expand = expansion(add = c(0.4, 0.4))) +
  labs(x = "Frozen AIPA pole (AIPA-H >= 0)", y = "HUSH / H3K9 (z), +/- SE", title = "HUSH / H3K9 in each AIPA pole") +
  th_lines + theme(strip.text = element_text(size = 6.5 * TS, colour = INK2, lineheight = 0.9))

# C: HUSH/H3K9 across fuel thirds, Control vs ASD, per tier
TC <- do.call(rbind, lapply(names(MOD), function(m) { t3 <- third_in_arm(X[[paste0("z_", m)]])
  do.call(rbind, lapply(TIERS, function(t) do.call(rbind, lapply(levels(X$GroupF), function(g) do.call(rbind, lapply(levels(t3), function(k)
    data.frame(Moderator = MOD[[m]], Tier = t, Group = g, Third = k,
               t(msd(X$z_HUSH_H3K9[X$Tier == t & X$GroupF == g & !is.na(t3) & t3 == k])))))))))}))
TC$Third <- factor(TC$Third, levels = c("low", "mid", "high")); TC$Group <- factor(TC$Group, levels = c("Control", "ASD"))
TC$Moderator <- factor(TC$Moderator, levels = MOD); TC$Tier <- factor(TC$Tier, levels = TIERS); TC$Line <- paste(TC$Moderator, TC$Group)
pTC <- ggplot(TC, aes(Third, Mean, colour = Moderator, linetype = Group, group = Line)) +
  geom_hline(yintercept = 0, colour = MUTED, linewidth = 0.3) +
  geom_errorbar(aes(ymin = Mean - SE, ymax = Mean + SE), width = 0.08, linewidth = 0.35, linetype = "solid", position = dg) +
  geom_line(linewidth = 0.7, position = dg) + geom_point(aes(shape = Group), size = 1.9, position = dg) +
  facet_wrap(~ Tier, nrow = 1, labeller = as_labeller(TIER_LAB)) +
  scale_colour_manual(values = c("SAM supply" = BLUE, "TCA / OXPHOS" = ORANGE), name = NULL) +
  scale_linetype_manual(values = c(Control = "22", ASD = "solid"), name = NULL) +
  scale_shape_manual(values = c(Control = 1, ASD = 16), name = NULL) +
  scale_x_discrete(expand = expansion(add = c(0.3, 0.3))) +
  labs(x = "Third of SAM or TCA/OXPHOS", y = "HUSH / H3K9 (z), +/- SE", title = "HUSH / H3K9 along fuel level") +
  th_lines + theme(strip.text = element_text(size = 6.5 * TS, colour = INK2, lineheight = 0.9), legend.box = "vertical") +
  guides(colour = guide_legend(order = 1), linetype = guide_legend(order = 2), shape = guide_legend(order = 2))

# D: HUSH/H3K9 AUC across contrasts, arms coloured by tier; bar = mean of external replication arms
K4$Tier <- factor(TIER_OF[as.character(K4$Arm)], levels = TIERS)
# Figure 1: external arms removed from panel D (they are shown in Figure 2); bar = mean of the two GSE18123 arms
# Figure 2: all four cohorts; bar = mean of the four cohorts
K4d <- if (FIG_MODE == "tiers") K4[K4$Arm %in% c("GPL570", "GPL6244"), ] else K4
K4d$Tier <- droplevels(K4d$Tier)
K4e <- aggregate(AUC ~ ContrastS, K4d, mean)
pTD <- ggplot(K4d, aes(AUC, ContrastS)) +
  geom_vline(xintercept = 0.5, colour = MUTED, linetype = "dashed", linewidth = 0.3) +
  geom_errorbarh(aes(xmin = Low, xmax = High, colour = Tier, group = Arm), height = 0, linewidth = 0.4, position = position_dodge(width = 0.7)) +
  geom_point(aes(colour = Tier, shape = Arm, group = Arm), size = 1.9, position = position_dodge(width = 0.7)) +
  geom_point(data = K4e, aes(AUC, ContrastS), shape = 124, size = 6, colour = INK) +
  geom_text(data = K4e, aes(x = 1.02, y = ContrastS, label = sprintf("%.2f", AUC)), hjust = 0, size = 2.4 * TS, colour = INK) +
  scale_colour_manual(values = TCOL, name = NULL, labels = function(x) gsub("\n", " ", TIER_LAB[x])) +
  scale_shape_manual(values = ASHP, name = NULL) +
  scale_y_discrete(limits = rev(levels(K4$ContrastS)), labels = function(x) gsub("\n", " ", x)) +
  scale_x_continuous(limits = c(0, 1.1), breaks = seq(0, 1, 0.25)) +
  labs(x = "HUSH / H3K9 AUC (95% bootstrap CI)", y = NULL,
       title = "HUSH / H3K9 across contrasts") +
  theme_fig + theme(legend.position = "bottom", legend.box = "horizontal") +
  guides(colour = guide_legend(order = 1, override.aes = list(shape = 16)), shape = "none")

# E: IFN-I / HUSH coupling per tier. z_ISG ~ (arm) + ASD * z_HUSH + cell proxies, HC3.
# Slope of ISG on HUSH in Control (b_HUSH) and ASD (b_HUSH + b_ASD:HUSH); p = HUSH x ASD interaction.
ISGV <- if ("z_ISG6" %in% names(X)) "z_ISG6" else if ("z_IFN_ISG" %in% names(X)) "z_IFN_ISG" else NA
ISG_LAB <- c(z_ISG6 = "ISG6 (core ISG)", z_IFN_ISG = "IFN-I / ISG")[ISGV]
hc3V <- function(m) { Xm <- model.matrix(m); e <- residuals(m); h <- hatvalues(m)
  B <- solve(crossprod(Xm)); B %*% crossprod(Xm * (e / pmax(1 - h, 1e-7))) %*% B }
if (!is.na(ISGV)) {
  TE <- do.call(rbind, lapply(TIERS, function(t) { d <- X[X$Tier == t, ]
    multi <- length(unique(d$Arm)) > 1
    vars <- c(ISGV, "z_HUSH_H3K9", "ASD", CELLS, if (multi) "Arm"); d <- d[complete.cases(d[, vars]), ]
    m <- lm(reformulate(c(if (multi) "Arm", "ASD * z_HUSH_H3K9", CELLS), ISGV), data = d)
    V <- hc3V(m); b <- coef(m); dfr <- df.residual(m); q <- qt(0.975, dfr)
    it <- grep("ASD:z_HUSH_H3K9|z_HUSH_H3K9:ASD", names(b), value = TRUE)
    bc <- b[["z_HUSH_H3K9"]]; sc <- sqrt(V["z_HUSH_H3K9", "z_HUSH_H3K9"])
    ba <- bc + b[[it]]; sa <- sqrt(V["z_HUSH_H3K9", "z_HUSH_H3K9"] + V[it, it] + 2 * V["z_HUSH_H3K9", it])
    pint <- 2 * pt(-abs(b[[it]] / sqrt(V[it, it])), dfr)
    data.frame(Tier = t, Group = c("Control", "ASD"), N = c(sum(d$ASD == 0), sum(d$ASD == 1)),
               Slope = c(bc, ba), CI_low = c(bc - q * sc, ba - q * sa), CI_high = c(bc + q * sc, ba + q * sa),
               P_interaction = pint) }))
  TE$Tier <- factor(TE$Tier, levels = rev(TIERS)); TE$Group <- factor(TE$Group, levels = c("Control", "ASD"))
  pl <- unique(TE[, c("Tier", "P_interaction")]); xE <- max(TE$CI_high, na.rm = TRUE)
  pTE <- ggplot(TE, aes(Slope, Tier, colour = Group, shape = Group)) +
    geom_vline(xintercept = 0, colour = MUTED, linetype = "dashed", linewidth = 0.3) +
    geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0, linewidth = 0.5, position = position_dodge(width = 0.5)) +
    geom_point(size = 2.3, position = position_dodge(width = 0.5)) +
    geom_text(data = pl, aes(x = xE + 0.05, y = Tier, label = paste0("HUSH x ASD ", plab(P_interaction))),
              inherit.aes = FALSE, hjust = 0, size = 2.3 * TS, colour = INK2) +
    scale_colour_manual(values = c(Control = MUTED, ASD = INK), name = NULL) +
    scale_shape_manual(values = c(Control = 1, ASD = 16), name = NULL) +
    scale_y_discrete(labels = function(x) gsub("\n", " ", TIER_LAB[x])) +
    scale_x_continuous(expand = expansion(mult = c(0.05, 0.8))) +
    labs(x = paste0(sub(" \\(core ISG\\)", "", ISG_LAB), " per SD HUSH/H3K9 (95% CI)"), y = NULL,
         title = "HUSH/H3K9 - ISG\ntranscriptional coupling") +
    theme_fig + theme(legend.position = "bottom")
  pTE_forest <- pTE
  # Scatter version for the main figure: ISG vs HUSH per tier, Control vs ASD, lm lines, Spearman rho
  SE <- X[!is.na(X$Tier) & is.finite(X[[ISGV]]) & is.finite(X$z_HUSH_H3K9), ]
  SE$ISGz <- SE[[ISGV]]; SE$GroupF <- factor(SE$Group, levels = c("Control", "ASD"))
  # one facet per platform arm (external cohorts shown separately so they cannot mask each other)
  ARMLAB <- c(GPL570 = "GPL570 - Discovery", GPL6244 = "GPL6244 - Internal cross-platform",
              GSE42133 = "GSE42133 - External replication", GSE6575 = "GSE6575 - External replication")
  ARMS_E <- intersect(names(ARMLAB), unique(SE$Arm))
  SE$ArmF <- factor(SE$Arm, levels = ARMS_E)
  RH <- do.call(rbind, lapply(ARMS_E, function(a) do.call(rbind, lapply(c("Control", "ASD"), function(g) {
    d <- SE[SE$Arm == a & SE$Group == g, ]
    data.frame(Arm = a, Tier = TIER_OF[[a]], Group = g, N = nrow(d), rho = suppressWarnings(cor(d$z_HUSH_H3K9, d$ISGz, method = "spearman"))) }))))
  lab <- do.call(rbind, lapply(ARMS_E, function(a) { r <- RH[RH$Arm == a, ]
    data.frame(ArmF = a, Group = c("Control", "ASD"), vj = c(1.3, 2.8),
               label = c(sprintf("Control: rho = %+.2f (n=%d)", r$rho[r$Group == "Control"], r$N[r$Group == "Control"]),
                         sprintf("ASD: rho = %+.2f (n=%d)", r$rho[r$Group == "ASD"], r$N[r$Group == "ASD"]))) }))
  lab$ArmF <- factor(lab$ArmF, levels = ARMS_E)
  pTE <- ggplot(SE, aes(z_HUSH_H3K9, ISGz, colour = GroupF)) +
    geom_hline(yintercept = 0, colour = GRID, linewidth = 0.3) + geom_vline(xintercept = 0, colour = GRID, linewidth = 0.3) +
    geom_point(size = 0.9, alpha = 0.6, stroke = 0) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.8) +
    geom_text(data = lab, aes(x = -Inf, y = Inf, label = label, colour = Group, vjust = vj),
              hjust = -0.05, size = 2.1 * TS, inherit.aes = FALSE, show.legend = FALSE) +
    facet_wrap(~ ArmF, nrow = 1, labeller = as_labeller(gsub(" - ", "\n", ARMLAB))) +
    scale_colour_manual(values = c(Control = ORANGE, ASD = "#127e8a"), name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.32))) +
    labs(x = "HUSH / H3K9 score (z)", y = paste0(ISG_LAB, " (z)"), title = "HUSH/H3K9 - ISG transcriptional coupling") +
    theme_fig + theme(legend.position = "bottom", strip.text = element_text(size = 6.5 * TS, colour = INK2, lineheight = 0.9),
                      panel.grid.major.y = element_line(colour = GRID, linewidth = 0.3))
  TE_rho <- RH
  # Main figure keeps the tier forest (pTE_forest); the per-arm scatter is saved as a supplementary figure.
  pTE_scatter <- pTE + labs(caption = paste(strwrap(paste0(ISG_LAB, " vs HUSH/H3K9 (within-arm z) per platform arm; least-squares line per group; Spearman rho. ",
    "Cell-adjusted HUSH x ASD interaction per tier in the main figure, panel E."), round(120 / TS)), collapse = "\n"))
  if (FIG_MODE == "arms") ggsave(file.path(DIR, "FigureS_HUSH_IFN_coupling_by_arm.png"), pTE_scatter, width = 180, height = 85 * HS, units = "mm", dpi = 300, bg = "white")
  if (FIG_MODE == "arms") ggsave(file.path(DIR, "FigureS_HUSH_IFN_coupling_by_arm.pdf"), pTE_scatter, width = 180, height = 85 * HS, units = "mm")
  pTE <- pTE_forest
} else { pTE <- NULL; TE <- data.frame(); message("No ISG6 / IFN_ISG column: panel E skipped") }

# 2 columns x 3 rows; top-left left empty for an illustration
#   [ illustration | A ]
#   [      B       | C ]
#   [      D       | E ]
pE_slot <- if (is.null(pTE)) plot_spacer() else pTE
figTier <- (if (FIG_MODE == "tiers") (plot_spacer() + pTA + pTB + pTC + pTD + pE_slot) else (pTA + pE_slot + pTB + pTC + pTD + plot_spacer())) +
  plot_layout(ncol = 2, byrow = TRUE, heights = c(1.15, 1, 1)) +
  plot_annotation(tag_levels = list(c("A", "B", "C", "D", "E")),
                  theme = theme(plot.caption = element_text(colour = INK2, size = 6.5 * TS, hjust = 0, lineheight = 1.15)))
FIG_W <- as.numeric(Sys.getenv("FIG_WIDTH_MM", "360")); FIG_H <- as.numeric(Sys.getenv("FIG_HEIGHT_MM", "330"))
FOUT <- if (FIG_MODE == "tiers") "Figure1_AIPA_HUSH_Main_LogitA" else "Figure2_AIPA_HUSH_FourCohorts_Validation"
ggsave(file.path(DIR, paste0(FOUT, ".pdf")), figTier, width = FIG_W, height = FIG_H, units = "mm")
ggsave(file.path(DIR, paste0(FOUT, ".png")), figTier, width = FIG_W, height = FIG_H, units = "mm", dpi = 300, bg = "white")
if (FIG_MODE == "arms" && requireNamespace("writexl", quietly = TRUE))
  writexl::write_xlsx(list(A_logistic_by_cohort = TL, A_interaction_old_by_cohort = TA_all, B_HUSH_pole = TB, C_HUSH_fuel = TC,
                           D_Contrasts_AUC = K4d, D_mean_AUC = K4e, E_HUSH_ISG_coupling = TE),
                      file.path(DIR, "Figure2_AIPA_HUSH_FourCohorts_Validation_tables.xlsx"))

}  # end FIG_MODE loop
X <- X0

mainCAP <- paste0(
  "A: ASD x AIPA-H interaction, z ~ arm + ASD*AIPA-H (grey) or + cell proxies (black), HC3 95% CI; p = cell-adjusted. ",
  "B: same interaction per independent study (GSE18123 = GPL570 + GPL6244; point size = N). ",
  "C: HUSH/H3K9 score by frozen AIPA pole (AIPA-H >= 0), mean +/- SE. ",
  "D: HUSH/H3K9 score across thirds of SAM supply or TCA/OXPHOS (within arm); HUSH x fuel interaction (logistic, ",
  hp$Adjustment[1], "): ", paste(sprintf("%s %s", hp$Moderator, plab(hp$P)), collapse = "; "), ". ",
  "E: directional AUC per platform arm, 95% stratified bootstrap (", N_BOOT, " resamples); vertical bar and number = mean of arms. ",
  "Mito5 CUS shares genes with SAM supply and TCA/OXPHOS, so Mito5 CUSG is not independent of them.")
mainCAP <- paste(strwrap(mainCAP, round(150 / TS)), collapse = "\n")
figMain <- (pA + labs(x = "ASD x AIPA-H beta (HC3 95% CI)") | pB + labs(x = "ASD x AIPA-H beta (HC3 95% CI)")) /
  (pD1 | pD2 + labs(x = "Fuel third (SAM or TCA/OXPHOS, within arm)")) / pE + plot_layout(heights = c(1, 1, 0.75)) +
  plot_annotation(tag_levels = "A", caption = mainCAP,
                  theme = theme(plot.caption = element_text(colour = INK2, size = 6.5 * TS, hjust = 0, lineheight = 1.15)))
ggsave(file.path(DIR, "Figure_AIPA_HUSH_Main.pdf"), figMain, width = 180, height = 240 * HS, units = "mm")
ggsave(file.path(DIR, "Figure_AIPA_HUSH_Main.png"), figMain, width = 180, height = 240 * HS, units = "mm", dpi = 300, bg = "white")

CAP <- paste0(
  "A-B: ASD x AIPA-H interaction from z ~ arm + ASD*AIPA-H (+ cell proxies), HC3 95% CI; beta < 0 = feature follows AIPA-H less in ASD. ",
  "p in A = cell-adjusted model. B: point size = N; GSE18123 = GPL570 + GPL6244 (one study).\n",
  "C: frozen AIPA-H thirds within arm; ", sub("^Continuous ", "continuous ", cap), ". ",
  "D: ", capD, ".\n",
  "Mito5 CUS shares genes with SAM supply and TCA/OXPHOS, so Mito5 CUSG is not independent of them.")
CAP <- paste(unlist(lapply(strsplit(CAP, "\n")[[1]], function(l) strwrap(l, width = round(138 / TS)))), collapse = "\n")
fig <- (pA | pB) / (pC | pD) + plot_layout(heights = c(1, 1.05)) +
  plot_annotation(tag_levels = "A", caption = CAP,
                  theme = theme(plot.caption = element_text(colour = INK2, size = 6.5 * TS, hjust = 0, lineheight = 1.15)))
ggsave(file.path(DIR, "Figure_AIPA_Frozen.pdf"), fig, width = 180, height = 185 * HS, units = "mm")
ggsave(file.path(DIR, "Figure_AIPA_Frozen.png"), fig, width = 180, height = 185 * HS, units = "mm", dpi = 300, bg = "white")
ggsave(file.path(DIR, "Figure_AIPA_Frozen_PoleAUC.png"), pPole + labs(caption = paste0("Descriptive; studies with < ", MIN_PER_GROUP, " per group in a pole omitted.")),
       width = 100, height = 100, units = "mm", dpi = 300, bg = "white")
ggsave(file.path(DIR, "Figure_AIPA_Frozen_HUSHbyFuel.png"), pD + labs(caption = paste(strwrap(capD, round(75 / TS)), collapse = "\n")),
       width = 100, height = 90, units = "mm", dpi = 300, bg = "white")
ggsave(file.path(DIR, "Figure_AIPA_Frozen_FourLines.png"), pC + labs(caption = cap), width = 100, height = 90 * HS, units = "mm", dpi = 300, bg = "white")
if (requireNamespace("writexl", quietly = TRUE))
  writexl::write_xlsx(list(C_FourLines = Cl, D_HUSH_by_fuel_third = Hl, D_HUSH_x_fuel_interaction = Hint, D1_HUSH_by_pole = D1, D2_HUSH_by_fuel_third = D2, D3_HUSH_effect_pole_fuel = D3, Contrasts_AUC = K, Tier_A_logistic = TL, Tier_A_interaction_old = TA_all, Tier_B_HUSH_pole = TB, Tier_C_HUSH_fuel = TC, Tier_E_IFN_HUSH_coupling = TE, Tier_E_rho = if (exists('TE_rho')) TE_rho else data.frame(), Pole_AUC_by_study = Dt, Pole_AUC_mean = Dm), file.path(DIR, "Figure1_AIPA_HUSH_Main_LogitA_tables.xlsx"))
print(R[R$Feature %in% main_feats, ], digits = 3)
print(Hl, digits = 3); print(Hint, digits = 3)
message("Wrote Figure_AIPA_Frozen.pdf/.png in ", DIR)
