# ============================================================================
# 30  SUPPLEMENT: H3K9 / DNA TURNOVER AND BALANCE IN THE FOUR ASD COHORTS, BY AIPA POLE,
#     AND REGRESSIVE vs NON-REGRESSIVE AUTISM (GSE6575)
#
#   A  Level of each score per stratum (Control, ASD AIPA-, ASD AIPA+, ASD all), mean (z within arm) +/- 95% CI,
#      one colour per cohort                                       [style of the writer/eraser fuel-split panel]
#   B  Contrasts, Hedges g (95% bootstrap CI) per cohort + pooled (inverse variance):
#        ASD vs Control | ASD AIPA+ vs Control AIPA+ | ASD AIPA- vs Control AIPA- | ASD AIPA+ vs ASD AIPA-
#   C  Score by frozen AIPA pole, Control vs ASD, per cohort       [matches panel B of the four-cohort Figure 2]
#   D  GSE6575: general population vs ASD without regression vs ASD with regression (points + mean +/- SE)
#   E  GSE6575: Hedges g, ASD regression minus ASD no regression (95% bootstrap CI), permutation p (10,000 shuffles)
#
#   Scores (same definitions as scripts 28 / 29):
#     Turnover = z(z(mean writers) + z(mean erasers));  Balance = z(z(mean writers) - z(mean erasers))
#   Descriptive, not cell-adjusted (cell-adjusted case-control betas are in Figure 13 / script 29).
#   AIPA pole = frozen AIPA_binary (SampleData). GSE42133: one sample per child.
#
#   Inputs: AIPA_Frozen_CUSG_Validation.xlsx (SampleData); CrossDisease_H3K9/expr_cache/Expr_<arm>.rds
#           (GPL570 / GPL6244 from scripts 22 / 22b, GSE42133 / GSE6575 from script 29 -> run 29 first);
#           GSE6575_series_matrix.txt (regression labels), GSE42133_series_matrix.txt (repeat draws)
# Output: CrossDisease_H3K9/  FigureS_FourASD_Turnover_Balance_Regression.png/pdf + _tables.xlsx
# ============================================================================

suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
for (p in c("writexl", "readxl")) if (!requireNamespace(p, quietly = TRUE)) stop("install.packages('", p, "')")
setwd("~/Desktop/TAO/AIPA_Frozen_CUSG_Validation")
DIR    <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
SEARCH <- normalizePath(Sys.getenv("SEARCH_ROOT", "~/Desktop/TAO"), mustWork = TRUE)
OUT    <- file.path(DIR, "CrossDisease_H3K9"); CACHE <- file.path(OUT, "expr_cache")
N_BOOT <- 2000; N_PERM <- 10000; set.seed(20261119)

ARMS <- c("GPL570", "GPL6244", "GSE42133", "GSE6575")
ALAB <- c(GPL570 = "GSE18123 GPL570", GPL6244 = "GSE18123 GPL6244", GSE42133 = "GSE42133", GSE6575 = "GSE6575", Pooled = "Pooled (4 arms)")
ACOL <- c(GPL570 = "#7b5cd6", GPL6244 = "#1baf7a", GSE42133 = "#0b0b0b", GSE6575 = "#d1477a", Pooled = "#eb6834")

# ---------------------------------------------------------------- gene sets (explicit)
WRITERS <- c("SETDB1", "SETDB2", "SUV39H1", "SUV39H2", "EHMT1", "EHMT2", "TRIM28",
             "TASOR", "MPHOSPH8", "PPHLN1", "MORC2")
ERASERS <- c("KDM4A", "KDM4B", "KDM4C", "KDM3A", "KDM3B", "PHF8", "KDM7A")
DNA_WRITERS <- c("DNMT1", "DNMT3A", "DNMT3B", "UHRF1")
DNA_ERASERS <- c("TET1", "TET2", "TET3", "TDG")
HUSH <- c("TASOR", "MPHOSPH8", "PPHLN1", "MORC2")
ISG6 <- c("IFI27", "IFI44L", "IFIT1", "ISG15", "RSAD2", "SIGLEC1")
OLD2NEW <- c(FAM208A = "TASOR", JHDM1D = "KDM7A", JMJD2A = "KDM4A", JMJD2B = "KDM4B", JMJD2C = "KDM4C",
             JMJD1A = "KDM3A", JMJD1B = "KDM3B")
MAIN <- c(H3K9_Turnover = "H3K9 Turnover", H3K9_Balance = "H3K9 Balance (W-E)",
          DNA_Turnover = "DNA Turnover", DNA_Balance = "DNA Balance (W-E)")
REGF <- c(MAIN, H3K9_Writer = "H3K9 writers", H3K9_Eraser = "H3K9 erasers", HUSH = "HUSH complex",
          SETDB1 = "SETDB1", KDM4A = "KDM4A", KDM4C = "KDM4C", DNA_Writer = "DNA writers", DNA_Eraser = "DNA erasers",
          ISG6 = "ISG6 (core ISG)", AIPA_H = "AIPA-H (frozen)",
          Mito5_CAS = "Mito5 CAS", Mito5_CPS = "Mito5 CPS", Mito5_CUS = "Mito5 CUS", Mito5_CUSG = "Mito5 CUSG")

# ---------------------------------------------------------------- inputs
XLSX <- file.path(DIR, "AIPA_Frozen_CUSG_Validation.xlsx")
SD <- if (file.exists(XLSX) && "SampleData" %in% readxl::excel_sheets(XLSX)) as.data.frame(readxl::read_excel(XLSX, sheet = "SampleData")) else
  read.csv(file.path(DIR, "08_Analysis_Sample_Level.csv"), stringsAsFactors = FALSE)
SD <- SD[SD$Arm %in% ARMS & SD$Group %in% c("ASD", "Control"), ]
find_file <- function(name) { pat <- paste0("^", gsub("\\.", "\\\\.", name), "(\\.gz)?$")
  h <- c(list.files(SEARCH, pattern = pat, recursive = TRUE, full.names = TRUE), list.files(CACHE, pattern = pat, full.names = TRUE))
  h <- h[!grepl("__MACOSX", h)]; if (!length(h)) stop("File not found under ", SEARCH, ": ", name); h[1] }
meta_lines <- function(path) { con <- if (grepl("\\.gz$", path)) gzfile(path, "r") else file(path, "r"); L <- character()
  repeat { l <- readLines(con, n = 2000, warn = FALSE); if (!length(l)) break
    L <- c(L, l[startsWith(l, "!Sample_")]); if (any(grepl("^!series_matrix_table_begin", l))) break }
  close(con); L }
grab <- function(L, tag) gsub("^\"|\"$", "", strsplit(L[startsWith(L, tag)][1], "\t")[[1]][-1])
# GSE6575 regression labels (as script 16)
L75 <- meta_lines(find_file("GSE6575_series_matrix.txt"))
PH <- data.frame(Sample = grab(L75, "!Sample_geo_accession"), Group4 = trimws(sub(",.*$", "", grab(L75, "!Sample_characteristics_ch1"))))
MAP <- c("Autism with regression" = "ASD regression", "Autism no regression" = "ASD no regression",
         "General population" = "General population", "mental retardation or developmental delay" = "MR/DD")
if (!all(PH$Group4 %in% names(MAP))) stop("Unexpected GSE6575 labels: ", paste(setdiff(unique(PH$Group4), names(MAP)), collapse = " | "))
PH$Grp <- unname(MAP[PH$Group4])
# GSE42133 repeat draws (as script 29)
L42 <- meta_lines(find_file("GSE42133_series_matrix.txt"))
m42 <- data.frame(Sample = grab(L42, "!Sample_geo_accession"), Title = grab(L42, "!Sample_title"))
m42$Child <- sub("-[0-9]+[a-z]?$", "", sub("^.*_", "", m42$Title)); DROP42 <- m42$Sample[duplicated(m42$Child)]

# ---------------------------------------------------------------- scores
z_safe <- function(v) { s <- sd(v, na.rm = TRUE); if (!is.finite(s) || s == 0) return(rep(NA_real_, length(v))); (v - mean(v, na.rm = TRUE)) / s }
zrow <- function(M) { mu <- rowMeans(M); s <- sqrt(rowSums((M - mu)^2) / (ncol(M) - 1)); (M - mu) / s }
gm <- function(Z, g) { g <- intersect(g, rownames(Z)); if (!length(g)) return(rep(NA_real_, ncol(Z))); z_safe(colMeans(Z[g, , drop = FALSE])) }
S <- do.call(rbind, lapply(ARMS, function(k) {
  f <- file.path(CACHE, paste0("Expr_", k, ".rds")); if (!file.exists(f)) stop("Missing ", f, " - run script 29 first")
  G <- readRDS(f); rn <- toupper(rownames(G)); rn <- ifelse(rn %in% names(OLD2NEW), OLD2NEW[rn], rn)
  keep <- !duplicated(rn); G <- G[keep, , drop = FALSE]; rownames(G) <- rn[keep]
  a <- SD[SD$Arm == k, ]; if (k == "GSE42133") a <- a[!a$Sample %in% DROP42, ]
  j <- match(a$Sample, colnames(G)); a <- a[!is.na(j), ]; G <- G[, j[!is.na(j)], drop = FALSE]
  G <- G[rowSums(!is.finite(G)) == 0, , drop = FALSE]; G <- G[apply(G, 1, sd) > 0, , drop = FALSE]; Z <- zrow(G)
  w <- gm(Z, WRITERS); e <- gm(Z, ERASERS); dw <- gm(Z, DNA_WRITERS); de <- gm(Z, DNA_ERASERS)
  d <- data.frame(Arm = k, Sample = a$Sample, ASD = as.integer(a$Group == "ASD"),
                  Pole = ifelse(a$AIPA_binary == "AIPA_pos", "AIPA+", "AIPA-"),
                  H3K9_Turnover = z_safe(w + e), H3K9_Balance = z_safe(w - e),
                  DNA_Turnover = z_safe(dw + de), DNA_Balance = z_safe(dw - de),
                  H3K9_Writer = w, H3K9_Eraser = e, HUSH = gm(Z, HUSH), SETDB1 = gm(Z, "SETDB1"), KDM4A = gm(Z, "KDM4A"),
                  KDM4C = gm(Z, "KDM4C"), DNA_Writer = dw, DNA_Eraser = de, ISG6 = gm(Z, ISG6),
                  AIPA_H = z_safe(as.numeric(a$AIPA_H_FROZEN)))
  for (L in c("Mito5_CAS", "Mito5_CPS", "Mito5_CUS", "Mito5_CUSG")) d[[L]] <- z_safe(as.numeric(a[[paste0("z_", L)]]))
  message(k, ": n = ", nrow(d), " (ASD ", sum(d$ASD), ", Control ", sum(d$ASD == 0), ")"); d }))
S$Grp6575 <- ifelse(S$Arm == "GSE6575", PH$Grp[match(S$Sample, PH$Sample)], NA)

# ---------------------------------------------------------------- statistics
hedges_g <- function(a, b) { a <- a[is.finite(a)]; b <- b[is.finite(b)]; na <- length(a); nb <- length(b)
  if (na < 3 || nb < 3) return(NA_real_); sp <- sqrt(((na - 1) * var(a) + (nb - 1) * var(b)) / (na + nb - 2))
  if (!is.finite(sp) || sp == 0) return(NA_real_); (mean(a) - mean(b)) / sp * (1 - 3 / (4 * (na + nb) - 9)) }
g_se <- function(g, na, nb) sqrt((na + nb) / (na * nb) + g^2 / (2 * (na + nb)))
boot_ci <- function(a, b) { a <- a[is.finite(a)]; b <- b[is.finite(b)]
  bs <- replicate(N_BOOT, hedges_g(sample(a, replace = TRUE), sample(b, replace = TRUE))); quantile(bs, c(.025, .975), na.rm = TRUE) }
perm_p <- function(a, b) { a <- a[is.finite(a)]; b <- b[is.finite(b)]; v <- c(a, b); k <- length(a); obs <- abs(mean(a) - mean(b))
  nul <- replicate(N_PERM, { i <- sample.int(length(v), k); abs(mean(v[i]) - mean(v[-i])) }); (sum(nul >= obs) + 1) / (N_PERM + 1) }
STRATA <- c("Control", "ASD AIPA-", "ASD AIPA+", "ASD all")
in_stratum <- function(d, s) switch(s, "Control" = d$ASD == 0, "ASD AIPA-" = d$ASD == 1 & d$Pole == "AIPA-",
                                    "ASD AIPA+" = d$ASD == 1 & d$Pole == "AIPA+", "ASD all" = d$ASD == 1)
LV <- do.call(rbind, lapply(ARMS, function(k) { d <- S[S$Arm == k, ]
  do.call(rbind, lapply(names(MAIN), function(f) do.call(rbind, lapply(STRATA, function(s) { v <- d[[f]][in_stratum(d, s)]; v <- v[is.finite(v)]
    data.frame(Arm = k, Score = f, Stratum = s, N = length(v), Mean = mean(v), CI_low = mean(v) - qt(.975, length(v) - 1) * sd(v) / sqrt(length(v)),
               CI_high = mean(v) + qt(.975, length(v) - 1) * sd(v) / sqrt(length(v))) })))) }))
CONTR <- list("ASD vs Control" = list(a = quote(ASD == 1), b = quote(ASD == 0)),
              "ASD AIPA+ vs Control AIPA+" = list(a = quote(ASD == 1 & Pole == "AIPA+"), b = quote(ASD == 0 & Pole == "AIPA+")),
              "ASD AIPA- vs Control AIPA-" = list(a = quote(ASD == 1 & Pole == "AIPA-"), b = quote(ASD == 0 & Pole == "AIPA-")),
              "ASD AIPA+ vs ASD AIPA-" = list(a = quote(ASD == 1 & Pole == "AIPA+"), b = quote(ASD == 1 & Pole == "AIPA-")))
CT <- do.call(rbind, lapply(ARMS, function(k) { d <- S[S$Arm == k, ]
  do.call(rbind, lapply(names(MAIN), function(f) do.call(rbind, lapply(names(CONTR), function(cn) {
    a <- d[[f]][eval(CONTR[[cn]]$a, d)]; b <- d[[f]][eval(CONTR[[cn]]$b, d)]; g <- hedges_g(a, b); ci <- boot_ci(a, b)
    data.frame(Arm = k, Score = f, Contrast = cn, N1 = sum(is.finite(a)), N2 = sum(is.finite(b)), g = g,
               SE = g_se(g, sum(is.finite(a)), sum(is.finite(b))), CI_low = ci[[1]], CI_high = ci[[2]], P_perm = perm_p(a, b)) })))) }))
CTP <- do.call(rbind, lapply(split(CT, list(CT$Score, CT$Contrast), drop = TRUE), function(r) { r <- r[is.finite(r$g), ]
  w <- 1 / r$SE^2; est <- sum(w * r$g) / sum(w); se <- sqrt(1 / sum(w)); Q <- sum(w * (r$g - est)^2)
  data.frame(Arm = "Pooled", Score = r$Score[1], Contrast = r$Contrast[1], N1 = sum(r$N1), N2 = sum(r$N2), g = est, SE = se,
             CI_low = est - 1.96 * se, CI_high = est + 1.96 * se, P_perm = NA, P_pooled = 2 * pnorm(-abs(est / se)),
             I2 = if (Q > 0) max(0, (Q - (nrow(r) - 1)) / Q) else 0, Arms_same_sign = sum(sign(r$g) == sign(est))) }))
CTall <- rbind(cbind(CT, P_pooled = NA, I2 = NA, Arms_same_sign = NA), CTP)
# GSE6575 regression
R6 <- S[S$Arm == "GSE6575" & S$Grp6575 %in% c("General population", "ASD no regression", "ASD regression"), ]
RG <- do.call(rbind, lapply(names(REGF), function(f) { a <- R6[[f]][R6$Grp6575 == "ASD regression"]; b <- R6[[f]][R6$Grp6575 == "ASD no regression"]
  ci <- boot_ci(a, b); data.frame(Feature = f, N_regression = sum(is.finite(a)), N_no_regression = sum(is.finite(b)),
    g = hedges_g(a, b), CI_low = ci[[1]], CI_high = ci[[2]], P_perm = perm_p(a, b)) }))
RG$q_BH <- p.adjust(RG$P_perm, "BH")
message("\n==== GSE6575: regression minus no regression ===="); print(RG, row.names = FALSE, digits = 3)
message("\n==== Pooled contrasts (4 arms) ===="); print(CTP[, c("Score", "Contrast", "g", "CI_low", "CI_high", "P_pooled", "I2", "Arms_same_sign")], row.names = FALSE, digits = 3)

# ---------------------------------------------------------------- figure
INK <- "#0b0b0b"; INK2 <- "#52514e"; MUTED <- "#8a8984"; GRID <- "#e6e5e0"; BLUE <- "#2a78d6"; ORANGE <- "#eb6834"
BS <- 7
th <- theme_minimal(base_size = BS) + theme(panel.grid.minor = element_blank(),
  plot.title = element_text(face = "bold", colour = INK, size = BS + 1), plot.subtitle = element_text(colour = INK2, size = BS - 0.5),
  axis.text = element_text(colour = INK2, size = BS - 0.5), axis.title = element_text(colour = INK2, size = BS),
  strip.text = element_text(face = "bold", colour = INK2, size = BS - 0.5), legend.text = element_text(size = BS - 0.5),
  legend.key.size = unit(3, "mm"), legend.position = "bottom", plot.margin = margin(2, 3, 2, 2))
lv <- LV; lv$StrL <- factor(lv$Stratum, levels = rev(STRATA)); lv$ScL <- factor(MAIN[lv$Score], levels = MAIN); lv$Arm <- factor(lv$Arm, levels = ARMS)
pd <- position_dodge(width = 0.7)
pA <- ggplot(lv, aes(Mean, StrL, colour = Arm)) +
  geom_vline(xintercept = 0, colour = MUTED, linetype = "dashed", linewidth = 0.3) +
  geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0, linewidth = 0.45, position = pd) +
  geom_point(size = 1.5, position = pd) + facet_wrap(~ ScL, nrow = 1) +
  scale_colour_manual(values = ACOL, labels = ALAB, name = NULL) +
  labs(x = "Mean score (z within cohort), 95% CI", y = NULL, title = "A  Turnover and Balance by stratum") +
  th + theme(panel.grid.major.y = element_blank()) + guides(colour = guide_legend(nrow = 1))
ct <- CTall; ct$ConL <- factor(ct$Contrast, levels = rev(names(CONTR))); ct$ScL <- factor(MAIN[ct$Score], levels = MAIN)
ct$Arm <- factor(ct$Arm, levels = c(ARMS, "Pooled"))
pB <- ggplot(ct, aes(g, ConL, colour = Arm, shape = Arm == "Pooled")) +
  geom_vline(xintercept = 0, colour = MUTED, linetype = "dashed", linewidth = 0.3) +
  geom_errorbarh(aes(xmin = pmax(CI_low, -2.5), xmax = pmin(CI_high, 2.5)), height = 0, linewidth = 0.45, position = position_dodge(width = 0.75)) +
  geom_point(size = 1.6, position = position_dodge(width = 0.75)) + facet_wrap(~ ScL, nrow = 1) +
  scale_colour_manual(values = ACOL, labels = ALAB, name = NULL) + scale_shape_manual(values = c(16, 18), guide = "none") +
  coord_cartesian(xlim = c(-2.5, 2.5)) +
  labs(x = "Hedges g (95% bootstrap CI; pooled = inverse variance)", y = NULL, title = "B  Contrasts",
       subtitle = "Diamond = pooled over the four cohorts; per-cohort permutation p and pooled p in the tables") +
  th + theme(panel.grid.major.y = element_blank()) + guides(colour = guide_legend(nrow = 1))
msd <- function(v) { v <- v[is.finite(v)]; c(N = length(v), Mean = mean(v), SE = sd(v) / sqrt(length(v))) }
TB <- do.call(rbind, lapply(ARMS, function(k) { d <- S[S$Arm == k, ]
  do.call(rbind, lapply(names(MAIN), function(f) do.call(rbind, lapply(c("AIPA-", "AIPA+"), function(p) do.call(rbind, lapply(0:1, function(g)
    data.frame(Arm = k, Score = f, Pole = p, Group = c("Control", "ASD")[g + 1], t(msd(d[[f]][d$Pole == p & d$ASD == g]))))))))) }))
tb <- TB; tb$ArmL <- factor(ALAB[tb$Arm], levels = ALAB[ARMS]); SHORT <- c(H3K9_Turnover = "H3K9\nTurnover", H3K9_Balance = "H3K9\nBalance", DNA_Turnover = "DNA\nTurnover", DNA_Balance = "DNA\nBalance")
tb$ScL <- factor(SHORT[tb$Score], levels = SHORT)
tb$Group <- factor(tb$Group, levels = c("Control", "ASD")); dg <- position_dodge(width = 0.2)
pC <- ggplot(tb, aes(Pole, Mean, colour = Group, shape = Group, linetype = Group, group = Group)) +
  geom_hline(yintercept = 0, colour = GRID, linewidth = 0.3) +
  geom_errorbar(aes(ymin = Mean - SE, ymax = Mean + SE), width = 0.1, linetype = "solid", linewidth = 0.35, position = dg) +
  geom_line(linewidth = 0.5, position = dg) + geom_point(size = 1.4, position = dg) +
  geom_text(aes(y = -Inf, label = N), vjust = -0.3, size = 1.9, show.legend = FALSE, position = position_dodge(width = 0.6)) +
  facet_grid(ScL ~ ArmL) +
  scale_colour_manual(values = c(Control = MUTED, ASD = INK), name = NULL) + scale_shape_manual(values = c(Control = 1, ASD = 16), name = NULL) +
  scale_linetype_manual(values = c(Control = "22", ASD = "solid"), name = NULL) + scale_x_discrete(expand = expansion(add = 0.4)) +
  labs(x = "Frozen AIPA pole", y = "Score (z), +/- SE", title = "C  Turnover and Balance in each AIPA pole") +
  th + theme(panel.grid.major.x = element_blank(), panel.grid.major.y = element_line(colour = GRID, linewidth = 0.25),
             strip.text.y = element_text(angle = 0, hjust = 0))
r6 <- R6[, c("Grp6575", names(MAIN))]; r6l <- do.call(rbind, lapply(names(MAIN), function(f) data.frame(Grp = r6$Grp6575, Score = f, Value = r6[[f]])))
r6l$Grp <- factor(r6l$Grp, levels = c("General population", "ASD no regression", "ASD regression"),
                  labels = c("Control", "ASD\nno regr.", "ASD\nregr."))
r6l$ScL <- factor(MAIN[r6l$Score], levels = MAIN)
r6m <- aggregate(Value ~ Grp + ScL, r6l, function(v) c(m = mean(v), se = sd(v) / sqrt(length(v)), n = length(v)))
r6m <- data.frame(r6m[, 1:2], m = r6m$Value[, "m"], se = r6m$Value[, "se"], n = r6m$Value[, "n"])
pD <- ggplot(r6l, aes(Grp, Value)) + geom_hline(yintercept = 0, colour = MUTED, linewidth = 0.3) +
  geom_jitter(width = 0.12, alpha = 0.5, size = 0.9, colour = MUTED) +
  geom_errorbar(data = r6m, aes(y = m, ymin = m - se, ymax = m + se), width = 0.15, linewidth = 0.45, colour = INK) +
  geom_point(data = r6m, aes(y = m), size = 1.8, colour = INK) +
  geom_text(data = r6m, aes(y = -Inf, label = paste0("n=", n)), vjust = -0.4, size = 1.7, colour = INK2) +
  facet_wrap(~ ScL, nrow = 2) + labs(x = NULL, y = "Score (z within GSE6575)", title = "D  GSE6575: regressive vs non-regressive autism",
       subtitle = "Control = general population") +
  th + theme(panel.grid.major.x = element_blank(), panel.grid.major.y = element_line(colour = GRID, linewidth = 0.25))
rg <- RG; rg$FL <- factor(REGF[rg$Feature], levels = rev(REGF)); rg$Main <- ifelse(rg$Feature %in% names(MAIN), "Turnover / Balance", "other modules")
xr <- max(rg$CI_high, na.rm = TRUE)
pE <- ggplot(rg, aes(g, FL, colour = Main)) +
  geom_vline(xintercept = 0, colour = MUTED, linetype = "dashed", linewidth = 0.3) +
  geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0, linewidth = 0.45) + geom_point(size = 1.6) +
  geom_text(aes(x = xr + 0.1, label = sprintf("p=%.3f", P_perm)), hjust = 0, size = 2, colour = INK2) +
  scale_colour_manual(values = c("Turnover / Balance" = ORANGE, "other modules" = BLUE), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.3))) +
  labs(x = "Hedges g, regression minus no regression (95% CI)", y = NULL,
       title = "E  GSE6575: regression vs no regression", subtitle = "Permutation p (10,000 shuffles); BH q in the tables") + th
fig <- pA / pB / pC / (pD | pE) + plot_layout(heights = c(0.8, 0.9, 1.5, 1.2))
ggsave(file.path(OUT, "FigureS_FourASD_Turnover_Balance_Regression.pdf"), fig, width = 180, height = 260, units = "mm")
ggsave(file.path(OUT, "FigureS_FourASD_Turnover_Balance_Regression.png"), fig, width = 180, height = 260, units = "mm", dpi = 600, bg = "white")
writexl::write_xlsx(list(A_levels_by_stratum = LV, B_contrasts = CTall, C_by_pole = TB, E_GSE6575_regression = RG,
  GSE6575_groups = as.data.frame(table(Group = R6$Grp6575)),
  Gene_sets = data.frame(Set = c("H3K9 writers", "H3K9 erasers", "DNA writers", "DNA erasers", "HUSH", "ISG6"),
    Genes = c(paste(WRITERS, collapse = ", "), paste(ERASERS, collapse = ", "), paste(DNA_WRITERS, collapse = ", "),
              paste(DNA_ERASERS, collapse = ", "), paste(HUSH, collapse = ", "), paste(ISG6, collapse = ", ")))),
  file.path(OUT, "FigureS_FourASD_Turnover_Balance_Regression_tables.xlsx"))
message("Wrote outputs to: ", OUT)
