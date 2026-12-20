# ============================================================================
# 33  SUPPLEMENT: H3K27 METHYLATION MACHINERY (PRC2 writers, KDM6 erasers)
#     same model and random-module check as Figure 13 (scripts 28 / 29)
#
#   A  Seven cohorts (locked AIPA sample list): case-control difference per module, cell-adjusted, HC3
#   B  Four ASD cohorts (frozen SampleData) + pooled (inverse variance), cell-adjusted
#      Frame in A and B = outside 95% of N_RAND expression-decile-matched random modules of the same structure
#   C  H3K27 Turnover by frozen AIPA pole, Control vs ASD, four ASD cohorts
#   D  GSE6575: regressive vs non-regressive autism, Hedges g (95% bootstrap CI), permutation p
#
#   Modules (explicit):
#     H3K27 writers (PRC2): EZH2, EZH1, SUZ12, EED
#     H3K27 erasers (KDM6, Fe(II)/2-oxoglutarate-dependent JmjC): KDM6A, KDM6B
#       (UTY, the Y-linked KDM6 paralogue, is left out: sex differs between cohorts)
#     Turnover = z(z(mean writers) + z(mean erasers)); Balance = z(z(mean writers) - z(mean erasers))
#     Reference row: H3K9 Turnover (as in Figure 13), to compare H3K27 with H3K9 directly
#   Cautions: KDM6B is inflammation-inducible and high in monocytes; EZH2 marks proliferating cells -> cell
#   adjustment and the random check matter. mRNA only.
#
#   Inputs: CrossDisease_H3K9/expr_cache/Expr_<KEY>.rds (scripts 22 / 22b / 29), AIPA_Locked_All_Samples.csv,
#           AIPA_Frozen_CUSG_Validation.xlsx (SampleData), GSE6575 / GSE42133 series matrices
# Output: CrossDisease_H3K9/  FigureS_H3K27_Machinery.png/pdf + _tables.xlsx
# ============================================================================

suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
for (p in c("writexl", "readxl")) if (!requireNamespace(p, quietly = TRUE)) stop("install.packages('", p, "')")
setwd("~/Desktop/TAO/AIPA_Frozen_CUSG_Validation")
DIR    <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
SEARCH <- normalizePath(Sys.getenv("SEARCH_ROOT", "~/Desktop/TAO"), mustWork = TRUE)
OUT    <- file.path(DIR, "CrossDisease_H3K9"); CACHE <- file.path(OUT, "expr_cache")
N_RAND <- as.integer(Sys.getenv("N_RAND", "1000")); N_BOOT <- 2000; N_PERM <- 10000; K_PC <- 5
set.seed(20261120)

COH7 <- c(GPL570 = "ASD GPL570", GPL6244 = "ASD GPL6244", SEPSIS = "Sepsis", SLE = "SLE", CROHN = "Crohn",
          ALLERGY = "Allergy", DEMENTIA = "Dementia")
ASD4 <- c(GPL570 = "GSE18123 GPL570", GPL6244 = "GSE18123 GPL6244", GSE42133 = "GSE42133", GSE6575 = "GSE6575")

# ---------------------------------------------------------------- gene sets (explicit)
H3K27_W <- c("EZH2", "EZH1", "SUZ12", "EED")
H3K27_E <- c("KDM6A", "KDM6B")
H3K9_W  <- c("SETDB1", "SETDB2", "SUV39H1", "SUV39H2", "EHMT1", "EHMT2", "TRIM28",
             "TASOR", "MPHOSPH8", "PPHLN1", "MORC2")
H3K9_E  <- c("KDM4A", "KDM4B", "KDM4C", "KDM3A", "KDM3B", "PHF8", "KDM7A")
H3K4_W  <- c("KMT2A", "KMT2B", "KMT2C", "KMT2D", "SETD1A", "SETD1B")
H3K4_E  <- c("KDM5A", "KDM5B", "KDM5C", "KDM1A", "KDM1B")          # KDM5D (Y-linked) left out
CELLSETS <- list(
  cell_T    = c("CD3D", "CD3E", "CD3G", "CD2", "CD247"),
  cell_B    = c("CD19", "MS4A1", "CD79A", "CD79B", "CD22"),
  cell_Mono = c("CD14", "LYZ", "CSF1R", "FCN1", "CD68"),
  cell_NK   = c("NKG7", "GNLY", "KLRD1", "KLRF1", "NCAM1"),
  cell_Neut = c("FCGR3B", "CSF3R", "CXCR2", "FPR1", "MMP9"))
CELLS <- names(CELLSETS)
OLD2NEW <- c(FAM208A = "TASOR", JHDM1D = "KDM7A", JMJD2A = "KDM4A", JMJD2B = "KDM4B", JMJD2C = "KDM4C",
             JMJD1A = "KDM3A", JMJD1B = "KDM3B", UTX = "KDM6A", JMJD3 = "KDM6B",
             MLL = "KMT2A", MLL2 = "KMT2D", MLL3 = "KMT2C", MLL4 = "KMT2B", JARID1A = "KDM5A", JARID1B = "KDM5B",
             JARID1C = "KDM5C", AOF2 = "KDM1A", LSD1 = "KDM1A", AOF1 = "KDM1B")
GMOD <- list(
  H3K27_Writer   = list(type = "mean", W = H3K27_W),
  H3K27_Eraser   = list(type = "mean", W = H3K27_E),
  H3K27_Turnover = list(type = "turnover", W = H3K27_W, E = H3K27_E),
  H3K27_Balance  = list(type = "balance", W = H3K27_W, E = H3K27_E),
  EZH2           = list(type = "mean", W = "EZH2"),
  KDM6A          = list(type = "mean", W = "KDM6A"),
  KDM6B          = list(type = "mean", W = "KDM6B"),
  H3K4_Turnover  = list(type = "turnover", W = H3K4_W, E = H3K4_E),
  H3K9_Turnover  = list(type = "turnover", W = H3K9_W, E = H3K9_E))
MLAB <- c(H3K27_Writer = "H3K27 writers (PRC2)", H3K27_Eraser = "H3K27 erasers (KDM6)", H3K27_Turnover = "H3K27 Turnover",
          H3K27_Balance = "H3K27 Balance (W-E)", EZH2 = "EZH2", KDM6A = "KDM6A (UTX)", KDM6B = "KDM6B (JMJD3)",
          H3K4_Turnover = "H3K4 Turnover (reference)", H3K9_Turnover = "H3K9 Turnover (reference)")
EXCL <- unique(c(H3K27_W, H3K27_E, H3K9_W, H3K9_E, H3K4_W, H3K4_E, unlist(CELLSETS)))

# ---------------------------------------------------------------- inputs
fl <- list.files(SEARCH, pattern = "^AIPA_Locked_All_Samples\\.csv$", recursive = TRUE, full.names = TRUE)
if (!length(fl)) stop("AIPA_Locked_All_Samples.csv not found under ", SEARCH)
A <- read.csv(fl[1], stringsAsFactors = FALSE); A <- A[A$ComparisonGroup %in% c("Control", "Disease"), ]
XLSX <- file.path(DIR, "AIPA_Frozen_CUSG_Validation.xlsx")
SD <- if (file.exists(XLSX) && "SampleData" %in% readxl::excel_sheets(XLSX)) as.data.frame(readxl::read_excel(XLSX, sheet = "SampleData")) else
  read.csv(file.path(DIR, "08_Analysis_Sample_Level.csv"), stringsAsFactors = FALSE)
SD <- SD[SD$Group %in% c("ASD", "Control"), ]
find_file <- function(name) { pat <- paste0("^", gsub("\\.", "\\\\.", name), "(\\.gz)?$")
  h <- c(list.files(SEARCH, pattern = pat, recursive = TRUE, full.names = TRUE), list.files(CACHE, pattern = pat, full.names = TRUE))
  h <- h[!grepl("__MACOSX", h)]; if (!length(h)) stop("File not found under ", SEARCH, ": ", name); h[1] }
meta_lines <- function(path) { con <- if (grepl("\\.gz$", path)) gzfile(path, "r") else file(path, "r"); L <- character()
  repeat { l <- readLines(con, n = 2000, warn = FALSE); if (!length(l)) break
    L <- c(L, l[startsWith(l, "!Sample_")]); if (any(grepl("^!series_matrix_table_begin", l))) break }
  close(con); L }
grab <- function(L, tag) gsub("^\"|\"$", "", strsplit(L[startsWith(L, tag)][1], "\t")[[1]][-1])
L75 <- meta_lines(find_file("GSE6575_series_matrix.txt"))
PH <- data.frame(Sample = grab(L75, "!Sample_geo_accession"), Group4 = trimws(sub(",.*$", "", grab(L75, "!Sample_characteristics_ch1"))))
MAP <- c("Autism with regression" = "ASD regression", "Autism no regression" = "ASD no regression",
         "General population" = "Control", "mental retardation or developmental delay" = "MR/DD")
if (!all(PH$Group4 %in% names(MAP))) stop("Unexpected GSE6575 labels")
PH$Grp <- unname(MAP[PH$Group4])
L42 <- meta_lines(find_file("GSE42133_series_matrix.txt"))
m42 <- data.frame(Sample = grab(L42, "!Sample_geo_accession"), Title = grab(L42, "!Sample_title"))
m42$Child <- sub("-[0-9]+[a-z]?$", "", sub("^.*_", "", m42$Title)); DROP42 <- m42$Sample[duplicated(m42$Child)]

# ---------------------------------------------------------------- helpers
z_safe <- function(v) { s <- sd(v, na.rm = TRUE); if (!is.finite(s) || s == 0) return(rep(NA_real_, length(v))); (v - mean(v, na.rm = TRUE)) / s }
zrow <- function(M) { mu <- rowMeans(M); s <- sqrt(rowSums((M - mu)^2) / (ncol(M) - 1)); (M - mu) / s }
mod_score <- function(Z, m, W = m$W, E = m$E) {
  if (m$type == "mean") return(z_safe(colMeans(Z[W, , drop = FALSE])))
  w <- z_safe(colMeans(Z[W, , drop = FALSE])); e <- z_safe(colMeans(Z[E, , drop = FALSE]))
  if (m$type == "balance") z_safe(w - e) else z_safe(w + e) }
hc3 <- function(m) { X <- model.matrix(m)[, !is.na(coef(m)), drop = FALSE]; e <- residuals(m); h <- hatvalues(m)
  B <- solve(crossprod(X)); sqrt(diag(B %*% crossprod(X * (e / pmax(1 - h, 1e-7))) %*% B)) }
beta_many <- function(Y, dis, C) { Q <- qr(cbind(1, C)); rd <- qr.resid(Q, dis); RY <- qr.resid(Q, Y)
  b <- colSums(rd * RY) / sum(rd^2); res <- RY - outer(rd, b); df <- nrow(Y) - Q$rank - 1
  list(b = b, se = sqrt(colSums(res^2) / df / sum(rd^2))) }
draw_like <- function(dk, genes) { out <- character(length(genes))
  for (i in seq_along(genes)) { cand <- dk$bydec[[dk$dec[[genes[i]]]]]; cand <- cand[!cand %in% out]
    if (!length(cand)) cand <- dk$pool[!dk$pool %in% out]; out[i] <- cand[sample.int(length(cand), 1)] }
  out }
load_arm <- function(key, samples) {
  f <- file.path(CACHE, paste0("Expr_", key, ".rds")); if (!file.exists(f)) stop("Missing ", f, " - run scripts 22 / 22b / 29 first")
  G <- readRDS(f); rn <- toupper(rownames(G)); rn <- ifelse(rn %in% names(OLD2NEW), OLD2NEW[rn], rn)
  keep <- !duplicated(rn); G <- G[keep, , drop = FALSE]; rownames(G) <- rn[keep]
  j <- match(samples, colnames(G)); G <- G[, j[!is.na(j)], drop = FALSE]
  G <- G[rowSums(!is.finite(G)) == 0, , drop = FALSE]; G <- G[apply(G, 1, sd) > 0, , drop = FALSE]
  mu <- rowMeans(G); Z <- zrow(G)
  dec <- cut(rank(mu) / length(mu), breaks = seq(0, 1, 0.1), labels = FALSE, include.lowest = TRUE); names(dec) <- names(mu)
  pool <- setdiff(names(mu)[mu >= quantile(mu, 0.20)], EXCL)
  pc <- prcomp(t(Z[pool, , drop = FALSE]), center = TRUE, scale. = FALSE, rank. = K_PC)
  mods <- lapply(GMOD, function(m) { m$W <- intersect(m$W, rownames(Z)); if (!is.null(m$E)) m$E <- intersect(m$E, rownames(Z)); m })
  cells <- sapply(CELLSETS, function(gs) { g <- intersect(gs, rownames(Z)); z_safe(colMeans(Z[g, , drop = FALSE])) })
  scores <- sapply(names(mods), function(mn) { m <- mods[[mn]]
    if (length(m$W) && (is.null(m$E) || length(m$E))) mod_score(Z, m) else rep(NA_real_, ncol(Z)) })
  list(Z = Z, dec = dec, pool = pool, bydec = lapply(1:10, function(q) pool[dec[pool] == q]), PC = pc$x[, 1:K_PC, drop = FALSE],
       mods = mods, cells = cells, scores = scores, samples = colnames(Z),
       coverage = data.frame(Cohort = key, Module = names(mods), Measured = vapply(mods, function(m) paste(c(m$W, m$E), collapse = ", "), ""))) }
run_levels <- function(dk, dis, label) {
  out <- NULL; NUL <- list(); C0 <- dk$cells
  for (mn in names(GMOD)) { y <- dk$scores[, mn]; if (all(!is.finite(y))) next
    dd <- data.frame(y = y, Disease01 = dis, C0); fm <- lm(reformulate(c("Disease01", CELLS), "y"), data = dd)
    b <- coef(fm)[["Disease01"]]; se <- hc3(fm)[["Disease01"]]; df <- df.residual(fm)
    m <- dk$mods[[mn]]
    YR <- sapply(seq_len(N_RAND), function(r) mod_score(dk$Z, m, draw_like(dk, m$W), if (!is.null(m$E)) draw_like(dk, m$E) else NULL))
    br <- beta_many(cbind(y), dis, C0); bn <- beta_many(YR, dis, C0)
    br5 <- beta_many(cbind(y), dis, cbind(C0, dk$PC)); bn5 <- beta_many(YR, dis, cbind(C0, dk$PC))
    NUL[[mn]] <- list(b = bn$b, se = bn$se, rb = br$b, rse = br$se)
    out <- rbind(out, data.frame(Cohort = label, Module = mn, N = length(y), Beta = b, SE = se, P = 2 * pt(-abs(b / se), df),
                                 Percentile = 100 * mean(bn$b < br$b), Percentile_PC5 = 100 * mean(bn5$b < br5$b))) }
  out$q_BH <- p.adjust(out$P, "BH"); list(res = out, null = NUL) }

# ---------------------------------------------------------------- A: seven cohorts (locked sample list)
LEV7 <- NULL; COV <- NULL
for (k in names(COH7)) { a <- A[A$Cohort_Key == k, ]; dk <- load_arm(k, a$Sample)
  dis <- as.integer(a$ComparisonGroup[match(dk$samples, a$Sample)] == "Disease")
  r <- run_levels(dk, dis, k); LEV7 <- rbind(LEV7, r$res); COV <- rbind(COV, dk$coverage); message(k, " (seven-cohort panel) done") }
LEV7$Beyond_random <- LEV7$Percentile > 97.5 | LEV7$Percentile < 2.5

# ---------------------------------------------------------------- B-D: four ASD cohorts (frozen SampleData)
LEV4 <- NULL; NUL4 <- list(); S4 <- NULL
for (k in names(ASD4)) { a <- SD[SD$Arm == k, ]; if (k == "GSE42133") a <- a[!a$Sample %in% DROP42, ]
  dk <- load_arm(k, a$Sample); a <- a[match(dk$samples, a$Sample), ]
  dis <- as.integer(a$Group == "ASD"); r <- run_levels(dk, dis, k); LEV4 <- rbind(LEV4, r$res); NUL4[[k]] <- r$null
  S4 <- rbind(S4, data.frame(Arm = k, Sample = a$Sample, ASD = dis, Pole = ifelse(a$AIPA_binary == "AIPA_pos", "AIPA+", "AIPA-"),
                             AIPA_H = z_safe(as.numeric(a$AIPA_H_FROZEN)), dk$cells, dk$scores, check.names = FALSE))
  message(k, " (four-ASD panel) done") }
POOL <- do.call(rbind, lapply(names(GMOD), function(mn) { r <- LEV4[LEV4$Module == mn, ]
  w <- 1 / r$SE^2; est <- sum(w * r$Beta) / sum(w); se <- sqrt(1 / sum(w)); Q <- sum(w * (r$Beta - est)^2)
  nb <- lapply(names(ASD4), function(k) NUL4[[k]][[mn]])
  Wn <- sapply(nb, function(z) 1 / z$se^2); Bn <- sapply(nb, function(z) z$b); pn <- rowSums(Wn * Bn) / rowSums(Wn)
  rw <- sapply(nb, function(z) 1 / z$rse^2); rb <- sapply(nb, function(z) z$rb); real <- sum(rw * rb) / sum(rw)
  data.frame(Cohort = "Pooled", Module = mn, N = sum(r$N), Beta = est, SE = se, P = 2 * pnorm(-abs(est / se)),
             Percentile = 100 * mean(pn < real), Percentile_PC5 = NA, q_BH = NA,
             I2 = if (Q > 0) max(0, (Q - (nrow(r) - 1)) / Q) else 0, Arms_same_sign = sum(sign(r$Beta) == sign(est))) }))
POOL$q_BH <- p.adjust(POOL$P, "BH")
ALL4 <- rbind(cbind(LEV4, I2 = NA, Arms_same_sign = NA), POOL)
ALL4$Beyond_random <- ALL4$Percentile > 97.5 | ALL4$Percentile < 2.5

# ---------------------------------------------------------------- E: AIPA-H correlation and Disease x AIPA-H interaction
pspear <- function(x, y, C) { ok <- is.finite(x) & is.finite(y) & complete.cases(C); n <- sum(ok); k <- ncol(C)
  RC <- cbind(1, apply(C[ok, , drop = FALSE], 2, rank)); rx <- lm.fit(RC, rank(x[ok]))$residuals; ry <- lm.fit(RC, rank(y[ok]))$residuals
  r <- cor(rx, ry); dfree <- n - 2 - k; c(N = n, rho = r, P = 2 * pt(-abs(r * sqrt(dfree / max(1 - r^2, 1e-12))), dfree)) }
COR <- do.call(rbind, lapply(names(ASD4), function(k) { d <- S4[S4$Arm == k, ]
  do.call(rbind, lapply(names(GMOD), function(mn) {
    rows <- lapply(list(ASD = d$ASD == 1, Control = d$ASD == 0, All = rep(TRUE, nrow(d))), function(i)
      pspear(d$AIPA_H[i], d[[mn]][i], as.matrix(d[i, CELLS])))
    fm <- lm(reformulate(c("ASD * AIPA_H", CELLS), mn), data = d); it <- "ASD:AIPA_H"
    bi <- coef(fm)[[it]]; si <- hc3(fm)[[it]]
    data.frame(Arm = k, Module = mn, Group = names(rows), N = sapply(rows, `[[`, "N"), Partial_rho = sapply(rows, `[[`, "rho"),
               P = sapply(rows, `[[`, "P"), Interaction_ASDxAIPA = bi, P_interaction = 2 * pt(-abs(bi / si), df.residual(fm)), row.names = NULL) })) }))
CORP <- do.call(rbind, lapply(split(COR, list(COR$Module, COR$Group), drop = TRUE), function(r) {
  z <- atanh(r$Partial_rho); w <- r$N - 3 - length(CELLS); zp <- sum(w * z) / sum(w); se <- 1 / sqrt(sum(w))
  data.frame(Arm = "Pooled", Module = r$Module[1], Group = r$Group[1], N = sum(r$N), Partial_rho = tanh(zp),
             P = 2 * pnorm(-abs(zp / se)), Interaction_ASDxAIPA = NA, P_interaction = NA) }))
CORall <- rbind(COR, CORP)
message("\n==== AIPA-H partial Spearman (pooled over four ASD cohorts) ===="); print(CORP[order(CORP$Module, CORP$Group), ], row.names = FALSE, digits = 3)
message("\n==== Disease x AIPA-H interaction per cohort ===="); print(unique(COR[, c("Arm", "Module", "Interaction_ASDxAIPA", "P_interaction")]), row.names = FALSE, digits = 3)

# direct comparison: is H3K27 Turnover more strongly correlated with AIPA-H than H3K9 / H3K4 Turnover?
CMP <- list(c("H3K27_Turnover", "H3K9_Turnover"), c("H3K27_Turnover", "H3K4_Turnover"), c("H3K9_Turnover", "H3K4_Turnover"))
DIFF <- do.call(rbind, lapply(names(ASD4), function(k) { d0 <- S4[S4$Arm == k, ]
  do.call(rbind, lapply(c("ASD", "Control", "All"), function(g) {
    d <- switch(g, ASD = d0[d0$ASD == 1, ], Control = d0[d0$ASD == 0, ], All = d0); C <- as.matrix(d[, CELLS])
    do.call(rbind, lapply(CMP, function(cc) {
      zd <- function(dd, CC) atanh(pspear(dd$AIPA_H, dd[[cc[1]]], CC)[["rho"]]) - atanh(pspear(dd$AIPA_H, dd[[cc[2]]], CC)[["rho"]])
      est <- zd(d, C); bs <- replicate(1000, { i <- sample.int(nrow(d), replace = TRUE); tryCatch(zd(d[i, ], C[i, , drop = FALSE]), error = function(e) NA_real_) })
      data.frame(Arm = k, Group = g, Comparison = paste(cc, collapse = " vs "), Diff_z = est, SE = sd(bs, na.rm = TRUE)) })) })) }))
DIFFP <- do.call(rbind, lapply(split(DIFF, list(DIFF$Group, DIFF$Comparison), drop = TRUE), function(r) {
  w <- 1 / r$SE^2; e <- sum(w * r$Diff_z) / sum(w); se <- sqrt(1 / sum(w))
  data.frame(Arm = "Pooled", Group = r$Group[1], Comparison = r$Comparison[1], Diff_z = e, SE = se, P = 2 * pnorm(-abs(e / se)),
             Same_sign_arms = sum(sign(r$Diff_z) == sign(e))) }))
DIFFall <- rbind(cbind(DIFF, P = 2 * pnorm(-abs(DIFF$Diff_z / DIFF$SE)), Same_sign_arms = NA), DIFFP)
message("\n==== Difference in AIPA-H correlation (Fisher z; > 0 = first module more positively correlated), pooled ===="); print(DIFFP, row.names = FALSE, digits = 3)

msd <- function(v) { v <- v[is.finite(v)]; c(N = length(v), Mean = mean(v), SE = sd(v) / sqrt(length(v))) }
TB <- do.call(rbind, lapply(names(ASD4), function(k) { d <- S4[S4$Arm == k, ]
  do.call(rbind, lapply(c("AIPA-", "AIPA+"), function(p) do.call(rbind, lapply(0:1, function(g)
    data.frame(Arm = k, Pole = p, Group = c("Control", "ASD")[g + 1], t(msd(d$H3K27_Turnover[d$Pole == p & d$ASD == g]))))))) }))
hedges_g <- function(a, b) { a <- a[is.finite(a)]; b <- b[is.finite(b)]; na <- length(a); nb <- length(b)
  sp <- sqrt(((na - 1) * var(a) + (nb - 1) * var(b)) / (na + nb - 2)); (mean(a) - mean(b)) / sp * (1 - 3 / (4 * (na + nb) - 9)) }
R6 <- S4[S4$Arm == "GSE6575", ]; R6$Grp <- PH$Grp[match(R6$Sample, PH$Sample)]
RG <- do.call(rbind, lapply(names(GMOD), function(mn) { a <- R6[[mn]][R6$Grp == "ASD regression"]; b <- R6[[mn]][R6$Grp == "ASD no regression"]
  a <- a[is.finite(a)]; b <- b[is.finite(b)]; v <- c(a, b); k <- length(a); obs <- abs(mean(a) - mean(b))
  nul <- replicate(N_PERM, { i <- sample.int(length(v), k); abs(mean(v[i]) - mean(v[-i])) })
  bs <- replicate(N_BOOT, hedges_g(sample(a, replace = TRUE), sample(b, replace = TRUE)))
  data.frame(Module = mn, N_regression = length(a), N_no_regression = length(b), g = hedges_g(a, b),
             CI_low = quantile(bs, .025), CI_high = quantile(bs, .975), P_perm = (sum(nul >= obs) + 1) / (N_PERM + 1), row.names = NULL) }))
RG$q_BH <- p.adjust(RG$P_perm, "BH")
message("\n==== Four-ASD pooled ===="); print(POOL[, c("Module", "Beta", "P", "q_BH", "Percentile", "I2", "Arms_same_sign")], row.names = FALSE, digits = 3)
message("\n==== GSE6575 regression ===="); print(RG, row.names = FALSE, digits = 3)

# ---------------------------------------------------------------- figure
INK <- "#0b0b0b"; INK2 <- "#52514e"; MUTED <- "#8a8984"; GRID <- "#e6e5e0"; BLUE <- "#2a78d6"; ORANGE <- "#eb6834"
BS <- 7
th <- theme_minimal(base_size = BS) + theme(panel.grid.minor = element_blank(),
  plot.title = element_text(face = "bold", colour = INK, size = BS + 1), plot.subtitle = element_text(colour = INK2, size = BS - 0.5),
  axis.text = element_text(colour = INK2, size = BS - 0.5), axis.title = element_text(colour = INK2, size = BS),
  strip.text = element_text(face = "bold", colour = INK2, size = BS - 0.5), legend.text = element_text(size = BS - 0.5),
  legend.title = element_text(size = BS - 0.5), legend.key.size = unit(3, "mm"), legend.position = "bottom", plot.margin = margin(2, 10, 2, 2))
heat <- function(d, collab, title, vline) {
  d$ColL <- factor(collab[d$Cohort], levels = collab); d$ModL <- factor(MLAB[d$Module], levels = rev(MLAB))
  d$lab <- paste0(sprintf("%+.2f", d$Beta), ifelse(!is.na(d$q_BH) & d$q_BH < 0.05, "**", ifelse(d$P < 0.05, "*", "")))
  ggplot(d, aes(ColL, ModL, fill = pmax(pmin(Beta, 1), -1))) + geom_tile(colour = "white", linewidth = 0.5) +
    geom_tile(data = d[d$Beyond_random %in% TRUE, ], colour = INK, linewidth = 0.7, fill = NA) +
    geom_text(aes(label = lab), size = 2.45, colour = INK) +
    geom_hline(yintercept = 2.5, colour = INK2, linewidth = 0.3) + geom_vline(xintercept = vline, colour = INK2, linewidth = 0.3) +
    scale_fill_gradient2(low = BLUE, mid = "white", high = ORANGE, midpoint = 0, limits = c(-1, 1), breaks = c(-1, 0, 1),
                         name = "Disease vs Control (SD, cell-adjusted)",
                         guide = guide_colourbar(title.position = "left", title.vjust = 0.9, barwidth = unit(35, "mm"), barheight = unit(2.2, "mm"))) +
    scale_x_discrete(position = "top") + labs(x = NULL, y = NULL, title = title) +
    th + theme(panel.grid = element_blank(), axis.text.x = element_text(face = "bold", colour = INK, size = BS - 0.5),
               legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm")) }
pA <- heat(LEV7, setNames(sub(" ", "\n", COH7), names(COH7)), "A  H3K27 machinery across seven blood cohorts", 2.5)
pB <- heat(ALL4, c(GPL570 = "GSE18123\nGPL570", GPL6244 = "GSE18123\nGPL6244", GSE42133 = "GSE\n42133", GSE6575 = "GSE\n6575", Pooled = "Pooled\n(4 arms)"), "B  Four ASD cohorts", 4.5) +
  theme(axis.text.x = element_text(face = "bold", colour = INK, size = BS - 1.5)) +
  theme(legend.position = "none")
tb <- TB; tb$ArmL <- factor(ASD4[tb$Arm], levels = ASD4); tb$Pole <- factor(tb$Pole, levels = c("AIPA-", "AIPA+"))
tb$Group <- factor(tb$Group, levels = c("Control", "ASD")); dg <- position_dodge(width = 0.2)
pC <- ggplot(tb, aes(Pole, Mean, colour = Group, shape = Group, linetype = Group, group = Group)) +
  geom_hline(yintercept = 0, colour = GRID, linewidth = 0.3) +
  geom_errorbar(aes(ymin = Mean - SE, ymax = Mean + SE), width = 0.1, linetype = "solid", linewidth = 0.35, position = dg) +
  geom_line(linewidth = 0.5, position = dg) + geom_point(size = 1.4, position = dg) + facet_wrap(~ ArmL, nrow = 1) +
  scale_colour_manual(values = c(Control = MUTED, ASD = INK), name = NULL) + scale_shape_manual(values = c(Control = 1, ASD = 16), name = NULL) +
  scale_linetype_manual(values = c(Control = "22", ASD = "solid"), name = NULL) + scale_x_discrete(expand = expansion(add = 0.4)) +
  labs(x = "Frozen AIPA pole", y = "H3K27 Turnover (z), +/- SE", title = "C  H3K27 Turnover by AIPA pole") +
  th + theme(panel.grid.major.x = element_blank(), panel.grid.major.y = element_line(colour = GRID, linewidth = 0.25))
rg <- RG; rg$ML <- factor(MLAB[rg$Module], levels = rev(MLAB)); xr <- max(rg$CI_high, na.rm = TRUE)
pD <- ggplot(rg, aes(g, ML)) + geom_vline(xintercept = 0, colour = MUTED, linetype = "dashed", linewidth = 0.3) +
  geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0, linewidth = 0.45, colour = BLUE) + geom_point(size = 1.6, colour = BLUE) +
  geom_text(aes(x = xr + 0.1, label = sprintf("p=%.3f", P_perm)), hjust = 0, size = 2, colour = INK2) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.3))) +
  labs(x = "Hedges g, regression minus no regression (95% CI)", y = NULL, title = "D  GSE6575: regression vs no regression",
       subtitle = "Permutation p (10,000 shuffles); BH q in the tables") + th
ce <- CORall[CORall$Group %in% c("ASD", "Control") & CORall$Module %in% c("H3K27_Turnover", "H3K27_Writer", "H3K27_Eraser", "KDM6B", "H3K4_Turnover", "H3K9_Turnover"), ]
ce$ML <- factor(MLAB[ce$Module], levels = rev(MLAB)); ce$Arm <- factor(ce$Arm, levels = c(names(ASD4), "Pooled"))
ACOL <- c(GPL570 = "#7b5cd6", GPL6244 = "#1baf7a", GSE42133 = "#0b0b0b", GSE6575 = "#d1477a", Pooled = "#eb6834")
pE <- ggplot(ce, aes(Partial_rho, ML, colour = Arm, shape = Arm == "Pooled")) +
  geom_vline(xintercept = 0, colour = MUTED, linetype = "dashed", linewidth = 0.3) +
  geom_point(size = 1.7, position = position_dodge(width = 0.6)) + facet_wrap(~ Group, nrow = 1) +
  scale_colour_manual(values = ACOL, labels = c(ASD4, Pooled = "Pooled"), name = NULL) + scale_shape_manual(values = c(16, 18), guide = "none") +
  coord_cartesian(xlim = c(-0.8, 0.8)) +
  labs(x = "Partial Spearman rho with AIPA-H (frozen), cell-adjusted", y = NULL, title = "E  Correlation with AIPA-H",
       subtitle = "Disease x AIPA-H interaction p in the tables") + th + guides(colour = guide_legend(nrow = 1))
fig <- pA / (pB | pD) / pC / pE + plot_layout(heights = c(1, 1, 0.75, 0.75))
ggsave(file.path(OUT, "FigureS_H3K27_Machinery.pdf"), fig, width = 180, height = 285, units = "mm")
ggsave(file.path(OUT, "FigureS_H3K27_Machinery.png"), fig, width = 180, height = 285, units = "mm", dpi = 600, bg = "white")
writexl::write_xlsx(list(A_seven_cohorts = LEV7, B_four_ASD = ALL4, C_by_pole = TB, D_GSE6575_regression = RG, E_AIPA_correlation = CORall, E_correlation_comparison = DIFFall, Gene_coverage = COV,
  Gene_sets = data.frame(Module = names(GMOD), Genes = vapply(GMOD, function(m) paste(c(m$W, m$E), collapse = ", "), ""))),
  file.path(OUT, "FigureS_H3K27_Machinery_tables.xlsx"))
message("Wrote outputs to: ", OUT)
