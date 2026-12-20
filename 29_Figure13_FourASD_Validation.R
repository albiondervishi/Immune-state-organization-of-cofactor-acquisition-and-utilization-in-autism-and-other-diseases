# ============================================================================
# 29  FIGURE 13 MODEL IN THE FOUR ASD BLOOD COHORTS (VALIDATION), WITH AGE WHERE AVAILABLE
#     GSE18123 GPL570, GSE18123 GPL6244, GSE42133 (GPL10558), GSE6575 (GPL570)
#
#   Same modules, model and random-module check as script 28:
#     lm(z_module ~ Disease + 5 cell proxies), HC3; frame = outside 95% of N_RAND random modules
#   Extra:
#     + age columns for the two GSE18123 arms (age at blood draw; GSE42133 and GSE6575 have no age in GEO)
#     ASD pooled over the four arms (inverse variance, fixed; I2 and DerSimonian-Laird random effects in tables)
#   AIPA pole = frozen AIPA-H (AIPA_binary from SampleData), as in the original Figure 13.
#   Mito5 rows = frozen z_Mito5_* scores from SampleData (no random check).
#   GSE42133: one sample per child (repeat blood draws of the same child removed, first draw kept).
#
#   Inputs (folder ~/Desktop/TAO/AIPA_Frozen_CUSG_Validation, files searched under ~/Desktop/TAO):
#     AIPA_Frozen_CUSG_Validation.xlsx (SampleData) or 08_Analysis_Sample_Level.csv
#     CrossDisease_H3K9/expr_cache/Expr_GPL570.rds, Expr_GPL6244.rds (scripts 22 / 22b)
#     GSE42133_series_matrix.txt (illuminaHumanv4.db), GSE6575_series_matrix.txt (hgu133plus2.db)
#     GSE18123 series matrices for age (found or downloaded with GEOquery, as in script 25)
# Output: CrossDisease_H3K9/  Figure13_FourASD_Validation.png/pdf + _tables.xlsx
# ============================================================================

suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
need_pk <- c("data.table", "AnnotationDbi", "illuminaHumanv4.db", "hgu133plus2.db", "GEOquery", "writexl", "readxl", "R.utils")
miss_pk <- need_pk[!vapply(need_pk, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss_pk)) stop("Install first:\n  BiocManager::install(c(", paste0("'", miss_pk, "'", collapse = ", "), "))")

setwd("~/Desktop/TAO/AIPA_Frozen_CUSG_Validation")
DIR    <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
SEARCH <- normalizePath(Sys.getenv("SEARCH_ROOT", "~/Desktop/TAO"), mustWork = TRUE)
OUT    <- file.path(DIR, "CrossDisease_H3K9"); CACHE <- file.path(OUT, "expr_cache")
dir.create(CACHE, showWarnings = FALSE, recursive = TRUE)
N_RAND <- as.integer(Sys.getenv("N_RAND", "1000")); K_PC <- 5
set.seed(20261119)

ARMS <- c("GPL570", "GPL6244", "GSE42133", "GSE6575")
LAB  <- c(GPL570 = "GSE18123\nGPL570", GPL6244 = "GSE18123\nGPL6244", GSE42133 = "GSE42133", GSE6575 = "GSE6575",
          ASD_pooled = "ASD pooled\n(4 arms)")
AGE_ARMS <- c("GPL570", "GPL6244")

# ---------------------------------------------------------------- gene sets (explicit, as script 28)
WRITERS <- c("SETDB1", "SETDB2", "SUV39H1", "SUV39H2", "EHMT1", "EHMT2", "TRIM28",
             "TASOR", "MPHOSPH8", "PPHLN1", "MORC2")
ERASERS <- c("KDM4A", "KDM4B", "KDM4C", "KDM3A", "KDM3B", "PHF8", "KDM7A")
DNA_WRITERS <- c("DNMT1", "DNMT3A", "DNMT3B", "UHRF1")
DNA_ERASERS <- c("TET1", "TET2", "TET3", "TDG")
HUSH <- c("TASOR", "MPHOSPH8", "PPHLN1", "MORC2")
ISG6 <- c("IFI27", "IFI44L", "IFIT1", "ISG15", "RSAD2", "SIGLEC1")
CELLSETS <- list(
  cell_T    = c("CD3D", "CD3E", "CD3G", "CD2", "CD247"),
  cell_B    = c("CD19", "MS4A1", "CD79A", "CD79B", "CD22"),
  cell_Mono = c("CD14", "LYZ", "CSF1R", "FCN1", "CD68"),
  cell_NK   = c("NKG7", "GNLY", "KLRD1", "KLRF1", "NCAM1"),
  cell_Neut = c("FCGR3B", "CSF3R", "CXCR2", "FPR1", "MMP9"))
OLD2NEW <- c(FAM208A = "TASOR", JHDM1D = "KDM7A", JMJD2A = "KDM4A", JMJD2B = "KDM4B", JMJD2C = "KDM4C",
             JMJD1A = "KDM3A", JMJD1B = "KDM3B")
CELLS <- names(CELLSETS)
GMOD <- list(
  H3K9_Writer   = list(type = "mean", W = WRITERS),
  H3K9_Eraser   = list(type = "mean", W = ERASERS),
  H3K9_Turnover = list(type = "turnover", W = WRITERS, E = ERASERS),
  H3K9_Balance  = list(type = "balance", W = WRITERS, E = ERASERS),
  HUSH          = list(type = "mean", W = HUSH),
  SETDB1        = list(type = "mean", W = "SETDB1"),
  KDM4A         = list(type = "mean", W = "KDM4A"),
  KDM4C         = list(type = "mean", W = "KDM4C"),
  DNA_Turnover  = list(type = "turnover", W = DNA_WRITERS, E = DNA_ERASERS),
  DNA_Balance   = list(type = "balance", W = DNA_WRITERS, E = DNA_ERASERS),
  ISG6          = list(type = "mean", W = ISG6))
MITO_MOD <- c("Mito5_CAS", "Mito5_CPS", "Mito5_CUS", "Mito5_CUSG")
MLAB <- c(H3K9_Writer = "H3K9 writers", H3K9_Eraser = "H3K9 erasers", H3K9_Turnover = "H3K9 Turnover",
          H3K9_Balance = "H3K9 Balance (W-E)", HUSH = "HUSH complex", SETDB1 = "SETDB1", KDM4A = "KDM4A", KDM4C = "KDM4C",
          DNA_Turnover = "DNA Turnover", DNA_Balance = "DNA Balance (W-E)", ISG6 = "ISG6 (core ISG)",
          Mito5_CAS = "Mito5 CAS (uptake)", Mito5_CPS = "Mito5 CPS (processing)", Mito5_CUS = "Mito5 CUS (utilisation)",
          Mito5_CUSG = "Mito5 CUSG")
EXCL <- unique(c(WRITERS, ERASERS, DNA_WRITERS, DNA_ERASERS, ISG6, unlist(CELLSETS)))

# ---------------------------------------------------------------- frozen sample table
XLSX <- file.path(DIR, "AIPA_Frozen_CUSG_Validation.xlsx")
SD <- if (file.exists(XLSX) && "SampleData" %in% readxl::excel_sheets(XLSX)) as.data.frame(readxl::read_excel(XLSX, sheet = "SampleData")) else
  read.csv(file.path(DIR, "08_Analysis_Sample_Level.csv"), stringsAsFactors = FALSE)
SD <- SD[SD$Arm %in% ARMS & SD$Group %in% c("ASD", "Control"), ]
print(table(SD$Arm, SD$Group))

# ---------------------------------------------------------------- series-matrix helpers
find_file <- function(name, must = TRUE) {
  pat <- paste0("^", gsub("\\.", "\\\\.", name), "(\\.gz)?$")
  h <- c(list.files(SEARCH, pattern = pat, recursive = TRUE, full.names = TRUE), list.files(CACHE, pattern = pat, full.names = TRUE))
  h <- h[!grepl("__MACOSX", h)]; if (length(h)) return(h[1])
  if (must) stop("File not found under ", SEARCH, ": ", name); NA_character_ }
get_matrix_file <- function(gse, name) {
  f <- find_file(name, must = FALSE); if (!is.na(f)) return(f)
  message("Downloading ", gse, " series matrix with GEOquery ...")
  suppressMessages(GEOquery::getGEO(gse, GSEMatrix = TRUE, getGPL = FALSE, destdir = CACHE)); find_file(name) }
read_series_matrix <- function(path) {
  con <- if (grepl("\\.gz$", path)) gzfile(path, "r") else file(path, "r"); k <- 0
  repeat { l <- readLines(con, n = 2000, warn = FALSE); if (!length(l)) { close(con); stop("No data table in ", path) }
    w <- grep("^!series_matrix_table_begin", l); if (length(w)) { k <- k + w[1]; break }; k <- k + length(l) }
  close(con)
  dt <- data.table::fread(path, skip = k, header = TRUE, sep = "\t", quote = "\"", fill = TRUE, showProgress = FALSE)
  dt <- dt[!grepl("^!", dt[[1]])]
  M <- as.matrix(dt[, -1, with = FALSE]); storage.mode(M) <- "double"; rownames(M) <- as.character(dt[[1]]); M }
sample_meta <- function(path) {
  con <- if (grepl("\\.gz$", path)) gzfile(path, "r") else file(path, "r"); L <- character()
  repeat { l <- readLines(con, n = 2000, warn = FALSE); if (!length(l)) break
    L <- c(L, l[startsWith(l, "!Sample_")]); if (any(grepl("^!series_matrix_table_begin", l))) break }
  close(con)
  sp <- function(x) gsub("\"", "", strsplit(x, "\t")[[1]][-1])
  out <- data.frame(Sample = sp(L[startsWith(L, "!Sample_geo_accession")][1]),
                    Title = sp(L[startsWith(L, "!Sample_title")][1]), stringsAsFactors = FALSE)
  for (x in L[startsWith(L, "!Sample_characteristics_ch1")]) { v <- sp(x)
    for (j in seq_along(v)) { if (!grepl(":", v[j])) next
      key <- tolower(trimws(sub(":.*$", "", v[j]))); if (!key %in% names(out)) out[[key]] <- NA_character_
      out[[key]][j] <- trimws(sub("^[^:]*:", "", v[j])) } }
  out }
to_log2 <- function(M) { q <- quantile(M, 0.99, na.rm = TRUE)
  if (q > 100 && min(M, na.rm = TRUE) >= 0) log2(pmax(M, 1)) else M }
collapse_genes <- function(M, sym) {
  sym <- toupper(trimws(sub("\\s*(///|//|,|;).*$", "", sym))); sym <- ifelse(sym %in% names(OLD2NEW), OLD2NEW[sym], sym)
  ok <- !is.na(sym) & nzchar(sym) & sym != "---" & rowSums(is.finite(M)) > 0.8 * ncol(M)
  M <- M[ok, , drop = FALSE]; sym <- sym[ok]; mu <- rowMeans(M, na.rm = TRUE); o <- order(sym, -mu); first <- o[!duplicated(sym[o])]
  G <- M[first, , drop = FALSE]; rownames(G) <- sym[first]; G }
map_db <- function(ids, pkg) { db <- get(pkg, envir = asNamespace(pkg))
  unname(suppressMessages(AnnotationDbi::mapIds(db, keys = ids, column = "SYMBOL", keytype = "PROBEID", multiVals = "first"))) }

# ---------------------------------------------------------------- expression per arm
BUILD <- list(GSE42133 = list(gse = "GSE42133", file = "GSE42133_series_matrix.txt", db = "illuminaHumanv4.db"),
              GSE6575  = list(gse = "GSE6575",  file = "GSE6575_series_matrix.txt",  db = "hgu133plus2.db"))
get_expr <- function(k) {
  cf <- file.path(CACHE, paste0("Expr_", k, ".rds")); if (file.exists(cf)) return(readRDS(cf))
  if (!k %in% names(BUILD)) stop("Missing ", cf, " - run script 22 / 22b first")
  b <- BUILD[[k]]; M <- to_log2(read_series_matrix(get_matrix_file(b$gse, b$file)))
  G <- collapse_genes(M, map_db(rownames(M), b$db)); message(k, ": built ", nrow(G), " genes x ", ncol(G), " samples"); saveRDS(G, cf); G }
META <- list()
for (k in c("GSE42133", "GSE6575")) META[[k]] <- sample_meta(get_matrix_file(BUILD[[k]]$gse, BUILD[[k]]$file))

# GSE42133 repeat draws: same child id (title without the draw suffix) -> keep the first sample
m42 <- META$GSE42133; m42$Child <- sub("-[0-9]+[a-z]?$", "", sub("^.*_", "", m42$Title))
DROP42 <- m42$Sample[duplicated(m42$Child)]
message("GSE42133: ", length(DROP42), " repeat draws removed (", paste(m42$Title[m42$Sample %in% DROP42], collapse = ", "), ")")

# age for GSE18123 arms (as script 25)
SMX <- c(GPL570 = "GSE18123-GPL570_series_matrix.txt", GPL6244 = "GSE18123-GPL6244_series_matrix.txt")
AGE <- do.call(rbind, lapply(AGE_ARMS, function(k) { ch <- sample_meta(get_matrix_file("GSE18123", SMX[[k]]))
  ak <- grep("\\bage\\b", names(ch), value = TRUE)[1]; sk <- grep("gender|\\bsex\\b", names(ch), value = TRUE)[1]
  num <- suppressWarnings(as.numeric(gsub("[^0-9.]", "", ch[[ak]]))); mo <- grepl("month", ak) || median(num, na.rm = TRUE) > 25
  data.frame(Arm = k, Sample = ch$Sample, Age_years = if (mo) num / 12 else num,
             Sex = if (is.na(sk)) NA_character_ else tolower(ch[[sk]]), stringsAsFactors = FALSE) }))
for (k in c("GSE42133", "GSE6575")) if (length(grep("\\bage\\b", names(META[[k]])))) message(k, ": an age field exists in GEO - not used here (add to AGE_ARMS if wanted)")

# ---------------------------------------------------------------- scores
z_safe <- function(v) { s <- sd(v, na.rm = TRUE); if (!is.finite(s) || s == 0) return(rep(NA_real_, length(v))); (v - mean(v, na.rm = TRUE)) / s }
zrow <- function(M) { mu <- rowMeans(M); s <- sqrt(rowSums((M - mu)^2) / (ncol(M) - 1)); (M - mu) / s }
mod_score <- function(Z, m, W = m$W, E = m$E) {
  if (m$type == "mean") return(z_safe(colMeans(Z[W, , drop = FALSE])))
  w <- z_safe(colMeans(Z[W, , drop = FALSE])); e <- z_safe(colMeans(Z[E, , drop = FALSE]))
  if (m$type == "balance") z_safe(w - e) else z_safe(w + e) }
D <- list(); S <- list(); COV <- NULL
for (k in ARMS) {
  G <- get_expr(k); rn <- toupper(rownames(G)); rn <- ifelse(rn %in% names(OLD2NEW), OLD2NEW[rn], rn)
  keep <- !duplicated(rn); G <- G[keep, , drop = FALSE]; rownames(G) <- rn[keep]
  a <- SD[SD$Arm == k, ]; if (k == "GSE42133") a <- a[!a$Sample %in% DROP42, ]
  j <- match(a$Sample, colnames(G)); a <- a[!is.na(j), ]; G <- G[, j[!is.na(j)], drop = FALSE]
  G <- G[rowSums(!is.finite(G)) == 0, , drop = FALSE]; G <- G[apply(G, 1, sd) > 0, , drop = FALSE]
  mu <- rowMeans(G); Z <- zrow(G)
  dec <- cut(rank(mu) / length(mu), breaks = seq(0, 1, 0.1), labels = FALSE, include.lowest = TRUE); names(dec) <- names(mu)
  pool <- setdiff(names(mu)[mu >= quantile(mu, 0.20)], EXCL)
  pc <- prcomp(t(Z[pool, , drop = FALSE]), center = TRUE, scale. = FALSE, rank. = K_PC)
  mods <- lapply(GMOD, function(m) { m$W <- intersect(m$W, rownames(Z)); if (!is.null(m$E)) m$E <- intersect(m$E, rownames(Z)); m })
  for (mn in names(mods)) COV <- rbind(COV, data.frame(Arm = k, Module = mn, N_genes = length(c(mods[[mn]]$W, mods[[mn]]$E)),
    Missing = paste(setdiff(c(GMOD[[mn]]$W, GMOD[[mn]]$E), c(mods[[mn]]$W, mods[[mn]]$E)), collapse = ", ")))
  d <- data.frame(Arm = k, Sample = a$Sample, Disease01 = as.integer(a$Group == "ASD"),
                  Pole = factor(ifelse(a$AIPA_binary == "AIPA_pos", "AIPA+", "AIPA-"), levels = c("AIPA-", "AIPA+")))
  for (cs in CELLS) { g <- intersect(CELLSETS[[cs]], rownames(Z)); d[[cs]] <- z_safe(colMeans(Z[g, , drop = FALSE])) }
  for (mn in names(mods)) d[[mn]] <- if (length(mods[[mn]]$W) && (is.null(mods[[mn]]$E) || length(mods[[mn]]$E))) mod_score(Z, mods[[mn]]) else NA_real_
  for (L in MITO_MOD) d[[L]] <- z_safe(as.numeric(a[[paste0("z_", L)]]))
  if (k %in% AGE_ARMS) { ag <- AGE[AGE$Arm == k, ]; m <- match(d$Sample, ag$Sample); d$Age_years <- ag$Age_years[m]; d$Sex <- ag$Sex[m] }
  else { d$Age_years <- NA_real_; d$Sex <- NA_character_ }
  message(k, ": n = ", nrow(d), " (ASD ", sum(d$Disease01), " / Control ", sum(d$Disease01 == 0), ")",
          if (k %in% AGE_ARMS) paste0("; age available ", sum(is.finite(d$Age_years))) else "")
  D[[k]] <- list(Z = Z, dec = dec, pool = pool, bydec = lapply(1:10, function(q) pool[dec[pool] == q]), PC = pc$x[, 1:K_PC, drop = FALSE], mods = mods)
  S[[k]] <- d }

# ---------------------------------------------------------------- models
hc3 <- function(m) { X <- model.matrix(m)[, !is.na(coef(m)), drop = FALSE]; e <- residuals(m); h <- hatvalues(m)
  B <- solve(crossprod(X)); sqrt(diag(B %*% crossprod(X * (e / pmax(1 - h, 1e-7))) %*% B)) }
beta_many <- function(Y, dis, C) { Q <- qr(cbind(1, C)); rd <- qr.resid(Q, dis); RY <- qr.resid(Q, Y)
  b <- colSums(rd * RY) / sum(rd^2); res <- RY - outer(rd, b); df <- nrow(Y) - Q$rank - 1
  list(b = b, se = sqrt(colSums(res^2) / df / sum(rd^2))) }
draw_like <- function(dk, genes) { out <- character(length(genes))
  for (i in seq_along(genes)) { cand <- dk$bydec[[dk$dec[[genes[i]]]]]; cand <- cand[!cand %in% out]
    if (!length(cand)) cand <- dk$pool[!dk$pool %in% out]; out[i] <- cand[sample.int(length(cand), 1)] }
  out }
covset <- function(d, adj) { cv <- CELLS
  if (adj == "Cell + age") { cv <- c(cv, "Age_years"); if (length(unique(na.omit(d$Sex))) > 1) cv <- c(cv, "Sex") }
  cv }
LEV <- NULL; NULLB <- list(); SPEC <- NULL
for (k in ARMS) { dk <- D[[k]]
  for (adj in c("Cell", if (k %in% AGE_ARMS) "Cell + age")) {
    d <- S[[k]]; if (adj == "Cell + age") { d <- d[is.finite(d$Age_years), ]; if (length(unique(na.omit(d$Sex))) > 1) d <- d[!is.na(d$Sex), ] }
    rows <- match(d$Sample, S[[k]]$Sample); cv <- covset(d, adj)
    Cm <- model.matrix(reformulate(cv), data = d)[, -1, drop = FALSE]
    for (mn in c(names(GMOD), MITO_MOD)) { y <- d[[mn]]; if (sum(is.finite(y)) < 10) next
      dd <- d[is.finite(y), ]; dd$y <- z_safe(dd[[mn]]); fm <- lm(reformulate(c("Disease01", cv), "y"), data = dd)
      b <- coef(fm)[["Disease01"]]; se <- hc3(fm)[["Disease01"]]; df <- df.residual(fm)
      row <- data.frame(Arm = k, Adjustment = adj, Module = mn, N = nrow(dd), Beta = b, SE = se, P = 2 * pt(-abs(b / se), df),
                        Percentile = NA_real_, Percentile_PC5 = NA_real_)
      if (mn %in% names(GMOD) && length(dk$mods[[mn]]$W) && all(is.finite(y))) { m <- dk$mods[[mn]]
        YR <- sapply(seq_len(N_RAND), function(r) mod_score(dk$Z, m, draw_like(dk, m$W), if (!is.null(m$E)) draw_like(dk, m$E) else NULL))[rows, , drop = FALSE]
        YR <- apply(YR, 2, z_safe)
        br <- beta_many(cbind(z_safe(y)), d$Disease01, Cm); bn <- beta_many(YR, d$Disease01, Cm)
        C5 <- cbind(Cm, dk$PC[rows, , drop = FALSE]); br5 <- beta_many(cbind(z_safe(y)), d$Disease01, C5); bn5 <- beta_many(YR, d$Disease01, C5)
        row$Percentile <- 100 * mean(bn$b < br$b); row$Percentile_PC5 <- 100 * mean(bn5$b < br5$b)
        NULLB[[paste(k, adj, mn)]] <- list(b = bn$b, se = bn$se, b5 = bn5$b, se5 = bn5$se, rb = br$b, rse = br$se, rb5 = br5$b, rse5 = br5$se) }
      LEV <- rbind(LEV, row) } }
  message(k, " done") }
LEV$q_BH <- ave(LEV$P, LEV$Arm, LEV$Adjustment, FUN = function(p) p.adjust(p, "BH"))

# pooled ASD over the four arms (cell-adjusted): fixed IV, I2, DL random effects; null pooled per draw
POOL <- do.call(rbind, lapply(c(names(GMOD), MITO_MOD), function(mn) {
  r <- LEV[LEV$Adjustment == "Cell" & LEV$Module == mn, ]; if (nrow(r) < 2) return(NULL)
  w <- 1 / r$SE^2; bf <- sum(w * r$Beta) / sum(w); sf <- sqrt(1 / sum(w)); Q <- sum(w * (r$Beta - bf)^2); dfq <- nrow(r) - 1
  I2 <- max(0, (Q - dfq) / Q); tau2 <- max(0, (Q - dfq) / (sum(w) - sum(w^2) / sum(w)))
  wr <- 1 / (r$SE^2 + tau2); br <- sum(wr * r$Beta) / sum(wr); sr <- sqrt(1 / sum(wr))
  pc <- NA_real_; pc5 <- NA_real_
  nb <- lapply(r$Arm, function(k) NULLB[[paste(k, "Cell", mn)]])
  if (all(!vapply(nb, is.null, logical(1)))) {
    W <- sapply(nb, function(z) 1 / z$se^2); B <- sapply(nb, function(z) z$b); pooled_null <- rowSums(W * B) / rowSums(W)
    W5 <- sapply(nb, function(z) 1 / z$se5^2); B5 <- sapply(nb, function(z) z$b5); pooled_null5 <- rowSums(W5 * B5) / rowSums(W5)
    rw <- sapply(nb, function(z) 1 / z$rse^2); rb <- sapply(nb, function(z) z$rb); real <- sum(rw * rb) / sum(rw)
    rw5 <- sapply(nb, function(z) 1 / z$rse5^2); rb5 <- sapply(nb, function(z) z$rb5); real5 <- sum(rw5 * rb5) / sum(rw5)
    pc <- 100 * mean(pooled_null < real); pc5 <- 100 * mean(pooled_null5 < real5) }
  data.frame(Arm = "ASD_pooled", Adjustment = "Cell", Module = mn, N = sum(r$N), Beta = bf, SE = sf, P = 2 * pnorm(-abs(bf / sf)),
             Percentile = pc, Percentile_PC5 = pc5, q_BH = NA_real_, Beta_random_effects = br, P_random_effects = 2 * pnorm(-abs(br / sr)),
             I2 = I2, Arms_same_sign = sum(sign(r$Beta) == sign(bf))) }))
POOL$q_BH <- p.adjust(POOL$P, "BH")
ALL <- rbind(cbind(LEV, Beta_random_effects = NA, P_random_effects = NA, I2 = NA, Arms_same_sign = NA), POOL[, c(names(LEV), "Beta_random_effects", "P_random_effects", "I2", "Arms_same_sign")])
ALL$Beyond_random <- !is.na(ALL$Percentile) & (ALL$Percentile > 97.5 | ALL$Percentile < 2.5)

# H3K9 Turnover by frozen AIPA pole
msd <- function(v) { v <- v[is.finite(v)]; c(N = length(v), Mean = mean(v), SE = sd(v) / sqrt(length(v))) }
TB <- do.call(rbind, lapply(ARMS, function(k) { d <- S[[k]]; do.call(rbind, lapply(levels(d$Pole), function(p) do.call(rbind, lapply(c(0, 1), function(g)
  data.frame(Arm = k, Pole = p, Group = c("Control", "ASD")[g + 1], t(msd(d$H3K9_Turnover[d$Pole == p & d$Disease01 == g])))))))}))

message("\n==== Four-arm ASD pooled (cell-adjusted) ====")
print(POOL[, c("Module", "N", "Beta", "P", "q_BH", "Beta_random_effects", "I2", "Arms_same_sign", "Percentile", "Percentile_PC5")], row.names = FALSE, digits = 3)

# ---------------------------------------------------------------- figure (180 mm, as 28b)
INK <- "#0b0b0b"; INK2 <- "#52514e"; MUTED <- "#8a8984"; GRID <- "#e6e5e0"; BLUE <- "#2a78d6"; ORANGE <- "#eb6834"
BS <- 7
th <- theme_minimal(base_size = BS) + theme(panel.grid.minor = element_blank(),
  plot.title = element_text(face = "bold", colour = INK, size = BS + 1), plot.subtitle = element_text(colour = INK2, size = BS - 0.5),
  axis.text = element_text(colour = INK2, size = BS - 0.5), axis.title = element_text(colour = INK2, size = BS),
  strip.text = element_text(face = "bold", colour = INK2, size = BS - 0.5), legend.text = element_text(size = BS - 0.5),
  legend.title = element_text(size = BS - 0.5), legend.key.size = unit(3, "mm"), plot.margin = margin(2, 2, 2, 2))
COLS <- c("GPL570|Cell", "GPL570|Cell + age", "GPL6244|Cell", "GPL6244|Cell + age", "GSE42133|Cell", "GSE6575|Cell", "ASD_pooled|Cell")
COLLAB <- c("GSE18123\nGPL570", "GPL570\n+ age", "GSE18123\nGPL6244", "GPL6244\n+ age", "GSE42133", "GSE6575", "Pooled\n(4 arms)")
lv <- ALL; lv$Col <- paste(lv$Arm, lv$Adjustment, sep = "|"); lv <- lv[lv$Col %in% COLS & lv$Module %in% names(MLAB), ]
lv$ColL <- factor(COLLAB[match(lv$Col, COLS)], levels = COLLAB); lv$ModL <- factor(MLAB[lv$Module], levels = rev(MLAB))
lv$qq <- lv$q_BH
lv$lab <- paste0(sprintf("%+.2f", lv$Beta), ifelse(lv$qq < 0.05, "**", ifelse(lv$P < 0.05, "*", "")))
pA <- ggplot(lv, aes(ColL, ModL, fill = pmax(pmin(Beta, 1), -1))) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_tile(data = lv[lv$Beyond_random, ], colour = INK, linewidth = 0.7, fill = NA) +
  geom_text(aes(label = lab), size = 2.45, colour = INK) +
  geom_hline(yintercept = length(MITO_MOD) + 0.5, colour = INK2, linewidth = 0.3) +
  geom_vline(xintercept = c(2.5, 4.5, 6.5), colour = INK2, linewidth = 0.3) +
  scale_fill_gradient2(low = BLUE, mid = "white", high = ORANGE, midpoint = 0, limits = c(-1, 1), breaks = c(-1, 0, 1),
                       name = "ASD vs Control (SD)",
                       guide = guide_colourbar(title.position = "left", title.vjust = 0.9, barwidth = unit(35, "mm"), barheight = unit(2.2, "mm"))) +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL, title = "A  ASD-control differences in four ASD blood cohorts (cell-adjusted; + age where available)") +
  th + theme(panel.grid = element_blank(), legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"),
             axis.text.x = element_text(face = "bold", colour = INK, size = BS - 0.5))
SLAB <- c(H3K9_Turnover = "H3K9 Turnover", H3K9_Balance = "H3K9 Balance", HUSH = "HUSH", DNA_Turnover = "DNA Turnover")
RLAB <- c(GPL570 = "GSE18123 GPL570", GPL6244 = "GSE18123 GPL6244", GSE42133 = "GSE42133", GSE6575 = "GSE6575", ASD_pooled = "Pooled (4 arms)")
sp <- ALL[ALL$Adjustment == "Cell" & ALL$Module %in% names(SLAB), ]
sp <- rbind(data.frame(sp[, c("Arm", "Module")], Percentile = sp$Percentile, Adj = "Cell-adjusted"),
            data.frame(sp[, c("Arm", "Module")], Percentile = sp$Percentile_PC5, Adj = "Cell + PC1-5"))
sp$RowL <- factor(RLAB[sp$Arm], levels = rev(RLAB)); sp$ModL <- factor(SLAB[sp$Module], levels = SLAB)
sp$Adj <- factor(sp$Adj, levels = c("Cell-adjusted", "Cell + PC1-5"))
pB <- ggplot(sp, aes(Percentile, RowL, colour = Adj, shape = Adj)) +
  annotate("rect", xmin = 2.5, xmax = 97.5, ymin = -Inf, ymax = Inf, fill = "#eeede8") +
  geom_hline(yintercept = 1.5, colour = INK2, linewidth = 0.25) +
  geom_vline(xintercept = 50, colour = MUTED, linetype = "dashed", linewidth = 0.25) +
  geom_point(size = 1.6, position = position_dodge(width = 0.55)) + facet_wrap(~ ModL, nrow = 1) +
  scale_colour_manual(values = c(INK, "#7b5cd6"), name = NULL) + scale_shape_manual(values = c(16, 17), name = NULL) +
  scale_x_continuous(limits = c(0, 100), breaks = c(0, 50, 100)) +
  labs(x = "Percentile among random modules", y = NULL, title = "B  Is the ASD difference specific?",
       subtitle = "Grey = within the random range (2.5-97.5)") +
  th + theme(panel.grid.major.y = element_blank(), legend.position = "bottom", panel.spacing = unit(1.5, "mm"))
tb <- TB; tb$ArmL <- factor(RLAB[tb$Arm], levels = RLAB[ARMS]); tb$Pole <- factor(tb$Pole, levels = c("AIPA-", "AIPA+"))
tb$Group <- factor(tb$Group, levels = c("Control", "ASD")); dg <- position_dodge(width = 0.2)
pC <- ggplot(tb, aes(Pole, Mean, colour = Group, shape = Group, linetype = Group, group = Group)) +
  geom_hline(yintercept = 0, colour = GRID, linewidth = 0.3) +
  geom_errorbar(aes(ymin = Mean - SE, ymax = Mean + SE), width = 0.1, linetype = "solid", linewidth = 0.35, position = dg) +
  geom_line(linewidth = 0.5, position = dg) + geom_point(size = 1.4, position = dg) +
  facet_wrap(~ ArmL, ncol = 1, strip.position = "right") +
  scale_colour_manual(values = c(Control = MUTED, ASD = INK), name = NULL) +
  scale_shape_manual(values = c(Control = 1, ASD = 16), name = NULL) +
  scale_linetype_manual(values = c(Control = "22", ASD = "solid"), name = NULL) +
  scale_x_discrete(expand = expansion(add = 0.35)) +
  labs(x = "Frozen AIPA pole", y = "H3K9 Turnover (z), +/- SE", title = "C  By AIPA pole") +
  th + theme(panel.grid.major.x = element_blank(), panel.grid.major.y = element_line(colour = GRID, linewidth = 0.25),
             legend.position = "bottom", strip.text.y = element_text(angle = 0, hjust = 0), panel.spacing = unit(0.8, "mm"))
fig <- pA / (pB + pC + plot_layout(widths = c(3, 1.25))) + plot_layout(heights = c(1.25, 1))
ggsave(file.path(OUT, "Figure13_FourASD_Validation.pdf"), fig, width = 180, height = 215, units = "mm")
ggsave(file.path(OUT, "Figure13_FourASD_Validation.png"), fig, width = 180, height = 215, units = "mm", dpi = 600, bg = "white")
writexl::write_xlsx(list(A_levels = ALL, ASD_pooled = POOL, C_H3K9_by_pole = TB, Gene_coverage = COV,
  GSE42133_repeat_draws_removed = data.frame(Sample = DROP42, Title = m42$Title[match(DROP42, m42$Sample)])),
  file.path(OUT, "Figure13_FourASD_Validation_tables.xlsx"))
message("Wrote outputs to: ", OUT)
