################################################################################
## Companion to Supplementary_AIPA_H_by_CD4_pole.R   (v3.0 GEO-SOFT metadata patch)
## v3.7: GPL570 in S1 uses study names (A-0001-P1), workbook uses GSM -> bridged via workbook file name
##       or GEO title (GSM -> title -> S1 Sample_ID), exact match only; S1 ages (years) then used
## v3.6: GEO fallback switched on (only for values still missing after S1, e.g. GPL570 age);
##       GEO age read also from keys like "age (years)", "age at draw", months converted to years
## v3.4: single-sex cohorts (GPL570, all male): age read from S1 on its own (independent of Sex/Include),
##       model adjusts for age only; sex shown as label "all male"
## v3.3: S1 Include read as TRUE/Yes/1; fallback to other S1 age columns (months -> years); S1 Dataset
##       label matched by platform key if spelled differently; S1 overview before filtering
## v3.2: S1 matching also tries other S1 ID columns (GSM / title / CEL name) when Sample_ID
##       does not match; per-cohort S1 diagnostic (rows in S1, rows with age, matched rows)
## v2.5: GEO phenotype characteristics parsed, metadata source audit, robust matching
## v2.4: single-sex cohorts kept and labelled ('all male'); sex omitted from adjustment with a note, no Fisher p
## v2.3: broader age/sex detection (sample-ID column, column names, GEO 'characteristics' text, numeric sex codes),
##       GSM-based matching and a per-workbook report of what was found
## v2.1: all cohorts always shown (panels without age/sex marked 'not available'); p < 0.01 shown with 3 decimals
## v2: pole names as in the manuscript (TH1/Tfh/FOXP3+ Treg/Tr1-like pole; Th17/Th2 pole),
##     BH q-values for the age/sex tests, unclassified samples reported, larger and cleaner figures
##   Age and sex in the "AIPA-H by dominant CD4 pole" analysis
##
## Panels
##   A  Sex composition per cohort x pole x group  (Fisher p, disease vs control)
##   B  Age per cohort x pole x group              (Welch p, disease vs control)
##   C  AIPA-H vs age per cohort and pole, by group
##   D  Disease - control AIPA-H difference within each pole:
##      unadjusted vs adjusted for age + sex (on the same complete-case samples)
##
## Where age/sex come from (checked in this order, missing values filled stepwise):
##   1. any sheet of the Cofactor_Architecture workbook that has a "Sample" column
##      plus an age and/or sex/gender column
##   2. optional file Sample_Age_Sex_metadata.csv in data_dir
##      (columns: Cohort, Sample, Age, Sex; Cohort labels as in the table below)
##   3. text-only GEO GSM sample metadata (set fetch_geo <- TRUE); matched on
##      exact GSM accession; NEVER by row order or ambiguous GEO titles
## Anything still missing stays NA and is reported in the Coverage sheet.
## Pole rule is identical to the main script.
################################################################################

suppressPackageStartupMessages({
  library(readxl); library(dplyr); library(tidyr); library(ggplot2)
  library(writexl); library(readr)
})

## 1. Settings ------------------------------------------------------------------
data_dir  <- path.expand("~/Desktop/TAO/Cofactors/AIPA_FIles")
setwd(data_dir)
out_dir   <- "Supplementary_AIPA_H_by_CD4_pole_AgeSex_v3_7_S1"
dir.create(out_dir, showWarnings = FALSE)
meta_csv  <- file.path(data_dir, "Sample_Age_Sex_metadata.csv")
fetch_geo <- TRUE           # v3.6: ON - fills ONLY ages/sexes still missing after S1 (e.g. ASD GPL570) from GEO GSM records
# If internet access or GEOquery is unavailable, existing workbook/CSV metadata
# are still used. Missing sex remains NA; never infer it from cohort labels.
# Optional explicit mapping for a documented numerical coding (per cohort):
SEX_CODES <- c()            # example ONLY after verification: c("1"="Male", "2"="Female")

cohorts <- tibble::tribble(
  ~pattern,      ~Cohort,                ~GSE,
  "GPL570",      "ASD GPL570",           "GSE18123",
  "GPL6244",     "ASD GPL6244",          "GSE18123",
  "GSE185263",   "Sepsis",               "GSE185263",
  "GSE141631",   "Allergy",              "GSE141631",
  "GSE65391",    "SLE",                  "GSE65391",
  "GSE140829",   "Dementia (MCI + AD)",  "GSE140829",
  "GSE3365",     "Crohn",                "GSE3365"
)
z_cols    <- c("TH1_z", "TH2_z", "TH17_z", "Tfh_z", "FOXP3_Treg_z", "Tr1_like_z")
reg_pole  <- c("TH1_z", "Tfh_z", "FOXP3_Treg_z", "Tr1_like_z")    # TH1/Tfh/FOXP3+ Treg/Tr1-like pole
pole_lv   <- c("TH1/Tfh/FOXP3+ Treg/Tr1-like pole", "Th17/Th2 pole")
# display labels (superscript plus, line break for narrow panels)
pole_lab  <- setNames(c(paste0("TH1/Tfh/FOXP3", intToUtf8(0x207A), " Treg/\nTr1-like pole"), "Th17/Th2 pole"), pole_lv)
small_n  <- 10
# Age unit per cohort, shown under the cohort name in the age panels. Fill in after checking GEO
# (e.g. "years" or "months"); NA = not shown.
AGE_UNIT <- c(`ASD GPL570` = "years", `ASD GPL6244` = "years", Sepsis = "years", Allergy = "years", SLE = "years",
              `Dementia (MCI + AD)` = "years", Crohn = "years")

files <- list.files(data_dir, pattern = "Cofactor_Architecture_.*\\.xlsx$", full.names = TRUE)

## 2. Age / sex helpers ---------------------------------------------------------
# Normalize only labels whose encoding is established by the metadata source.
harm_age <- function(x) suppressWarnings(readr::parse_number(as.character(x)))
harm_sex <- function(x) {
  x <- tolower(trimws(as.character(x)))
  x <- sub("^(sex|gender|geschlecht)[[:space:]_]*:[[:space:]]*", "", x)
  if (length(SEX_CODES)) {
    m <- match(x, names(SEX_CODES))
    x[!is.na(m)] <- tolower(unname(SEX_CODES[m[!is.na(m)]]))
  }
  dplyr::case_when(
    grepl("^(female|woman|women|girl|weiblich|f|w)$", x) ~ "Female",
    grepl("^(male|man|men|boy|maennlich|männlich|m)$", x) ~ "Male",
    TRUE ~ NA_character_)
}
gsm_of <- function(x) {
  x <- trimws(as.character(x))
  m <- regexpr("GSM[0-9]+", x, ignore.case=TRUE)
  found <- m > 0
  if(any(found)) x[found] <- toupper(regmatches(x, m))
  x
}
age_excl <- "stage|image|page|percent|average|group|categ|cat$|bin|class|lineage|damage|passage|dosage|leakage|usage|onset_group"
pick_age <- function(nm) {
  a <- nm[grepl("(^|[_.: -])(age|alter)([_.: -]|$)", nm, ignore.case=TRUE) &
            !grepl(age_excl, nm, ignore.case=TRUE)]
  a[order(!grepl("^age($|[_.: -])",a,ignore.case=TRUE))]
}
pick_sex <- function(nm) nm[grepl("(^|[_.: -])(sex|gender|geschlecht)([_.: -]|$)", nm, ignore.case=TRUE)]
pick_sample <- function(d) {
  nm <- names(d)
  k <- nm[grepl("^(sample|sample[_ .]?id|gsm|geo[_ .]?accession|sample[_ .]?name)$", nm, ignore.case=TRUE)]
  if(length(k)) return(k[1])
  for(v in nm) {
    xx <- as.character(d[[v]])
    if(length(xx) && mean(grepl("GSM[0-9]+",xx,ignore.case=TRUE),na.rm=TRUE)>.5)
      return(v)
  }
  NA_character_
}
# GEO phenotype fields frequently use generic headers such as
# "characteristics_ch1", "characteristics_ch1.1", etc.
# Extract age/sex from actual 'age: ...', 'gender: ...', 'sex: ...' values.
from_char <- function(d, key) {
  out <- rep(NA_character_,nrow(d))
  fields <- names(d)[grepl("characteristics|description|comment", names(d),ignore.case=TRUE)]
  if(!length(fields)) fields <- names(d)
  for(v in fields) {
    xx <- as.character(d[[v]])
    # Some Excel cells contain multiple key-value declarations separated by ';'.
    for(i in which(is.na(out) & !is.na(xx))) {
      parts <- unlist(strsplit(xx[i],"[;|\\n]",perl=TRUE))
      hits <- parts[grepl(paste0("^\\s*(",key,")\\s*:"),parts,ignore.case=TRUE,perl=TRUE)]
      if(length(hits)) out[i] <- trimws(sub("^[^:]*:\\s*","",hits[1],perl=TRUE))
    }
  }
  out
}
empty_meta <- function() tibble::tibble(Sample=character(),Age=numeric(),Sex=character())
# Reconcile all workbook sheets, rather than retaining only the first sheet
# containing a recognised column. A data source is used only when keyed to Sample.
meta_from_workbook <- function(f) {
  res <- empty_meta()
  for(sh in readxl::excel_sheets(f)) {
    d <- tryCatch(suppressMessages(readxl::read_excel(f,sh,guess_max=5000)),error=function(e)NULL)
    if(is.null(d)||!nrow(d)) next
    sc <- pick_sample(d); if(is.na(sc)) next
    ids <- gsm_of(d[[sc]])
    a <- pick_age(names(d)); b <- pick_sex(names(d))
    a_val <- if(length(a)) harm_age(d[[a[1]]]) else harm_age(from_char(d,"age|age in years|age in months|alter"))
    s_val <- if(length(b)) harm_sex(d[[b[1]]]) else harm_sex(from_char(d,"sex|gender|geschlecht"))
    # Fall back to characteristics text if direct-named fields are unavailable/invalid.
    if(all(is.na(a_val))) a_val <- harm_age(from_char(d,"age|age in years|age in months|alter"))
    if(all(is.na(s_val))) s_val <- harm_sex(from_char(d,"sex|gender|geschlecht"))
    relevant <- which((!is.na(a_val)|!is.na(s_val)) & !is.na(ids) & nzchar(ids))
    if(!length(relevant)) next
    candidate <- tibble::tibble(Sample=ids[relevant],Age=a_val[relevant],Sex=s_val[relevant]) |>
      dplyr::distinct(Sample,.keep_all=TRUE)
    if(!nrow(res)) res <- candidate else {
      jj <- match(candidate$Sample,res$Sample)
      new <- is.na(jj)
      if(any(new)) res <- dplyr::bind_rows(res,candidate[new,,drop=FALSE])
      jj <- match(candidate$Sample,res$Sample)
      fill_a <- !is.na(jj) & is.na(res$Age[jj]) & !is.na(candidate$Age)
      fill_s <- !is.na(jj) & is.na(res$Sex[jj]) & !is.na(candidate$Sex)
      if(any(fill_a))res$Age[jj[fill_a]] <- candidate$Age[fill_a]
      if(any(fill_s))res$Sex[jj[fill_s]] <- candidate$Sex[fill_s]
    }
    message("  ",basename(f)," sheet ",sh,": age ",sum(!is.na(candidate$Age)),
            ", sex ",sum(!is.na(candidate$Sex)))
  }
  if(!nrow(res)) message("  ",basename(f),": no keyed age/sex found")
  res
}

# GEO sample-level metadata are downloaded as small text-only SOFT records.
# Never download GSE matrix expression data just to obtain sex/age.
# Query ONLY GEO sample metadata (not the 70+MB expression matrices).
# NCBI documents: acc.cgi?acc=GSM...&targ=self&view=brief&form=text.
# Cached sample SOFT records allow reliable reruns and manual auditing.
# A genuinely absent age/sex field remains NA, never inferred from sample order.
GEO_CACHE <- file.path(out_dir, "GEO_SOFT_metadata_cache")
dir.create(GEO_CACHE, recursive=TRUE, showWarnings=FALSE)
geo_soft_one <- function(gsm) {
  if (!grepl("^GSM[0-9]+$", gsm)) return(NULL)
  cache <- file.path(GEO_CACHE, paste0(gsm, ".txt"))
  if (!file.exists(cache)) {
    url <- sprintf("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=%s&targ=self&view=brief&form=text", gsm)
    if (!requireNamespace("curl", quietly=TRUE)) {
      warning("Install 'curl' to retrieve GEO sample metadata: install.packages('curl')")
      return(NULL)
    }
    raw <- tryCatch(curl::curl_fetch_memory(url, handle=curl::new_handle(timeout=18L)),
                    error=function(e) NULL)
    if (is.null(raw) || raw$status_code != 200L || !length(raw$content)) {
      warning("Could not fetch GEO metadata for ", gsm, " (network or GEO server); leaving missing")
      return(NULL)
    }
    txt <- rawToChar(raw$content)
    if (!grepl("!Sample_|\\^SAMPLE", txt, perl=TRUE)) {
      warning("No GEO sample record in response for ", gsm)
      return(NULL)
    }
    writeLines(txt, cache, useBytes=TRUE)
    Sys.sleep(0.38) # Respect NCBI's approximately 3 requests per second without API key
  }
  lines <- tryCatch(readLines(cache, warn=FALSE, encoding="UTF-8"),error=function(e) character())
  if (!length(lines)) return(NULL)
  title <- sub("^!Sample_title =\\s*", "", grep("^!Sample_title\\s*=", lines, value=TRUE))
  chars <- grep("^!Sample_characteristics_ch[0-9]+\\s*=",lines,value=TRUE)
  # Some records present details in description or source instead.
  detail <- grep("^!Sample_(characteristics_ch[0-9]+|description|source_name_ch[0-9]+)\\s*=",lines,value=TRUE)
  values <- trimws(sub("^[^=]*=\\s*", "", detail))
  extract <- function(keys) {
    vals <- unlist(strsplit(values, "[;|\\n]", perl=TRUE), use.names=FALSE)
    for(v in vals) {
      m <- regexec(paste0("(?:^|[[:space:]])(?:",keys,")\\s*[:=]\\s*(.+)$"),v,
                   ignore.case=TRUE,perl=TRUE)
      g <- regmatches(v,m)[[1]]
      if(length(g)>1) return(trimws(g[2]))
    }
    NA_character_
  }
  sx <- harm_sex(extract("sex|gender|geschlecht"))
  ## v3.6: age key may carry a unit or qualifier, e.g. "age (years): 6.2", "age at draw: 6",
  ## "age_months: 74". Key must START with "age" (so "stage" is not read); age groups are skipped.
  ## Values in months (key or value mentions month) are converted to years.
  age_from <- function() {
    vals <- unlist(strsplit(values, "[;|\\n]", perl=TRUE), use.names=FALSE)
    for(v in vals) {
      g <- regmatches(v, regexec("(?:^|\\s)((?:age|alter)[^:=]{0,30}?)\\s*[:=]\\s*(.+)$", v,
                                 ignore.case=TRUE, perl=TRUE))[[1]]
      if(length(g) < 3 || grepl("group|categ|class|range|onset", g[2], ignore.case=TRUE)) next
      a <- harm_age(g[3]); if(is.na(a)) next
      if(grepl("month|\\bmo\\b|\\(m\\)", paste(g[2], g[3]), ignore.case=TRUE)) a <- a / 12
      return(a)
    }
    NA_real_
  }
  ag <- age_from()
  # Explicit gender field sometimes uses !Sample_description = Female without key
  # We intentionally DO NOT infer gender from titles beginning M-/F-.
  data.frame(Sample=gsm,Title=if(length(title))title[1] else NA_character_,
             Age=ag,Sex=sx,
             N_characteristics=length(chars),
             stringsAsFactors=FALSE)
}
# Fetch only GSMs actually present in the v5 workbook. Fetching the GSE series
# matrix for these large cohorts caused the user's HTTP 404 / partial download.
geo_cache <- new.env(parent=emptyenv())
get_geo <- function(gse, samples) {
  gsms <- unique(gsm_of(samples))
  gsms <- gsms[grepl("^GSM[0-9]+$",gsms)]
  if (!length(gsms)) {
    warning("No GSM accession IDs found for ",gse,
            ". GEO sample metadata cannot be matched; inspect workbook Sample values.")
    return(NULL)
  }
  key <- paste(gse,paste(sort(gsms),collapse=","),sep="_")
  if (exists(key,envir=geo_cache,inherits=FALSE))
    return(get(key,envir=geo_cache,inherits=FALSE))
  message("GEO sample metadata: ",gse,"; ",length(gsms)," requested GSM records")
  rec <- lapply(seq_along(gsms),function(i) {
    if(i %% 25L == 1L) message("  GSM ",i,"/",length(gsms))
    geo_soft_one(gsms[i])
  })
  rec <- Filter(Negate(is.null),rec)
  if (!length(rec)) {
    warning("GEO access unavailable or no valid GSM metadata for ",gse)
    return(NULL)
  }
  d <- dplyr::bind_rows(rec) |>
       dplyr::distinct(Sample,.keep_all=TRUE)
  readr::write_csv(d,file.path(out_dir,paste0("GEO_Metadata_Audit_",gse,".csv")),na="")
  message("  Found sex for ",sum(!is.na(d$Sex)),"/",nrow(d),
          " and age for ",sum(!is.na(d$Age)),"/",nrow(d)," downloaded GSM records")
  assign(key,d,envir=geo_cache)
  d
}
match_geo <- function(samples,geo) {
  if (is.null(geo) || !nrow(geo)) return(NULL)
  key <- gsm_of(samples)
  k <- match(key,geo$Sample)
  message("  GEO GSM matched ",sum(!is.na(k)),"/",length(samples),
          "; sex ",sum(!is.na(geo$Sex[k])),"; age ",sum(!is.na(geo$Age[k])))
  tibble::tibble(Sample=samples,Age=geo$Age[k],Sex=geo$Sex[k])
}

fill_meta <- function(d,m) {
  if(is.null(m)||!nrow(m))return(d)
  m <- m |>
    dplyr::mutate(Sample=gsm_of(Sample)) |>
    dplyr::filter(!is.na(Sample),nzchar(Sample)) |>
    dplyr::distinct(Sample,.keep_all=TRUE) |>
    dplyr::select(Sample,Age_new=Age,Sex_new=Sex)
  d |>
    dplyr::left_join(m,by="Sample") |>
    dplyr::mutate(Age=dplyr::coalesce(Age,as.numeric(Age_new)),
                  Sex=dplyr::coalesce(Sex,as.character(Sex_new))) |>
    dplyr::select(-Age_new,-Sex_new)
}

ext_meta <- if (file.exists(meta_csv)) {
  read_csv(meta_csv, show_col_types = FALSE) %>%
    transmute(Cohort, Sample = as.character(Sample), Age = harm_age(Age), Sex = harm_sex(Sex))
} else NULL


## SOURCE OF TRUTH: Supplementary Table S1 / Harmonized_Metadata ------------
## Reads sample-level phenotype values from an EXTERNAL workbook.
## No participant records are embedded in this R script.
s1_candidates <- list.files(data_dir,
  pattern = "^Supplementary[ _]Table[ _]S1.*\\.xlsx$",
  full.names = TRUE, ignore.case = TRUE)
if (!length(s1_candidates)) stop(
  "Cannot find 'Supplementary Table S1.xlsx' in: ", data_dir,
  "\nCopy the original workbook into this directory. Do not use cohort-level counts to assign sex.")
if (length(s1_candidates) > 1L) {
  preferred <- s1_candidates[grepl("^Supplementary Table S1\\.xlsx$",
                                  basename(s1_candidates), ignore.case = TRUE)]
  if (length(preferred) == 1L) s1_candidates <- preferred else
    stop("Multiple Supplementary Table S1 candidates. Keep only one or rename the intended workbook: ",
         paste(basename(s1_candidates), collapse = ", "))
}
s1_file <- s1_candidates[1]
if (!("Harmonized_Metadata" %in% readxl::excel_sheets(s1_file)))
  stop("Supplementary Table S1 is missing sheet 'Harmonized_Metadata'.")
s1_raw <- readxl::read_excel(s1_file, sheet = "Harmonized_Metadata",
                            guess_max = 10000)
required_s1 <- c("Dataset", "Sample_ID", "Age", "Sex", "Include")
if (!all(required_s1 %in% names(s1_raw)))
  stop("Missing S1 columns: ",
       paste(setdiff(required_s1, names(s1_raw)), collapse = ", "))
s1_map <- c(`ASD GPL570` = "ASD_GPL570",
            `ASD GPL6244` = "ASD_GPL6244",
            Sepsis = "Sepsis", Allergy = "Allergy_INMA",
            SLE = "Pediatric_SLE",
            `Dementia (MCI + AD)` = "Dementia", Crohn = "Crohn")

## v3.3: tolerant reading of S1 -------------------------------------------------
## (a) Include may be logical TRUE or text ("TRUE", "Yes", "1", "included")
inc_ok <- function(x) if (is.logical(x)) x %in% TRUE else
  tolower(trimws(as.character(x))) %in% c("true", "t", "yes", "y", "1", "include", "included")
## (b) if 'Age' is empty for a row, use another age column of S1 when one exists
##     (e.g. Age_years, Age_at_sampling, Age_months). Columns named in months are /12.
alt_age_cols <- setdiff(pick_age(names(s1_raw)), "Age")
s1_raw$Age_s1 <- harm_age(s1_raw$Age)
s1_raw$Age_source <- ifelse(is.na(s1_raw$Age_s1), NA_character_, "Age")
for (v in alt_age_cols) {
  val <- harm_age(s1_raw[[v]])
  if (grepl("month|mon$|_mo$", v, ignore.case = TRUE)) val <- val / 12
  fill <- is.na(s1_raw$Age_s1) & !is.na(val)
  s1_raw$Age_s1[fill] <- val[fill]; s1_raw$Age_source[fill] <- v
}
if (length(alt_age_cols)) message("S1 alternative age columns checked: ", paste(alt_age_cols, collapse = ", "))
## (c) overview BEFORE filtering: shows directly whether GPL570 rows exist, are excluded, or lack age
s1_overview <- s1_raw |>
  dplyr::mutate(Include_ok = inc_ok(Include)) |>
  dplyr::group_by(Dataset, Include = as.character(Include), Include_ok) |>
  dplyr::summarise(Rows = dplyr::n(), Rows_with_age = sum(!is.na(Age_s1)),
                   Age_raw_example = paste(head(unique(na.omit(as.character(Age))), 3), collapse = " | "),
                   Age_source = paste(unique(na.omit(Age_source)), collapse = ", "),
                   Sample_ID_example = as.character(Sample_ID[1]), .groups = "drop")
message("S1 overview (all rows, before Include filter):"); print(s1_overview, n = 50)

s1_all <- s1_raw     # v3.4: unfiltered copy, used for the single-sex age fallback below
s1_raw <- s1_raw |>
  dplyr::filter(inc_ok(Include)) |>
  dplyr::mutate(SampleKey = toupper(trimws(as.character(Sample_ID))),
                Sex_s1 = harm_sex(Sex))
if (anyDuplicated(paste(s1_raw$Dataset, s1_raw$SampleKey, sep = "|")))
  stop("Duplicate Dataset + Sample_ID values in included S1 records; investigate before joining.")

s1_match_audit <- list()
s1_diag <- list()
# normalised ID: upper case, no file extension (.CEL/.CEL.GZ/.TXT), no leading "X" added by R,
# only letters and digits. Used ONLY to compare identifiers, never sample order.
norm_id <- function(x) {
  x <- toupper(trimws(as.character(x)))
  x <- sub("(\\.CEL)?(\\.GZ)?$", "", x); x <- sub("\\.TXT$", "", x)
  x <- sub("^X(?=[0-9])", "", x, perl = TRUE)
  gsub("[^A-Z0-9]", "", x)
}
attach_s1 <- function(d, label) {
  dataset <- unname(s1_map[[label]])
  meta <- s1_raw[s1_raw$Dataset == dataset,, drop = FALSE]
  ## (d) Dataset label written differently in S1 (e.g. "GSE18123_GPL570", "ASD GPL570"):
  ##     accept a single S1 Dataset value that contains the platform / GSE key of this cohort
  if (!nrow(meta)) {
    k  <- regmatches(label, regexpr("GPL[0-9]+", label))
    if (!length(k)) k <- cohorts$GSE[cohorts$Cohort == label]
    dv <- unique(s1_raw$Dataset[grepl(k, s1_raw$Dataset, ignore.case = TRUE)])
    if (length(dv) == 1) {
      message("  S1 Dataset '", dataset, "' not found; using '", dv, "' (contains ", k, ")")
      dataset <- dv; meta <- s1_raw[s1_raw$Dataset == dv,, drop = FALSE]
    } else if (length(dv) > 1) warning(label, ": several S1 Dataset values contain ", k, ": ", paste(dv, collapse = ", "))
  }
  key <- toupper(trimws(as.character(d$Sample)))
  idx <- match(key, meta$SampleKey)
  id_col <- "Sample_ID"
  ## If Sample_ID does not match well, look for another S1 column whose values are the same
  ## identifiers as in the workbook (e.g. a GSM column, GEO title or CEL file name).
  ## The column with the most exact (normalised) matches is used, and it is reported.
  if (nrow(meta) && sum(!is.na(idx)) < .95 * nrow(d)) {
    cand <- setdiff(names(meta), c("Dataset", "Age", "Sex", "Include", "SampleKey", "Age_s1", "Sex_s1", "Age_source"))
    hits <- vapply(cand, function(v) sum(!is.na(match(norm_id(d$Sample), norm_id(meta[[v]])))), numeric(1))
    if (length(hits) && max(hits) > sum(!is.na(idx))) {
      id_col <- names(which.max(hits))
      idx <- match(norm_id(d$Sample), norm_id(meta[[id_col]]))
      if (anyDuplicated(na.omit(norm_id(meta[[id_col]])[idx])))
        stop(label, ": S1 column '", id_col, "' gives duplicate matches; check identifiers.")
    }
  }
  ## v3.7: S1 uses study sample names for GPL570 (e.g. "A-0001-P1"), the workbook uses GSM.
  ## Bridge 1: the original workbook sample name (before GSM extraction) may contain the
  ##           study name, e.g. "GSM447xxx_A-0001-P1.CEL" -> exact token match.
  ## Bridge 2: the GEO record of each GSM carries the study name as its title ->
  ##           GSM -> GEO title -> S1 Sample_ID (exact, normalised). Never by row order.
  s1_key <- norm_id(meta$Sample_ID)
  if (nrow(meta) && sum(!is.na(idx)) < .95 * nrow(d) && "Sample_raw" %in% names(d)) {
    tok <- lapply(strsplit(toupper(as.character(d$Sample_raw)), "[_ ]|\\.CEL|\\.GZ"), norm_id)
    i2 <- vapply(tok, function(t) { m <- unique(na.omit(match(t, s1_key))); if (length(m) == 1) m else NA_integer_ }, integer(1))
    use <- is.na(idx) & !is.na(i2)
    if (any(use)) { idx[use] <- i2[use]; id_col <- "Sample_ID via workbook file name"
      message("  S1 bridge 1 (workbook name): +", sum(use), " samples") }
  }
  if (nrow(meta) && sum(!is.na(idx)) < .95 * nrow(d) && any(grepl("^GSM[0-9]+$", d$Sample))) {
    gse <- cohorts$GSE[cohorts$Cohort == label]
    geo <- get_geo(gse, d$Sample[is.na(idx)])           # cached text records, GSM -> title
    if (!is.null(geo) && nrow(geo)) {
      ttl <- geo$Title[match(d$Sample, geo$Sample)]
      i3  <- match(norm_id(ttl), s1_key)
      ## title may carry extra words ("A-0001-P1 blood"): accept a unique S1 ID contained in it
      miss <- is.na(i3) & !is.na(ttl)
      if (any(miss)) i3[miss] <- vapply(norm_id(ttl[miss]), function(t) {
        m <- which(vapply(s1_key, function(s) nzchar(s) && grepl(s, t, fixed = TRUE), logical(1)))
        if (length(m) == 1) m else NA_integer_ }, integer(1))
      use <- is.na(idx) & !is.na(i3)
      if (any(use)) { idx[use] <- i3[use]; id_col <- "Sample_ID via GEO title (GSM -> title)"
        message("  S1 bridge 2 (GEO title): +", sum(use), " samples; e.g. ",
                d$Sample[which(use)[1]], " -> '", ttl[which(use)[1]], "'") }
      else message("  S1 bridge 2: GEO titles do not match S1 IDs (e.g. GEO '", ttl[1],
                   "' vs S1 '", meta$Sample_ID[1], "')")
    }
  }
  if (anyDuplicated(na.omit(idx))) stop(label, ": one S1 record matched to several samples; check IDs.")
  s1_diag[[label]] <<- data.frame(Cohort = label, S1_Dataset = dataset,
    S1_rows = nrow(meta), S1_rows_with_age = sum(!is.na(meta$Age_s1)),
    S1_rows_with_sex = sum(!is.na(meta$Sex_s1)), Workbook_samples = nrow(d),
    Matched = sum(!is.na(idx)), Matched_with_age = sum(!is.na(meta$Age_s1[idx])),
    S1_ID_column_used = id_col,
    Example_workbook_ID = as.character(d$Sample[1]),
    Example_S1_ID = if (nrow(meta)) as.character(meta$Sample_ID[1]) else NA_character_)
  message("  S1 diagnostic: ", nrow(meta), " S1 rows for '", dataset, "' (", sum(!is.na(meta$Age_s1)),
          " with age); matched ", sum(!is.na(idx)), "/", nrow(d), " via '", id_col, "'")
  ## Source metadata is matched by exact sample ID, never by row order.
  age <- meta$Age_s1[idx]; sex <- meta$Sex_s1[idx]
  mismatch_age <- !is.na(d$Age) & !is.na(age) & abs(d$Age - age) > 1.0
  mismatch_sex <- !is.na(d$Sex) & !is.na(sex) & d$Sex != sex
  if (any(mismatch_sex)) stop(label, ": conflicting sex records between S1 and earlier metadata.")
  if (any(mismatch_age))
    message(label, ": replacing ", sum(mismatch_age),
            " previously read ages with S1 ages in YEARS (check source units).")
  ## S1 provides normalized age in years; it takes priority over any old
  ## workbook ages that may still be recorded in months.
  d$Age[!is.na(age)] <- age[!is.na(age)]
  d$Sex[!is.na(sex)] <- sex[!is.na(sex)]
  s1_match_audit[[label]] <<- data.frame(
    Cohort = label, Sample = as.character(d$Sample),
    Matched_S1 = !is.na(idx), Age_from_S1_years = age,
    Sex_from_S1 = sex, stringsAsFactors = FALSE)
  message("  S1 exact ID matches ", sum(!is.na(idx)), "/", nrow(d),
          "; age ", sum(!is.na(d$Age)), "/", nrow(d),
          "; sex ", sum(!is.na(d$Sex)), "/", nrow(d))
  if (sum(!is.na(idx)) < .95*nrow(d))
    warning(label, ": fewer than 95% S1 matches. Inspect S1_Exact_ID_Match_Audit.csv.")
  d
}

## 3. Read, attach age/sex, assign poles ---------------------------------------
read_cohort <- function(pattern, label, gse) {
  f <- files[grepl(pattern, basename(files))]
  if (length(f) != 1) stop("Expected exactly one workbook for ", label, ", found ", length(f))
  message(label)
  sc <- read_excel(f, "Sample_Cofactor_Scores") %>% select(Sample, all_of(z_cols)) %>% mutate(Sample = as.character(Sample))
  cs <- read_excel(f, "Compartment_Scores")     %>% select(Sample, Group2, AIPA_H) %>% mutate(Sample = as.character(Sample))
  d  <- inner_join(sc, cs, by = "Sample") %>% mutate(Sample_raw = Sample, Sample = gsm_of(Sample), Age = NA_real_, Sex = NA_character_)
  d  <- fill_meta(d, meta_from_workbook(f))
  if (!is.null(ext_meta)) d <- fill_meta(d, ext_meta %>% filter(Cohort == label) %>% select(Sample, Age, Sex))
  d <- attach_s1(d, label)
  if (fetch_geo && (anyNA(d$Age) || anyNA(d$Sex))) {
    # Request only the GSM records for rows actually missing metadata.
    need <- is.na(d$Age) | is.na(d$Sex)
    gg <- get_geo(gse, d$Sample[need])
    if (!is.null(gg)) d <- fill_meta(d, match_geo(d$Sample, gg))
  }
  # Study-level documentation: the initial GSE18123 GPL570 cohort was male-only
  # (Kong et al.; GEO GSE18123).
  # This applies ONLY to GPL570 and is provenance-labeled, not derived from sample order.
  if(identical(label,"ASD GPL570")) {
    if(any(!is.na(d$Sex) & d$Sex!="Male"))
      stop("GPL570 sex conflicts with documented male-only cohort. Investigate sample IDs.")
    d$Sex[is.na(d$Sex)] <- "Male"
    message("  GPL570 sex: male-only by original study design; do not run sex adjustment")
  }
  ## v3.4: single-sex cohorts (e.g. GPL570, all male) -------------------------------
  ## Sex has no variation, so it is only used as a label; AGE is taken on its own.
  ## Age is read from S1 independently of the Sex and Include columns, matched by
  ## sample identifier (any S1 ID column, normalised), never by row order.
  if (n_distinct(na.omit(d$Sex)) <= 1 && anyNA(d$Age)) {
    k  <- regmatches(label, regexpr("GPL[0-9]+", label))
    if (!length(k)) k <- unname(s1_map[[label]])
    sub_all <- s1_all[grepl(k, s1_all$Dataset, ignore.case = TRUE) |
                      s1_all$Dataset == unname(s1_map[[label]]),, drop = FALSE]
    sub_all <- sub_all[!is.na(sub_all$Age_s1),, drop = FALSE]
    if (nrow(sub_all)) {
      id_cols <- setdiff(names(sub_all), c("Dataset", "Age", "Sex", "Include", "Age_s1", "Age_source"))
      hits <- vapply(id_cols, function(v) sum(!is.na(match(norm_id(d$Sample), norm_id(sub_all[[v]])))), numeric(1))
      if (length(hits) && max(hits) > 0) {
        v   <- names(which.max(hits))
        idx <- match(norm_id(d$Sample), norm_id(sub_all[[v]]))
        fill <- is.na(d$Age) & !is.na(idx)
        d$Age[fill] <- sub_all$Age_s1[idx[fill]]
        message("  single-sex cohort: age taken from S1 for ", sum(fill), "/", nrow(d),
                " samples (S1 column '", v, "', ignoring Sex/Include); model will adjust for age only")
      } else message("  single-sex cohort: S1 has ", nrow(sub_all), " rows with age for '", k,
                     "' but no sample ID matches the workbook (e.g. workbook '", d$Sample[1],
                     "' vs S1 '", sub_all$Sample_ID[1], "')")
    } else message("  single-sex cohort: S1 contains no age values for '", k, "'")
  }
  message("    matched: age ",sum(!is.na(d$Age)),"/",nrow(d),
          ", sex ",sum(!is.na(d$Sex)),"/",nrow(d))
  z <- as.matrix(d[, z_cols])
  best_val <- apply(z, 1, max, na.rm = TRUE)
  best_col <- z_cols[apply(z, 1, which.max)]
  d %>% mutate(Cohort = label,
               Group  = ifelse(Group2 == "Control", "Control", "Disease"),
               Pole   = case_when(best_val <= 0          ~ NA_character_,
                                  best_col %in% reg_pole ~ pole_lv[1],
                                  TRUE                   ~ pole_lv[2])) %>%
    select(Cohort, Sample, Group, Pole, AIPA_H, Age, Sex)
}
dat <- bind_rows(Map(read_cohort, cohorts$pattern, cohorts$Cohort, cohorts$GSE)) %>%
  mutate(Cohort = factor(Cohort, levels = cohorts$Cohort),
         Group  = factor(Group, levels = c("Control", "Disease")),
         Pole   = factor(Pole, levels = pole_lv))
classified <- dat %>% filter(!is.na(Pole), !is.na(AIPA_H))

## 4. Coverage -------------------------------------------------------------------
safe <- function(f, x) if (all(is.na(x))) NA_real_ else f(x, na.rm = TRUE)
coverage <- dat %>% group_by(Cohort, Group) %>%
  summarise(n = n(), n_unclassified_pole = sum(is.na(Pole)), n_with_age = sum(!is.na(Age)), n_with_sex = sum(!is.na(Sex)),
            Age_median = safe(median, Age), Age_min = safe(min, Age), Age_max = safe(max, Age),
            n_female = sum(Sex == "Female", na.rm = TRUE), n_male = sum(Sex == "Male", na.rm = TRUE),
            .groups = "drop")
print(coverage, n = 20)
all_coh <- levels(dat$Cohort)
no_age <- setdiff(all_coh, as.character(unique(dat$Cohort[!is.na(dat$Age)])))
no_sex <- setdiff(all_coh, as.character(unique(dat$Cohort[!is.na(dat$Sex)])))
if (length(no_age)) message("No age found for: ", paste(no_age, collapse = ", "), " (panel kept, marked 'not available')")
if (length(no_sex)) message("No sex found for: ", paste(no_sex, collapse = ", "), " (panel kept, marked 'not available')")
# placeholder labels so that every cohort keeps its panel
# no axis ticks in placeholder panels (their range is artificial)
brk_real <- function(l) if (diff(range(l)) < 1) numeric(0) else scales::extended_breaks()(l)
na_tab <- function(miss, what, poles = FALSE) {
  if (!length(miss)) return(NULL)
  d <- tibble(Cohort = factor(miss, levels = all_coh), lab = paste0(what, "\nnot available"))
  if (poles) d <- tidyr::crossing(d, Pole = factor(pole_lv, levels = pole_lv))
  d
}
if (all(is.na(dat$Age)) && all(is.na(dat$Sex)))
  warning("No age/sex found. Figures with available results will still be exported; ",
          "download GEO metadata or supply documented Sample_Age_Sex_metadata.csv.")

## 5. Tables ------------------------------------------------------------------------
fmt_p <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "p<0.001", ifelse(p < 0.01, sprintf("p=%.3f", p), sprintf("p=%.2f", p))))

sex_cnt <- classified %>% filter(!is.na(Sex)) %>%
  group_by(Cohort, Pole, Group) %>%
  summarise(n = n(), n_female = sum(Sex == "Female"), .groups = "drop") %>%
  mutate(Pct_female = 100 * n_female / n)
sex_p <- sex_cnt %>% group_by(Cohort, Pole) %>% filter(n() == 2) %>%
  summarise(Single_sex = all(n_female == 0) | all(n_female == n),
            Sex_note = ifelse(all(n_female == 0), "all male", ifelse(all(n_female == n), "all female", "")),
            Fisher_p = if (Single_sex) NA_real_ else tryCatch(fisher.test(matrix(c(n_female, n - n_female), nrow = 2))$p.value,
                                error = function(e) NA_real_), .groups = "drop") %>%
  mutate(Fisher_q = p.adjust(Fisher_p, "BH"))

age_sum <- classified %>% filter(!is.na(Age)) %>%
  group_by(Cohort, Pole, Group) %>%
  summarise(n = n(), Age_mean = mean(Age), Age_SD = sd(Age), Age_median = median(Age), .groups = "drop")
age_p <- classified %>% filter(!is.na(Age)) %>% group_by(Cohort, Pole) %>%
  summarise(Welch_p = tryCatch(t.test(Age[Group == "Disease"], Age[Group == "Control"])$p.value,
                               error = function(e) NA_real_), .groups = "drop") %>%
  mutate(Welch_q = p.adjust(Welch_p, "BH"))

fit_diff <- function(dd, covs, label) {
  dd <- droplevels(dd)
  if (nlevels(dd$Group) < 2 || min(table(dd$Group)) < 3) return(NULL)
  covs_req <- covs
  if (length(covs)) covs <- covs[vapply(covs, function(v)
    if (v == "Age") isTRUE(var(dd$Age) > 0) else n_distinct(dd$Sex) > 1, logical(1))]
  # a covariate that is constant (e.g. a cohort that is 100% male) cannot be adjusted for: it is
  # omitted from the model and this is stated explicitly
  note <- if ("Sex" %in% setdiff(covs_req, covs)) paste0("Sex constant (all ", unique(na.omit(dd$Sex))[1], ") - not adjustable") else
          if ("Age" %in% setdiff(covs_req, covs)) "Age constant - not adjustable" else ""
  m  <- lm(reformulate(c("Group", covs), "AIPA_H"), data = dd)
  co <- summary(m)$coefficients["GroupDisease", ]
  ci <- confint(m)["GroupDisease", ]
  tibble(Model = label, Covariates = if (length(covs)) paste(covs, collapse = " + ") else "none", Note = note,
         n_Control = sum(dd$Group == "Control"), n_Disease = sum(dd$Group == "Disease"),
         Diff = co[["Estimate"]], CI_low = ci[[1]], CI_high = ci[[2]], p = co[["Pr(>|t|)"]])
}
model_lv <- c("Unadjusted, all samples", "Unadjusted, same samples as adjusted", "Adjusted for age + sex (sex omitted if single-sex)")
adj <- classified %>% group_by(Cohort, Pole) %>%
  group_modify(function(d, k) {
    covs <- c(if (any(!is.na(d$Age))) "Age", if (any(!is.na(d$Sex))) "Sex")
    out  <- list(fit_diff(d, character(0), model_lv[1]))
    if (length(covs)) {
      cc  <- d[complete.cases(d[, covs]), ]
      out <- c(out, list(fit_diff(cc, character(0), model_lv[2]), fit_diff(cc, covs, model_lv[3])))
    }
    res <- bind_rows(out)
    if (!nrow(res)) tibble(Model = character()) else res
  }) %>% ungroup() %>%
  mutate(Interpretable = ifelse(pmin(n_Control, n_Disease) < small_n,
                                paste0("No (group n < ", small_n, ")"), "Yes"))

## 6. Figures -------------------------------------------------------------------
grp_cols  <- c(Control = "#8FA6BC", Disease = "#D07A3E")
line_cols <- c(Control = "#4F6B87", Disease = "#B8551E")
fs <- 1.7                                   # text scale factor (+70 %)
th <- theme_bw(base_size = 13 * fs) +
  theme(strip.background = element_rect(fill = "grey95", colour = "grey80"),
        strip.text = element_text(face = "bold", size = 11.5 * fs, lineheight = .9),
        plot.title = element_text(face = "bold", size = 15 * fs), plot.subtitle = element_text(colour = "grey30", size = 11.5 * fs),
        plot.caption = element_text(colour = "grey40", size = 9.5 * fs, hjust = 0),
        legend.position = "top", panel.grid.minor = element_blank())
pole_lab_fun <- labeller(Pole = pole_lab, Cohort = label_wrap_gen(12))
coh_age_lab <- function(x) { u <- AGE_UNIT[x]; x <- stringr::str_wrap(x, 12)
  ifelse(is.na(u), x, paste0(x, "\n(", u, ")")) }
age_lab_fun <- labeller(Pole = pole_lab, Cohort = coh_age_lab)
save_fig <- function(p, name, w, h) {
  ggsave(file.path(out_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
  ggsave(file.path(out_dir, paste0(name, ".pdf")), p, width = w, height = h,
         device = grDevices::pdf)
}
fmt_pq <- function(p, q) ifelse(is.na(p), "", paste0(fmt_p(p), ifelse(!is.na(q) & q < .05, "*", "")))
figs <- list()

if (nrow(sex_cnt)) {
  sex_long <- sex_cnt %>% mutate(Female = Pct_female, Male = 100 - Pct_female) %>%
    pivot_longer(c(Female, Male), names_to = "Sex", values_to = "Pct")
  figs$A <- ggplot(sex_long, aes(Group, Pct, fill = Sex)) +
    geom_col(width = 0.7, colour = "white") +
    geom_text(data = sex_cnt, aes(Group, 109, label = paste0("n=", n)), inherit.aes = FALSE, size = 3.3 * fs) +
    geom_text(data = sex_p, aes(x = 1.5, y = 128, label = ifelse(Single_sex, Sex_note, fmt_pq(Fisher_p, Fisher_q))),
              inherit.aes = FALSE, size = 3.5 * fs) +
    { if (length(no_sex)) geom_text(data = na_tab(no_sex, "Sex", TRUE), aes(x = 1.5, y = 50, label = lab),
                                    inherit.aes = FALSE, size = 3.6 * fs, colour = "grey45") } +
    facet_grid(Pole ~ Cohort, labeller = pole_lab_fun, drop = FALSE) +
    scale_x_discrete(drop = FALSE) +
    scale_fill_manual(values = c(Female = "#C98BB0", Male = "#7F9FBF")) +
    scale_y_continuous(breaks = seq(0, 100, 25), limits = c(0, 138)) +
    labs(x = NULL, y = "% of samples", fill = NULL,
         title = "Sex composition by dominant CD4 pole",
         subtitle = "Disease vs control within each pole: Fisher exact test p (* BH q < 0.05 across cohorts and poles)") + th
  save_fig(figs$A, "SuppFig_AgeSex_A_sex_composition", 21, 10)
}

if (any(!is.na(classified$Age))) {
  age_dat <- filter(classified, !is.na(Age))
  age_lab <- age_p %>% left_join(age_dat %>% group_by(Cohort) %>%
                                   summarise(y = max(Age) + 0.16 * diff(range(Age)), .groups = "drop"), by = "Cohort")
  figs$B <- ggplot(age_dat, aes(Pole, Age, fill = Group)) +
    geom_boxplot(position = position_dodge(0.8), width = 0.7, outlier.shape = NA, alpha = 0.85) +
    geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8),
               size = 0.8, alpha = 0.35) +
    geom_text(data = age_lab, aes(Pole, y, label = fmt_pq(Welch_p, Welch_q)), inherit.aes = FALSE, size = 3.5 * fs) +
    { if (length(no_age)) geom_text(data = na_tab(no_age, "Age"), aes(x = 1.5, y = 0, label = lab),
                                    inherit.aes = FALSE, size = 3.6 * fs, colour = "grey45") } +
    facet_wrap(~ Cohort, scales = "free_y", nrow = 1, labeller = labeller(Cohort = coh_age_lab), drop = FALSE) +
    scale_x_discrete(labels = setNames(c(paste0("TH1/Tfh/\nFOXP3", intToUtf8(0x207A), " Treg/\nTr1-like"), "Th17/\nTh2"), pole_lv)) +
    scale_fill_manual(values = grp_cols) +
    scale_y_continuous(expand = expansion(mult = c(.05, .22)), breaks = brk_real) +
    labs(x = NULL, y = "Age (units as provided per cohort)", fill = NULL,
         title = "Age by dominant CD4 pole (TH1/Tfh/FOXP3+ Treg/Tr1-like pole vs Th17/Th2 pole)",
         subtitle = "Disease vs control within each pole: Welch t-test p (* BH q < 0.05 across cohorts and poles)") +
    th + theme(axis.text.x = element_text(size = 9.5 * fs, lineheight = .85))
  save_fig(figs$B, "SuppFig_AgeSex_B_age", 21, 10)

  figs$C <- ggplot(age_dat, aes(Age, AIPA_H, colour = Group, fill = Group)) +
    geom_point(size = 1, alpha = 0.45) +
    geom_smooth(method = "lm", formula = y ~ x, se = TRUE, linewidth = 0.8, alpha = 0.15) +
    { if (length(no_age)) geom_text(data = na_tab(no_age, "Age", TRUE), aes(x = 0, y = 0, label = lab),
                                    inherit.aes = FALSE, size = 3.6 * fs, colour = "grey45") } +
    facet_grid(Pole ~ Cohort, scales = "free_x", labeller = age_lab_fun, drop = FALSE) +
    scale_colour_manual(values = line_cols) + scale_fill_manual(values = line_cols) +
    scale_x_continuous(breaks = brk_real) +
    labs(x = "Age (units as provided per cohort)", y = "AIPA-H score", colour = NULL, fill = NULL,
         title = "AIPA-H versus age by dominant CD4 pole",
         subtitle = "Linear fit with 95% CI per group") + th +
    theme(axis.text = element_text(size = 10 * fs), panel.spacing.x = unit(24, "pt"))
  save_fig(figs$C, "SuppFig_AgeSex_C_AIPA_H_vs_age", 21, 10.5)
}

if (nrow(adj)) {
  adj_plot <- adj %>% mutate(Model  = factor(Model, levels = model_lv),
                             Cohort = factor(as.character(Cohort), levels = rev(cohorts$Cohort)),
                             Reliable = factor(ifelse(Interpretable == "Yes", "Group n >= 10", paste0("Group n < ", small_n, " (not interpretable)")),
                                               levels = c("Group n >= 10", paste0("Group n < ", small_n, " (not interpretable)"))))
  figs$D <- ggplot(adj_plot, aes(Diff, Cohort, colour = Model)) +
    geom_vline(xintercept = 0, linetype = 2, linewidth = 0.4) +
    geom_errorbar(aes(xmin = CI_low, xmax = CI_high), width = 0, orientation = "y", linewidth = 0.6,
                  position = position_dodge(width = 0.75)) +
    geom_point(aes(shape = Reliable), size = 3.4, stroke = 1.1, fill = "white", position = position_dodge(width = 0.75)) +
    facet_wrap(~ Pole, labeller = labeller(Pole = pole_lab)) +
    scale_colour_manual(values = c("grey55", "#4F6B87", "#B8551E")) +
    scale_shape_manual(values = c(16, 21), drop = FALSE) +
    labs(y = NULL, x = "Disease - control difference in AIPA-H (95% CI)", colour = NULL, shape = NULL,
         title = "AIPA-H displacement within each pole: unadjusted vs adjusted for age and sex",
         caption = paste0("Linear model AIPA_H ~ Group (+ Age + Sex where available and variable); see sheet AIPA_H_adjusted (columns Covariates, Note).\n",
                          "Single-sex cohorts: sex cannot be adjusted for and is omitted",
                          { ss <- adj %>% filter(grepl("Sex constant", Note)) %>% distinct(Cohort) %>% pull(Cohort); if (length(ss)) paste0(" (", paste(ss, collapse = ", "), ")") else "" },
                          ". Open symbols: fewer than 10 samples in a group.")) +
    th + guides(colour = guide_legend(nrow = 2, order = 1), shape = guide_legend(nrow = 1, order = 2)) +
    theme(legend.box = "vertical")
  save_fig(figs$D, "SuppFig_AgeSex_D_adjusted_displacement", 20, 11.5)
}

if (requireNamespace("patchwork", quietly = TRUE) && length(figs) > 1) {
  comb <- patchwork::wrap_plots(figs, ncol = 1) + patchwork::plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(face = "bold", size = 18 * fs))
  save_fig(comb, "SuppFig_AgeSex_combined", 24, 11 * length(figs))
}

## Verify original S1 sample IDs and coverage without exposing data in code.
readr::write_csv(dplyr::bind_rows(s1_match_audit),
                 file.path(out_dir, "S1_Exact_ID_Match_Audit.csv"))
s1_diag_tab <- dplyr::bind_rows(s1_diag)
print(s1_diag_tab)
readr::write_csv(s1_diag_tab, file.path(out_dir, "S1_Cohort_Diagnostic.csv"))
readr::write_csv(s1_overview, file.path(out_dir, "S1_Overview_by_Dataset.csv"))

## 7. Export -----------------------------------------------------------------------
# Audit is saved locally; the source code itself contains no participant data.
readr::write_csv(dat |> dplyr::mutate(Cohort=as.character(Cohort),
                                      Group=as.character(Group),Pole=as.character(Pole)) |>
                   dplyr::select(Cohort,Sample,Group,Pole,Age,Sex),
                 file.path(out_dir,"Age_Sex_Sample_Match_Audit.csv"))

methods <- tibble(Item = c("Source of age/sex", "Sex coding", "Age", "Tests", "Adjustment", "Small groups", "Poles"),
  Description = c(
    "Workbook sheets keyed by GSM, then Sample_Age_Sex_metadata.csv, then GEO text-only GSM SOFT records (when available). See local match audit.",
    "Harmonised to Female/Male from explicit text labels; undocumented numeric codes stay NA.",
    "Numeric value as provided per cohort (pediatric cohorts may be in months; check per GEO series).",
    "Sex: Fisher exact test; age: Welch t-test; disease vs control within each cohort x pole; BH q across all cohort x pole tests.",
    "lm(AIPA_H ~ Group + Age + Sex); a covariate is dropped where it is missing or constant (e.g. single-sex group). Unadjusted model also refit on the same complete-case samples.",
    paste0("Comparisons with group n < ", small_n, " flagged as not interpretable."),
    "Dominant subtype = argmax of the six subtype z-scores; TH1/Tfh/FOXP3+ Treg/Tr1-like pole vs Th17/Th2 pole; all z <= 0 = unclassified (Coverage)."))
num4 <- function(x) mutate(x, across(where(is.numeric), ~ signif(.x, 4)))
write_xlsx(list(Coverage        = num4(coverage),
                Sex_by_pole     = num4(left_join(sex_cnt, sex_p, by = c("Cohort", "Pole"))),
                Age_by_pole     = num4(left_join(age_sum, age_p, by = c("Cohort", "Pole"))),
                AIPA_H_adjusted = num4(adj),
                S1_Diagnostic   = s1_diag_tab,
                S1_Overview     = s1_overview,
                Methods         = methods),
           file.path(out_dir, "Supplementary_Table_AIPA_H_by_CD4_pole_AgeSex.xlsx"))

cat("Done. Outputs in", normalizePath(out_dir), "\n")

message("
DATA COVERAGE: Review Age_Sex_Sample_Match_Audit.csv and GEO_Metadata_Audit_*.csv")
message("If a cohort still has missing sex, source records lack usable sample-level values or GSM/title matching failed; sex cannot be inferred from aggregate counts.")
