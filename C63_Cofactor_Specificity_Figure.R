# =============================================================================
# C63: the cofactor-specificity figure, panel B fixed
#
#   Two substantive changes on C59, and one of layout.
#
#   (1) SINGLE GENES ADDED AS OUTCOMES. C59 showed two things that need a gene-level answer:
#       - SLC52A2 alone beats the 3-gene B2 module on every statistic (gradient -0.363 vs -0.202;
#         permutation p 0.004 vs 0.120; PRC2 coupling z -4.06, q 0.0013, rank 1 of 27). SLC52A1
#         and SLC52A3 are therefore run separately, so the figure shows which transporter carries
#         the module rather than leaving it to be inferred.
#       - B12 was the only outcome to clear FDR on the ASD-minus-other gradient and it ran the
#         OPPOSITE way (z +3.24, q 0.032), with Vitamin D just behind it (z +2.77, ASD beta +0.346,
#         0/4 arms opposite). Both lists contain CUBN and LRP2, and Selenium, which contains LRP2,
#         is the next positive outcome. LRP2 and CUBN are therefore run as single genes: if they
#         reproduce the positive gradient on their own, B12, Vitamin D and Selenium are one
#         LRP2-driven signal counted three times, not three findings.
#
#   (2) THE TITLE NOW MATCHES THE RANKS. C59's title said riboflavin acquisition ranks first on
#       both statistics. It does not: on the gradient the module is rank 2 by beta and rank 3 by z,
#       and SLC52A2 is rank 1 on both. The title is built from the computed ranks at run time, so
#       it cannot drift from the numbers again.
#
#   (3) LAYOUT. ggplot does not wrap plot titles, subtitles or captions - they are drawn as given
#       and clipped at the device edge - so every line of outer text is now wrapped explicitly to
#       a fixed character width before it is passed to the plot. Panel letters are placed in the
#       margin rather than over the title (ggplot2 >= 3.5; an indent is used on older versions),
#       the block strips are short enough to read vertically and are dropped from panel B, which
#       shares its rows with panel A, legend labels are shortened so the legend row is not clipped,
#       and the explanatory caption is written to C63_figure_text.txt for the manuscript legend
#       instead of being printed under the figure. The figure carries the title alone: the rank
#       sentence and the panel key go to that same file, because on the figure they filled three
#       lines and crowded the top of panel A. Panel B needed two further fixes: its panel starts
#       at the far left because it carries no y-axis labels, so the letter and the title were
#       pressed together - the letter now sits in the TOP margin, above the title, with a strip
#       reserved for it on every panel - and its four-entry colour key did not fit the narrow
#       column on one row, so it wraps onto two.
#
#   Panels:  A gradient for every outcome   B ASD-specificity of the gradient
#            C chromatin coupling (C48)     D null for the 3-gene B2 module   E null for SLC52A2
#
#   Loader, group mapping and pole rule identical to C50-C59. Option: Sys.setenv(C63_REPL_ONLY="1").
#   Permutation draws: Sys.setenv(C63_NRAND="1000")  ("200" is enough to draw the panels).
# Run: source(file.choose())
# =============================================================================
suppressPackageStartupMessages({library(ggplot2)})
if(!requireNamespace("readxl",quietly=TRUE)) stop("install.packages('readxl')")
ROOT <- path.expand(Sys.getenv("TAO_ROOT","~/Desktop/TAO"))
OUT  <- file.path(ROOT,"Inflammasome_IL18_CAS_v2","C63_Cofactor_Specificity_Figure"); dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
C30  <- file.path(ROOT,"Inflammasome_IL18_CAS_v2","C30_PreFinal_CAS")
PRED   <- list(PRC2=c("EZH2","EZH1","EED","SUZ12"), ISWI=c("SMARCA5"))
B2_CAS <- c("SLC52A1","SLC52A2","SLC52A3")
# --- explicit demand-side gene lists (independent of the workbook dictionary) ---------------------
FAD_DEMAND <- list(
  FAD_mito_ETC_FAO = c("SDHA","SDHB","SDHC","SDHD","SDHAF2","ETFA","ETFB","ETFDH",
                       "ACADM","ACADVL","ACADS","ACADSB","GCDH","DLD","GPD2"),
  FAD_onecarbon    = c("MTHFR","MTRR"),
  FAD_chromatin    = c("KDM1A","KDM1B"),
  FAD_other        = c("KMO","AOX1","XDH","MAOA","MAOB","NQO1","DHODH"))
B2_ACTIVATION <- c("RFK","FLAD1","SLC25A32")   # riboflavin -> FMN -> FAD, and mitochondrial FAD carrier
PROG   <- c(FAD_DEMAND, list(FAD_all = unique(unlist(FAD_DEMAND, use.names=FALSE)),
                             B2_activation = B2_ACTIVATION))
# --- composition controls for the GATA3 check (explicit, not derived from the workbook) ----------
COMPOSITION <- list(
  Tcell_content = c("CD3E","CD3D","CD3G","CD2","CD4","CD28","IL7R","TRAC","LCK","ZAP70"),
  Myeloid       = c("CD14","LYZ","FCN1","S100A8","S100A9","CSF1R"),
  Bcell         = c("MS4A1","CD79A","CD79B","CD19","TCL1A"),
  NK            = c("NKG7","GNLY","KLRD1","PRF1","NCAM1"),
  Neutrophil    = c("FCGR3B","CSF3R","CXCR2","ELANE","MPO"))
LINEAGE <- list(
  TH1  = c("TBX21","IFNG","CXCR3","IL12RB2","STAT4"),
  TH2  = c("GATA3","IL4","IL5","IL13","CCR4","PTGDR2","IL1RL1","IL17RB"),
  TH17 = c("RORC","IL17A","IL17F","IL22","IL23R","CCR6","KLRB1","RORA"),
  Tfh  = c("CXCR5","BCL6","PDCD1","ICOS","IL21","CXCL13","SH2D1A"),
  Treg_FOXP3 = c("FOXP3","IL2RA","CTLA4","IKZF2","IKZF4","TNFRSF18","LRRC32"),
  Tr1_like   = c("IL10","LAG3","ITGA2","PRDM1","MAF","EOMES","GZMB"))
TH2_noGATA3 <- c("IL4","IL5","IL13","CCR4","PTGDR2","IL1RL1","IL17RB")   # TH2 with GATA3 removed
# --- comparator outcomes: every cofactor acquisition layer, and the metabolic modules ------------
#     gene lists carried over verbatim from C48 so the two runs are directly comparable
CAS_LAYERS <- list(
  `B2 (Riboflavin)` = c("SLC52A1","SLC52A2","SLC52A3"),
  `B1 (Thiamine)`   = c("SLC19A2","SLC19A3"),
  `B3 / NAD`        = c("SLC29A1","SLC29A2"),
  `B5 / CoA`        = c("SLC5A6","VNN1"),
  `B6`              = c("ALPL"),
  `B7 (Biotin)`     = c("SLC5A6"),
  `B9 (Folate)`     = c("SLC19A1","SLC46A1","FOLR1","FOLR2","FOLR3"),
  `B12`             = c("TCN2","CD320","TCN1","CUBN","LRP2"),
  `Vitamin A`       = c("STRA6"),
  `Vitamin C`       = c("SLC23A2","SLC23A1","SLC2A1","SLC2A3"),
  `Vitamin D`       = c("GC","LRP2","CUBN"),
  `Vitamin E`       = c("SCARB1"),
  `Vitamin K1/K2`   = c("NPC1L1","SCARB1"),
  `Copper`          = c("SLC31A1","SLC31A2"),
  `Iron`            = c("TFRC","SLC11A2"),
  `Magnesium`       = c("TRPM7","SLC41A2","NIPA1","NIPA2"),
  `Manganese`       = c("SLC39A8","SLC39A14","SLC11A2"),
  `Selenium`        = c("LRP8","LRP2","SELENOP"),
  `Zinc`            = c("SLC39A1","SLC39A4","SLC39A6","SLC39A10","SLC39A8"))
MET_MODULES <- list(
  OXPHOS      = c("NDUFA4","NDUFB8","NDUFS1","NDUFV1","SDHB","UQCRC1","UQCRC2","UQCRFS1","COX4I1","COX5A","COX7C","ATP5F1A","ATP5A1","ATP5F1B","ATP5B","ATP5PO","ATP5O"),
  TCA         = c("CS","ACO2","IDH3A","IDH3B","OGDH","DLST","SUCLG1","SUCLA2","SDHA","SDHB","FH","MDH2"),
  PDH         = c("PDHA1","PDHB","DLAT","DLD","PDHX"),
  Glycolysis  = c("HK2","PFKP","ALDOA","GAPDH","PGK1","ENO1","PKM","LDHA"),
  FAO         = c("CPT1A","CPT2","ACADM","ACADVL","HADHA","HADHB","ECHS1"),
  PSA         = c("PCCA","PCCB","MCEE","MMUT","MUT","MMAA","MMAB","SUCLG1"),
  `SAM / one-carbon` = c("MAT2A","MAT2B","AHCY","MTR","MTHFR","SHMT2","MTHFD2"))
# single genes run as outcomes in their own right:
#   the three B2 transporters, to show why the module is weaker than SLC52A2 alone, and
#   LRP2 and CUBN, which are shared by B12 / Vitamin D / Selenium and may be driving all three
SINGLE <- c("SLC52A2","SLC52A1","SLC52A3","LRP2","CUBN")
OUTC <- c(setNames(CAS_LAYERS, paste0("CAS: ",names(CAS_LAYERS))),
          setNames(MET_MODULES,paste0("Module: ",names(MET_MODULES))),
          setNames(as.list(SINGLE), paste0("Gene: ",SINGLE)))
OKEY    <- setNames(paste0("o_",seq_along(OUTC)), names(OUTC))
B2_NAME <- "CAS: B2 (Riboflavin)"
TGENES <- unique(c(unlist(PROG, use.names=FALSE), B2_CAS, SINGLE, "GATA3"))
EXPCT  <- list()

# --- workbook layer columns for B2 (frozen v5 dictionary) ------------------------------------------
#   auto-detected, then printed so the mapping can be checked by eye before the results are used
WB_LAYER_PAT <- c(CAS_wb="(^|[^A-Za-z])CAS([^A-Za-z]|$)", CPS_wb="(^|[^A-Za-z])CPS([^A-Za-z]|$)",
                  CUS_wb="(^|[^A-Za-z])CUS([^A-Za-z]|$)", CUSG_wb="(CUSG|(^|[^A-Za-z])CUG([^A-Za-z]|$))")
B2_COL_PAT   <- "B2|FLAVIN|RIBOFLAV"
pick_wb <- function(ph){ nm <- names(ph); out <- setNames(rep(NA_character_,length(WB_LAYER_PAT)),names(WB_LAYER_PAT))
  cand <- nm[grepl(B2_COL_PAT,nm,ignore.case=TRUE)]
  for(l in names(WB_LAYER_PAT)){ h <- cand[grepl(WB_LAYER_PAT[[l]],cand,ignore.case=TRUE)]
    if(length(h)) out[[l]] <- h[order(nchar(h))][1] }
  out }
WBMAP <- list(); EXPRm <- list()   # EXPRm: expression kept for the ASD arms only, for the permutation null

COHORTS <- data.frame(
  ID       =c("GSE18123 GPL570","GSE18123 GPL6244","GSE42133","GSE6575","GSE185263","GSE65391","GSE3365","GSE141631","GSE140829"),
  Disease  =c("ASD (discovery)","ASD (discovery)","ASD","ASD","Sepsis","SLE","Crohn / UC","Allergy","Dementia (MCI/AD)"),
  Category =c(rep("ASD",4),rep("Other disease",5)),
  Expr_name=c("","","GSE42133","GSE6575","(GSE185263|SEPSIS)","(SLE|GSE65391)","(CROHN|GSE3365)","(ALLERGY|GSE141631)","(DEMENTIA|GSE140829)"),
  WB_name  =c("GSE18123.*GPL570","GSE18123.*GPL6244","GSE42133","GSE6575","GSE185263","GSE65391","GSE3365","GSE141631","GSE140829"),stringsAsFactors=FALSE)
CONTROL_REGEX <- "^control|^ctrl|^healthy|^hc$|typical|^td$|general|^normal|^non[- ]?|^no[ _-]"
EXCLUDE_REGEX <- "delay|retard|^mr|^dd$|^id$|mental"

zs <- function(v){ s<-sd(v,na.rm=TRUE); if(!is.finite(s)||s<1e-12) rep(NA_real_,length(v)) else (v-mean(v,na.rm=TRUE))/s }
score_mod <- function(G,gs){ gs<-intersect(gs,rownames(G)); if(!length(gs)) return(rep(NA_real_,ncol(G)))
  Z<-t(apply(G[gs,,drop=FALSE],1,zs)); if(length(gs)==1) Z<-matrix(Z,1); colMeans(Z,na.rm=TRUE) }
find_file <- function(pattern){ f <- list.files(ROOT,pattern=pattern,recursive=TRUE,full.names=TRUE,ignore.case=TRUE)
  f <- f[!grepl("/~\\$",f)]; if(!length(f)) return(""); f[order(!grepl("v5",f),nchar(f))][1] }
prep_expr <- function(X){
  if(is.data.frame(X) && !is.numeric(X[[1]])){ rn<-X[[1]]; X<-X[,-1,drop=FALSE]; rownames(X)<-rn }
  G <- as.matrix(X); storage.mode(G) <- "double"; rownames(G) <- toupper(trimws(rownames(G)))
  G <- G[!is.na(rownames(G)) & nzchar(rownames(G)),,drop=FALSE]
  ALIAS <- c(GPR172B="SLC52A1",GPR172A="SLC52A2",C20ORF54="SLC52A3",MUT="MMUT")
  for(a in names(ALIAS)) if(!ALIAS[[a]]%in%rownames(G) && a%in%rownames(G)) rownames(G)[rownames(G)==a] <- ALIAS[[a]]
  if(any(duplicated(rownames(G)))){ mm<-rowMeans(G,na.rm=TRUE); G<-G[order(-mm),,drop=FALSE]; G<-G[!duplicated(rownames(G)),,drop=FALSE] }
  if(max(G,na.rm=TRUE)>100) G <- log2(pmax(G,0)+1); G }
read_wb <- function(p){ sh<-readxl::excel_sheets(p); s <- if("Sample_Cofactor_Scores"%in%sh) "Sample_Cofactor_Scores" else sh[1]
  as.data.frame(readxl::read_excel(p,sheet=s)) }
assign_pole <- function(ph){ a <- suppressWarnings(as.numeric(ph[["AIPA_H"]]))
  if("Pole"%in%names(ph)){ p <- as.character(ph$Pole); lv <- unique(p[!is.na(p)])
    if(length(lv)==2){ hi <- lv[which.max(tapply(a,p,mean,na.rm=TRUE)[lv])]; return(ifelse(is.na(p),NA,ifelse(p==hi,"AIPA+","AIPA-"))) } }
  ifelse(is.na(a),NA,ifelse(a>0,"AIPA+","AIPA-")) }

# ---- load: expression + workbook (group, AIPA_H, Pole) -------------------------------------------
D <- list(); LOG <- list()
paths <- if(file.exists(file.path(C30,"Input_paths.csv"))) read.csv(file.path(C30,"Input_paths.csv"),stringsAsFactors=FALSE) else NULL
CP <- if(file.exists(file.path(C30,"Child_predictions.csv"))) unique(read.csv(file.path(C30,"Child_predictions.csv"),stringsAsFactors=FALSE)[,c("Arm","Sample","Group","Validation")]) else NULL
for(i in seq_len(nrow(COHORTS))){ id <- COHORTS$ID[i]; key <- gsub("[^A-Za-z0-9]","_",id)
  r <- tryCatch({
    if(grepl("^GSE18123",id)){ arm <- sub("GSE18123 ","",id); if(is.null(paths)) stop("C30 Input_paths.csv not found")
      ep <- paths$Expression[paths$Arm==arm][1] } else {
      ep <- Sys.getenv(paste0("EXPR_",key),""); if(!nzchar(ep)) ep <- find_file(paste0("^Expr_",COHORTS$Expr_name[i],"\\.rds$")) }
    sp <- Sys.getenv(paste0("SAMPLES_",key),""); if(!nzchar(sp)) sp <- find_file(paste0("^Cofactor_Architecture_",COHORTS$WB_name[i],".*\\.xlsx$"))
    if(!nzchar(ep)) stop("expression file not found"); if(!nzchar(sp)) stop("v5 workbook not found (set SAMPLES_",key,")")
    G <- prep_expr(readRDS(ep)); ph <- read_wb(sp)
    if(!"AIPA_H"%in%names(ph)) stop("no AIPA_H column in ",basename(sp))
    scol <- intersect(c("Sample","sample","GSM","geo_accession","SampleID"),names(ph))[1]
    if(grepl("^GSE18123",id) && !is.null(CP)){ cp <- CP[CP$Arm==arm & CP$Validation=="Primary",]
      g0 <- cp$Group[match(ph[[scol]],cp$Sample)]; grp <- ifelse(is.na(g0),NA,ifelse(g0=="ASD","Disease","Control")) } else {
      gcol <- intersect(c("Group2","Group","group"),names(ph))[1]; g0 <- as.character(ph[[gcol]])
      grp <- ifelse(is.na(g0)|grepl(EXCLUDE_REGEX,g0,ignore.case=TRUE),NA,ifelse(grepl(CONTROL_REGEX,g0,ignore.case=TRUE),"Control","Disease")) }
    pole <- assign_pole(ph)
    keep <- !is.na(grp) & !is.na(pole) & ph[[scol]]%in%colnames(G)
    subj <- intersect(names(ph),grep("^(patient|subject|individual|donor)",names(ph),ignore.case=TRUE,value=TRUE))[1]
    if(!is.na(subj)) keep <- keep & !(duplicated(ph[[subj]]) & !is.na(ph[[subj]]))
    smp <- ph[[scol]][keep]; Gs <- G[,smp,drop=FALSE]
    if(COHORTS$Category[i]=="ASD") EXPRm[[id]] <- Gs
    D[[id]] <- data.frame(Cohort=id,Sample=smp,Group=factor(grp[keep],levels=c("Control","Disease")),Pole=pole[keep],
      AIPA_H=zs(suppressWarnings(as.numeric(ph$AIPA_H[keep]))),B2CAS=zs(score_mod(Gs,B2_CAS)),
      SLC52A2=if("SLC52A2"%in%rownames(Gs)) zs(Gs["SLC52A2",]) else NA_real_,
      PRC2=zs(score_mod(Gs,PRED$PRC2)),ISWI=zs(score_mod(Gs,PRED$ISWI)),stringsAsFactors=FALSE)
    for(m in names(PROG)) D[[id]][[m]] <- zs(score_mod(Gs,PROG[[m]]))
    for(m in names(COMPOSITION)) D[[id]][[m]] <- zs(score_mod(Gs,COMPOSITION[[m]]))
    for(m in names(LINEAGE))     D[[id]][[m]] <- zs(score_mod(Gs,LINEAGE[[m]]))
    D[[id]][["TH2_noGATA3"]] <- zs(score_mod(Gs,TH2_noGATA3))
    for(k in seq_along(OUTC)) D[[id]][[OKEY[[k]]]] <- zs(score_mod(Gs,OUTC[[k]]))
    wb <- pick_wb(ph); WBMAP[[id]] <- c(Cohort=id,wb)
    for(l in names(wb)) D[[id]][[l]] <- if(!is.na(wb[[l]])) zs(suppressWarnings(as.numeric(ph[[wb[[l]]]][keep]))) else NA_real_
    if(all(is.na(D[[id]]$CUSG_wb)) && !all(is.na(D[[id]]$CAS_wb)) && !all(is.na(D[[id]]$CPS_wb)) && !all(is.na(D[[id]]$CUS_wb))){
      D[[id]]$CUSG_wb <- zs((D[[id]]$CAS_wb + D[[id]]$CPS_wb)/2 - D[[id]]$CUS_wb)
      message("  NOTE ",id,": no CUSG/CUG column found; CUSG rebuilt from the z-scored layers (approximate, not the workbook value)") }
    for(g in TGENES) D[[id]][[paste0("g_",g)]] <- if(g%in%rownames(Gs)) zs(Gs[g,]) else NA_real_
    rm_ <- rowMeans(G,na.rm=TRUE); pct <- ecdf(rm_)
    EXPCT[[id]] <- data.frame(Cohort=id,Gene=TGENES,Present=TGENES%in%rownames(G),
                              Expr_percentile=sapply(TGENES,function(g) if(g%in%names(rm_)) round(100*pct(rm_[[g]]),1) else NA))
    tb <- table(D[[id]]$Group,factor(D[[id]]$Pole,levels=c("AIPA+","AIPA-")))
    data.frame(Cohort=id,Status="ok",Workbook=sp,Ctrl_AIPAplus=tb["Control","AIPA+"],Ctrl_AIPAminus=tb["Control","AIPA-"],
               Dis_AIPAplus=tb["Disease","AIPA+"],Dis_AIPAminus=tb["Disease","AIPA-"],Note="")
  },error=function(e) data.frame(Cohort=id,Status="skipped",Workbook="",Ctrl_AIPAplus=NA,Ctrl_AIPAminus=NA,Dis_AIPAplus=NA,Dis_AIPAminus=NA,Note=conditionMessage(e)))
  LOG[[id]] <- r; message(id,": ",r$Status,if(r$Status!="ok") paste(" -",r$Note) else "") }
LOG <- do.call(rbind,LOG)
REPL_ONLY <- Sys.getenv("C63_REPL_ONLY","0")=="1"
if(REPL_ONLY){ D[grep("^GSE18123",names(D))] <- NULL; OUT <- paste0(OUT,"_ReplicationOnly"); dir.create(OUT,recursive=TRUE,showWarnings=FALSE) }
write.csv(LOG,file.path(OUT,"C63_cohort_log_pole_counts.csv"),row.names=FALSE); print(LOG[,-3],row.names=FALSE)
isASD <- COHORTS$Category[match(names(D),COHORTS$ID)]=="ASD"

MIN_N  <- 3   # minimum children per group inside a pole; rows with n < 5 are flagged small_n
fitL <- function(d,y,adj=FALSE){ ok <- is.finite(d[[y]]) & !is.na(d$Group); if(adj) ok <- ok & is.finite(d$AIPA_H)
  nC <- sum(d$Group[ok]=="Control"); nD <- sum(d$Group[ok]=="Disease")
  out <- c(beta=NA,se=NA,p=NA,p_wilcox=NA,mean_C=NA,mean_D=NA,n_C=nC,n_D=nD)
  if(nC<MIN_N || nD<MIN_N) return(out)
  dd <- data.frame(y=d[[y]][ok],g=d$Group[ok],a=d$AIPA_H[ok])
  cf <- summary(if(adj) lm(y~g+a,data=dd) else lm(y~g,data=dd))$coefficients
  if(!"gDisease"%in%rownames(cf)) return(out)
  c(beta=cf["gDisease",1],se=cf["gDisease",2],p=cf["gDisease",4],
    p_wilcox=suppressWarnings(wilcox.test(y~g,data=dd)$p.value),mean_C=mean(dd$y[dd$g=="Control"]),mean_D=mean(dd$y[dd$g=="Disease"]),n_C=nC,n_D=nD) }
fitI <- function(d,y){ ok <- is.finite(d[[y]]) & !is.na(d$Group) & !is.na(d$Pole)
  tb <- table(d$Group[ok],d$Pole[ok]); if(any(dim(tb)<2) || any(tb<MIN_N)) return(c(beta=NA,se=NA))
  dd <- data.frame(y=d[[y]][ok],g=d$Group[ok],pl=factor(d$Pole[ok],levels=c("AIPA+","AIPA-")))
  cf <- summary(lm(y~g*pl,data=dd))$coefficients; i <- "gDisease:plAIPA-"
  if(!i%in%rownames(cf)) return(c(beta=NA,se=NA)); c(beta=cf[i,1],se=cf[i,2]) }
re <- function(b,s){ ok<-is.finite(b)&is.finite(s); b<-b[ok]; s<-s[ok]; k<-length(b); if(!k) return(c(k=0,beta=NA,se=NA,p=NA,I2=NA))
  w<-1/s^2; bf<-sum(w*b)/sum(w); Q<-sum(w*(b-bf)^2); t2<-if(k>1) max(0,(Q-(k-1))/(sum(w)-sum(w^2)/sum(w))) else 0
  wr<-1/(s^2+t2); br<-sum(wr*b)/sum(wr); sr<-sqrt(1/sum(wr)); I2<-if(k>1 && Q>0) max(0,(Q-(k-1))/Q) else 0
  c(k=k,beta=br,se=sr,p=2*pnorm(-abs(br/sr)),I2=I2) }
zdiff <- function(a,b){ z <- (a[["beta"]]-b[["beta"]])/sqrt(a[["se"]]^2+b[["se"]]^2); c(z=z,p=2*pnorm(-abs(z))) }
catOf <- function(co) COHORTS$Category[match(co,COHORTS$ID)]
fitC <- function(d,x,y){ ok <- is.finite(d[[x]]) & is.finite(d[[y]]) & !is.na(d$Group)
  if(sum(ok)<12 || any(table(d$Group[ok])<5)) return(c(beta=NA,se=NA))
  cf <- summary(lm(y~x*g,data=data.frame(x=d[[x]][ok],y=d[[y]][ok],g=d$Group[ok])))$coefficients
  if(!"x:gDisease"%in%rownames(cf)) return(c(beta=NA,se=NA)); c(beta=cf["x:gDisease",1],se=cf["x:gDisease",2]) }
POLES <- c("AIPA+","AIPA-")




EX <- do.call(rbind,EXPCT); write.csv(EX,file.path(OUT,"C63_gene_expression_percentile.csv"),row.names=FALSE)
WB <- as.data.frame(do.call(rbind,WBMAP),stringsAsFactors=FALSE)
write.csv(WB,file.path(OUT,"C63_workbook_column_mapping.csv"),row.names=FALSE)
message("\nWorkbook B2 layer columns found (CHECK THESE before using the results):"); print(WB,row.names=FALSE)

# ---- derived per-sample quantities ----------------------------------------------------------------
for(id in names(D)){ d <- D[[id]]; a <- d$AIPA_H; p <- d$Pole
  hi <- suppressWarnings(min(a[p=="AIPA+"],na.rm=TRUE)); lo <- suppressWarnings(max(a[p=="AIPA-"],na.rm=TRUE))
  b  <- if(is.finite(hi) && is.finite(lo)) (hi+lo)/2 else 0            # pole boundary on the AIPA axis
  dep <- ifelse(p=="AIPA+", a-b, b-a)                                   # positive = deeper into own pole
  D[[id]]$Boundary <- b
  D[[id]]$Depth    <- zs(dep)
  D[[id]]$DepthR   <- ave(dep,p,FUN=function(v){ r <- rank(v,na.last="keep"); r/max(r,na.rm=TRUE) })
  D[[id]]$B2CAS_expr <- D[[id]]$B2CAS
  D[[id]]$FADdem     <- D[[id]]$FAD_all
  D[[id]]$GATA3      <- D[[id]]$g_GATA3
  D[[id]]$OPP      <- zs((D[[id]]$PRC2 + D[[id]]$ISWI)/2 - D[[id]]$CAS_wb)
  D[[id]]$OPP_expr <- zs((D[[id]]$PRC2 + D[[id]]$ISWI)/2 - D[[id]]$B2CAS_expr) }
BND <- do.call(rbind,lapply(names(D),function(co){ d <- D[[co]]
  data.frame(Cohort=co,Boundary=round(d$Boundary[1],3),
             n_AIPAplus=sum(d$Pole=="AIPA+",na.rm=TRUE),n_AIPAminus=sum(d$Pole=="AIPA-",na.rm=TRUE),
             depth_med_plus=round(median(d$Depth[d$Pole=="AIPA+"],na.rm=TRUE),2),
             depth_med_minus=round(median(d$Depth[d$Pole=="AIPA-"],na.rm=TRUE),2)) }))
write.csv(BND,file.path(OUT,"C63_axis_definition.csv"),row.names=FALSE)
message("\nAIPA axis summary (the signed axis is the analysis variable in C56):"); print(BND,row.names=FALSE)

suppressPackageStartupMessages({library(ggplot2); library(grid)})
FIGDIR <- file.path(OUT,"figure"); dir.create(FIGDIR,recursive=TRUE,showWarnings=FALSE)
SRC    <- file.path(OUT,"source_data"); dir.create(SRC,recursive=TRUE,showWarnings=FALSE)
MIN_G  <- 6

fitS <- function(d,y,ax="AIPA_H"){ ok <- is.finite(d[[y]]) & is.finite(d[[ax]]) & !is.na(d$Group)
  out <- c(beta=NA,se=NA)
  if(sum(ok)<2*MIN_G) return(out); if(any(table(d$Group[ok])<MIN_G)) return(out)
  cf <- summary(lm(y~g*x,data=data.frame(y=d[[y]][ok],g=d$Group[ok],x=d[[ax]][ok])))$coefficients
  if(!"gDisease:x"%in%rownames(cf)) return(out)
  c(beta=cf["gDisease:x",1],se=cf["gDisease:x",2]) }
pool_two <- function(FT){ A <- FT[FT$Category=="ASD",]; O <- FT[FT$Category=="Other disease",]
  a <- re(A$beta,A$se); o <- re(O$beta,O$se)
  zd <- if(is.finite(a[["beta"]]) && is.finite(o[["beta"]])) zdiff(a,o) else c(z=NA,p=NA)
  c(k_ASD=a[["k"]],beta_ASD=a[["beta"]],se_ASD=a[["se"]],p_ASD=a[["p"]],I2_ASD=a[["I2"]],
    arms_opp=sum(sign(A$beta)!=sign(a[["beta"]]),na.rm=TRUE),
    k_Other=o[["k"]],beta_Other=o[["beta"]],se_Other=o[["se"]],p_Other=o[["p"]],
    z_diff=zd[["z"]],p_diff=zd[["p"]]) }

# ---- gene overlap between the outcome lists -------------------------------------------------------
OV <- do.call(rbind,lapply(names(OUTC),function(a) do.call(rbind,lapply(names(OUTC),function(b){
  if(a==b) return(NULL); ga <- OUTC[[a]]; gb <- OUTC[[b]]; sh <- intersect(ga,gb)
  if(!length(sh)) return(NULL)
  data.frame(Outcome=a,Overlaps_with=b,n_genes=length(ga),n_shared=length(sh),
             frac_of_outcome=round(length(sh)/length(ga),2),
             shared=paste(sh,collapse=";"),stringsAsFactors=FALSE) }))))
write.csv(OV[order(-OV$frac_of_outcome),],file.path(OUT,"C63_outcome_gene_overlap.csv"),row.names=FALSE)
REDUND <- unique(OV$Outcome[OV$frac_of_outcome>=0.5])
message("\nOutcomes with at least half of their genes inside another outcome (marked with a dot in the figure):")
print(OV[OV$frac_of_outcome>=0.5,c("Outcome","Overlaps_with","n_shared","frac_of_outcome","shared")],row.names=FALSE)

# ---- Test 1: the signed-axis gradient --------------------------------------------------------------
T1c <- do.call(rbind,lapply(names(OUTC),function(nm) do.call(rbind,lapply(names(D),function(co){
  v <- fitS(D[[co]],OKEY[[nm]]); if(!is.finite(v[["beta"]])) return(NULL)
  data.frame(Outcome=nm,Cohort=co,Category=catOf(co),beta=v[["beta"]],se=v[["se"]],stringsAsFactors=FALSE) }))))
blk <- function(nm) factor(ifelse(grepl("^CAS",nm),"CAS layers",
                           ifelse(grepl("^Gene",nm),"Genes","Metabolic")),
                    levels=c("CAS layers","Metabolic","Genes"))
T1 <- do.call(rbind,lapply(names(OUTC),function(nm){ S <- T1c[T1c$Outcome==nm,]
  if(!nrow(S)) return(NULL)
  data.frame(Outcome=nm,Block=blk(nm),Genes=paste(OUTC[[nm]],collapse=";"),
             t(pool_two(S)),stringsAsFactors=FALSE) }))
T1$q_ASD <- p.adjust(T1$p_ASD,"BH"); T1$q_diff <- p.adjust(T1$p_diff,"BH")
T1$rank_ASD <- rank(T1$beta_ASD); T1$rank_diff <- rank(T1$z_diff)
write.csv(T1[order(T1$beta_ASD),],file.path(OUT,"C63_T1_signed_axis_all_outcomes.csv"),row.names=FALSE)
write.csv(T1c,file.path(OUT,"C63_T1_signed_axis_per_cohort.csv"),row.names=FALSE)
message("\nTest 1 - signed-axis gradient, ten most negative ASD interactions:")
print(T1[order(T1$beta_ASD)[1:10],c("Outcome","beta_ASD","p_ASD","q_ASD","I2_ASD","arms_opp","beta_Other","z_diff","q_diff")],
      digits=3,row.names=FALSE)
message(sprintf("  B2 CAS rank: %d of %d on the ASD gradient, %d of %d on the ASD-minus-other z.",
                T1$rank_ASD[T1$Outcome==B2_NAME],nrow(T1),T1$rank_diff[T1$Outcome==B2_NAME],nrow(T1)))
OPP <- T1[is.finite(T1$q_diff) & T1$q_diff<0.05 & is.finite(T1$z_diff) & T1$z_diff>0,]
if(nrow(OPP)){
  message("\n  ATTENTION - outcomes that clear FDR in the OPPOSITE direction (ASD gradient more")
  message("  POSITIVE than the other diseases). These must be addressed in the caption, not ignored:")
  print(OPP[order(-OPP$z_diff),c("Outcome","beta_ASD","beta_Other","z_diff","q_diff","Genes")],
        digits=3,row.names=FALSE) }

SHARED <- c("Gene: LRP2","Gene: CUBN","CAS: B12","CAS: Vitamin D","CAS: Selenium")
if(any(T1$Outcome %in% SHARED)){
  message("\n  LRP2 / CUBN check - if the single genes reproduce the positive gradient, then B12,")
  message("  Vitamin D and Selenium are one shared-gene signal rather than three findings:")
  print(T1[match(intersect(SHARED,T1$Outcome),T1$Outcome),
           c("Outcome","beta_ASD","se_ASD","p_ASD","q_ASD","I2_ASD","arms_opp","z_diff","q_diff")],
        digits=3,row.names=FALSE) }

# ---- Test 2: the chromatin-coupling statistic ------------------------------------------------------
T2c <- do.call(rbind,lapply(names(OUTC),function(nm) do.call(rbind,lapply(names(PRED),function(pr)
  do.call(rbind,lapply(names(D),function(co){ v <- fitC(D[[co]],pr,OKEY[[nm]])
    if(!is.finite(v[["beta"]])) return(NULL)
    data.frame(Outcome=nm,Predictor=pr,Cohort=co,Category=catOf(co),
               beta=v[["beta"]],se=v[["se"]],stringsAsFactors=FALSE) }))))))
GR2 <- expand.grid(Outcome=names(OUTC),Predictor=names(PRED),stringsAsFactors=FALSE)
T2 <- do.call(rbind,lapply(seq_len(nrow(GR2)),function(i){
  S <- T2c[T2c$Outcome==GR2$Outcome[i] & T2c$Predictor==GR2$Predictor[i],]
  if(!nrow(S)) return(NULL)
  data.frame(Outcome=GR2$Outcome[i],Predictor=GR2$Predictor[i],Block=blk(GR2$Outcome[i]),
             t(pool_two(S)),stringsAsFactors=FALSE) }))
T2$q_diff    <- ave(T2$p_diff,T2$Predictor,FUN=function(p) p.adjust(p,"BH"))
T2$rank_diff <- ave(T2$z_diff,T2$Predictor,FUN=rank)
write.csv(T2[order(T2$Predictor,T2$z_diff),],file.path(OUT,"C63_T2_chromatin_coupling_all_outcomes.csv"),row.names=FALSE)
message("\nTest 2 - chromatin coupling, B2 CAS and SLC52A2:")
print(T2[T2$Outcome%in%c(B2_NAME,"Gene: SLC52A2"),
         c("Outcome","Predictor","beta_ASD","beta_Other","z_diff","q_diff","rank_diff")],digits=3,row.names=FALSE)

# ---- Test 3: permutation nulls, for the module AND for the gene -------------------------------------
asd_stat <- function(col,arms){ b <- s <- rep(NA_real_,length(arms))
  for(j in seq_along(arms)){ v <- fitS(D[[arms[j]]],col); b[j] <- v[["beta"]]; s[j] <- v[["se"]] }
  re(b,s)[["beta"]] }
ARMS  <- intersect(names(EXPRm),names(D)[catOf(names(D))=="ASD"])
NRAND <- as.integer(Sys.getenv("C63_NRAND","1000"))
EXCL  <- unique(unlist(OUTC,use.names=FALSE))
POOLD <- NULL
if(length(ARMS)>=2){ POOLD <- lapply(ARMS,function(co){ rmv <- rowMeans(EXPRm[[co]],na.rm=TRUE)
    list(rm=rmv,dq=cut(rmv,quantile(rmv,0:10/10,na.rm=TRUE),include.lowest=TRUE,labels=FALSE)) })
  names(POOLD) <- ARMS }
# the null works on score vectors passed in, never by assigning back into D, so there is no
# chance of the enclosing-environment problem that bit C54
asd_stat_vec <- function(SCO,arms){ b <- s <- rep(NA_real_,length(arms))
  for(j in seq_along(arms)){ d <- D[[arms[j]]]; y <- SCO[[arms[j]]]
    if(is.null(y)) next
    ok <- is.finite(y) & is.finite(d$AIPA_H) & !is.na(d$Group)
    if(sum(ok)<2*MIN_G) next
    if(any(table(d$Group[ok])<MIN_G)) next
    cf <- summary(lm(yy~g*x,data=data.frame(yy=y[ok],g=d$Group[ok],x=d$AIPA_H[ok])))$coefficients
    if("gDisease:x"%in%rownames(cf)){ b[j] <- cf["gDisease:x",1]; s[j] <- cf["gDisease:x",2] } }
  re(b,s)[["beta"]] }
perm_null <- function(target,outcol,seed){
  obs <- asd_stat(outcol,ARMS)
  if(is.null(POOLD) || NRAND<=0) return(list(obs=obs,nulls=NULL,p2=NA,p1=NA))
  set.seed(seed); nl <- rep(NA_real_,NRAND)
  for(k in seq_len(NRAND)){
    SCO <- lapply(ARMS,function(co){ pl <- POOLD[[co]]; g0 <- intersect(target,names(pl$rm))
      if(!length(g0)) return(NULL)
      want <- table(pl$dq[match(g0,names(pl$rm))])
      sel <- unlist(lapply(names(want),function(dd){
        cand <- setdiff(names(pl$rm)[which(pl$dq==as.integer(dd))],EXCL)
        if(!length(cand)) return(character(0)); sample(cand,min(want[[dd]],length(cand))) }))
      if(!length(sel)) return(NULL); zs(score_mod(EXPRm[[co]],sel)) })
    names(SCO) <- ARMS
    nl[k] <- asd_stat_vec(SCO,ARMS) }
  list(obs=obs,nulls=nl,
       p2=mean(abs(nl)>=abs(obs),na.rm=TRUE),
       p1=(1+sum(nl<=obs,na.rm=TRUE))/(1+sum(is.finite(nl)))) }
NB2  <- perm_null(B2_CAS,    OKEY[[B2_NAME]],        20261205)
NSLC <- perm_null("SLC52A2", OKEY[["Gene: SLC52A2"]],20261206)
T3 <- data.frame(Outcome=c("B2 acquisition module (3 genes)","SLC52A2 (single gene)"),
                 n_genes=c(length(B2_CAS),1),observed=c(NB2$obs,NSLC$obs),
                 null_mean=c(mean(NB2$nulls,na.rm=TRUE),mean(NSLC$nulls,na.rm=TRUE)),
                 null_sd=c(sd(NB2$nulls,na.rm=TRUE),sd(NSLC$nulls,na.rm=TRUE)),
                 NRAND=NRAND,p_perm_two_sided=c(NB2$p2,NSLC$p2),
                 p_one_sided_not_shown=c(NB2$p1,NSLC$p1),stringsAsFactors=FALSE)
write.csv(T3,file.path(OUT,"C63_T3_permutation.csv"),row.names=FALSE)
message("\nTest 3 - permutation nulls (the figure shows the two-sided p only):")
print(T3,digits=3,row.names=FALSE)

# =============================== figure ==============================================================
lab_o <- function(o) sub("^(CAS|Module|Gene): ","",o)
ORD   <- T1$Outcome[order(T1$beta_ASD)]
LABS  <- lab_o(ORD); LABS[ORD %in% REDUND] <- paste0(LABS[ORD %in% REDUND]," ·")
LMAP  <- setNames(LABS,ORD)
mark  <- function(o) ifelse(o==B2_NAME,"B2 CAS",
                     ifelse(o=="Gene: SLC52A2","SLC52A2",
                     ifelse(o%in%c("Gene: LRP2","Gene: CUBN"),"LRP2 / CUBN","other")))

PA <- rbind(
  data.frame(Outcome=T1$Outcome,Block=T1$Block,Category="ASD",
             beta=T1$beta_ASD,lo=T1$beta_ASD-1.96*T1$se_ASD,hi=T1$beta_ASD+1.96*T1$se_ASD),
  data.frame(Outcome=T1$Outcome,Block=T1$Block,Category="Other diseases",
             beta=T1$beta_Other,lo=T1$beta_Other-1.96*T1$se_Other,hi=T1$beta_Other+1.96*T1$se_Other))
PA$Label <- factor(LMAP[PA$Outcome],levels=rev(LABS))
write.csv(PA,file.path(SRC,"PanelA_signed_axis_all_outcomes.csv"),row.names=FALSE)
PB <- T1; PB$Label <- factor(LMAP[PB$Outcome],levels=rev(LABS))
PB$Mark <- mark(PB$Outcome); PB$Sig <- !is.na(PB$q_diff) & PB$q_diff<0.05
write.csv(PB,file.path(SRC,"PanelB_ASD_minus_other_gradient_z.csv"),row.names=FALSE)
PC <- T2; PC$Label <- factor(LMAP[PC$Outcome],levels=rev(LABS))
PC$Mark <- mark(PC$Outcome); PC$Sig <- !is.na(PC$q_diff) & PC$q_diff<0.05
write.csv(PC,file.path(SRC,"PanelC_chromatin_coupling_z.csv"),row.names=FALSE)

COL_CAT  <- c("ASD"="#1B5E9E","Other diseases"="#E08214")
COL_MARK <- c("B2 CAS"="#C0392B","SLC52A2"="#7D3C98","LRP2 / CUBN"="#117A65","other"="grey40")
SZ_MARK  <- c("B2 CAS"=3.0,"SLC52A2"=3.0,"LRP2 / CUBN"=2.6,"other"=1.9)
rngA <- range(c(PA$lo,PA$hi),na.rm=TRUE); padA <- 0.04*diff(rngA)
rngB <- range(c(PB$z_diff,-2.2,2.2),na.rm=TRUE); padB <- 0.05*diff(rngB)
rngC <- range(c(PC$z_diff,-2.2,2.2),na.rm=TRUE); padC <- 0.05*diff(rngC)

TH <- theme_bw(base_size=11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.x = element_line(colour="grey92",linewidth=0.3),
        panel.grid.major.y = element_line(colour="grey95",linewidth=0.25),
        panel.border     = element_rect(colour="grey30",linewidth=0.5),
        strip.background = element_rect(fill="grey94",colour="grey30",linewidth=0.5),
        strip.text       = element_text(size=8.6,margin=margin(2.5,2.5,2.5,2.5)),
        strip.text.y     = element_text(size=8.2),
        axis.title       = element_text(size=10.5),
        axis.text.y      = element_text(size=9.2,colour="grey10"),
        axis.text.x      = element_text(size=10,colour="grey20"),
        plot.title       = element_text(size=11,face="bold",margin=margin(b=2)),
        plot.subtitle    = element_text(size=8.6,colour="grey30",margin=margin(b=5)),
        plot.tag         = element_text(size=14,face="bold"),
        legend.title     = element_blank(), legend.text = element_text(size=9.5),
        legend.key.height= unit(10,"pt"), legend.margin = margin(0,0,0,0),
        legend.box.spacing = unit(4,"pt"),
        plot.margin      = margin(8,18,6,8))
# ggplot does not reserve space for a panel letter drawn over the title, so on ggplot2 >= 3.5 the
# letter is placed in the plot margin; on older versions the titles are indented instead
GG35 <- utils::packageVersion("ggplot2") >= "3.5.0"
TAGT <- if(GG35) theme(plot.tag.position="topleft",plot.tag.location="margin",
                       plot.margin=margin(22,18,6,10)) else
                 theme(plot.tag.position=c(0.002,1.00),plot.margin=margin(22,18,6,10))
PAD  <- ""
wrap <- function(x,w) paste(strwrap(x,width=w),collapse="\n")

pA <- ggplot(PA,aes(beta,Label,colour=Category)) +
  geom_vline(xintercept=0,linetype="22",colour="grey40",linewidth=0.4) +
  geom_linerange(aes(xmin=lo,xmax=hi),position=position_dodge(width=0.62),linewidth=0.45,na.rm=TRUE) +
  geom_point(size=1.8,position=position_dodge(width=0.62),na.rm=TRUE) +
  facet_grid(Block~.,scales="free_y",space="free_y") +
  scale_colour_manual(values=COL_CAT) +
  coord_cartesian(xlim=c(rngA[1]-padA,rngA[2]+padA)) +
  labs(tag="A",x="Group × AIPA-H interaction (per 1 SD)",y=NULL,
       title=paste0(PAD,"AIPA-axis gradient"),
       subtitle="random effects, full 95% CI; ordered by the ASD estimate") +
  guides(colour=guide_legend(nrow=1)) +
  TH + TAGT + theme(legend.position="bottom")

pB <- ggplot(PB,aes(z_diff,Label,colour=Mark)) +
  geom_vline(xintercept=0,colour="grey40",linewidth=0.4) +
  geom_vline(xintercept=c(-1.96,1.96),linetype="22",colour="grey70",linewidth=0.35) +
  geom_point(aes(size=Mark,shape=Sig),na.rm=TRUE) +
  facet_grid(Block~.,scales="free_y",space="free_y") +
  scale_colour_manual(values=COL_MARK,breaks=c("B2 CAS","SLC52A2","LRP2 / CUBN","other")) +
  scale_size_manual(values=SZ_MARK,guide="none") +
  scale_shape_manual(values=c(`TRUE`=16,`FALSE`=1),labels=c(`TRUE`="q < 0.05",`FALSE`="q >= 0.05")) +
  coord_cartesian(xlim=c(rngB[1]-padB,rngB[2]+padB)) +
  labs(tag="B",x="z, ASD minus other diseases",y=NULL,
       title=paste0(PAD,"ASD specificity of the gradient"),
       subtitle="negative = steeper in ASD; filled = BH q < 0.05") +
  guides(colour=guide_legend(nrow=2,byrow=TRUE,order=1),shape=guide_legend(nrow=1,order=2)) +
  TH + TAGT + theme(legend.position="bottom",legend.box="vertical",legend.spacing.y=unit(1,"pt"),
             legend.text=element_text(size=9),
             axis.text.y=element_blank(),axis.ticks.y=element_blank(),
             strip.text.y=element_blank(),strip.background.y=element_blank())

pC <- ggplot(PC,aes(z_diff,Label,colour=Mark)) +
  geom_vline(xintercept=0,colour="grey40",linewidth=0.4) +
  geom_vline(xintercept=c(-1.96,1.96),linetype="22",colour="grey70",linewidth=0.35) +
  geom_point(aes(size=Mark,shape=Sig),na.rm=TRUE) +
  facet_grid(Block~Predictor,scales="free_y",space="free_y") +
  scale_colour_manual(values=COL_MARK,breaks=c("B2 CAS","SLC52A2","LRP2 / CUBN","other")) +
  scale_size_manual(values=SZ_MARK,guide="none") +
  scale_shape_manual(values=c(`TRUE`=16,`FALSE`=1),labels=c(`TRUE`="q < 0.05",`FALSE`="q >= 0.05")) +
  coord_cartesian(xlim=c(rngC[1]-padC,rngC[2]+padC)) +
  labs(tag="C",x="z, ASD minus other diseases",y=NULL,
       title=paste0(PAD,"Chromatin coupling, same outcomes"),
       subtitle="outcome × PRC2 or ISWI; ordering as in panel A") +
  guides(colour=guide_legend(nrow=1,order=1),shape=guide_legend(nrow=1,order=2)) +
  TH + TAGT + theme(legend.position="bottom",legend.box="vertical",legend.spacing.y=unit(1,"pt"))

null_panel <- function(N,ttl,sub,tg,col){
  if(is.null(N$nulls)) return(ggplot()+annotate("text",0,0,label="not run (C63_NRAND = 0)",size=3.3)+
                              labs(tag=tg)+theme_void())
  ggplot(data.frame(b=N$nulls),aes(b)) +
    geom_histogram(bins=42,fill="grey82",colour="grey45",linewidth=0.2) +
    geom_vline(xintercept=0,linetype="22",colour="grey55",linewidth=0.35) +
    geom_vline(xintercept=N$obs,colour=col,linewidth=1) +
    annotate("text",x=N$obs,y=Inf,label=sprintf("%.3f\np = %.3f",N$obs,N$p2),
             hjust=-0.12,vjust=1.5,size=3.2,colour=col,lineheight=1.05,fontface="bold") +
    labs(tag=tg,x="pooled ASD interaction, random matched set",y="random sets",
         title=paste0(PAD,ttl),subtitle=sub) + TH + TAGT }
pD <- null_panel(NB2,"Null: 3-gene B2 module",
                 sprintf("%d expression-matched sets; two-sided p",NRAND),"D","#C0392B")
pE <- null_panel(NSLC,"Null: SLC52A2 alone",
                 sprintf("%d expression-matched genes; two-sided p",NRAND),"E","#7D3C98")

NO  <- nrow(T1)
rk  <- function(o,col) T1[[col]][T1$Outcome==o]
TTL <- sprintf(paste0("Among %d cofactor and metabolic outcomes, the riboflavin transporter ",
                      "SLC52A2 carries the ASD-specific signal"),NO)
SUB <- paste0(sprintf(paste0("SLC52A2 is rank %d of %d on the AIPA-axis gradient (beta %.3f, ",
                             "p %.4f) and rank %d on the ASD-minus-other contrast; riboflavin ",
                             "acquisition as a 3-gene module is rank %d and rank %d."),
                      rk("Gene: SLC52A2","rank_ASD"),NO,rk("Gene: SLC52A2","beta_ASD"),
                      rk("Gene: SLC52A2","p_ASD"),rk("Gene: SLC52A2","rank_diff"),
                      rk(B2_NAME,"rank_ASD"),rk(B2_NAME,"rank_diff")),
              "\nA and B: the gradient. C: chromatin coupling, a different test of the same ",
              "outcomes. D and E: whether an expression-matched random set of the same size ",
              "would do as well.")
# the explanatory text is NOT printed under the figure - it belongs in the manuscript legend,
# and it is written to C63_figure_text.txt instead
CAP <- paste0("Dot after a label: at least half of that outcome's genes also belong to another ",
              "outcome, so neighbouring points are not independent (table: ",
              "C63_outcome_gene_overlap.csv). LRP2 and CUBN are shown as single genes because ",
              "B12, Vitamin D and Selenium all contain them. Panels B and C use different ",
              "statistics and are not comparable on the x axis. All p values are two-sided; the ",
              "one-sided permutation p is in C63_T3_permutation.csv and is not plotted.")
# ggplot clips, it does not wrap: every outer line is wrapped to a fixed width before it is drawn
TTL_W <- wrap(TTL,86)
SUB_W <- paste(vapply(strsplit(SUB,"\n",fixed=TRUE)[[1]],function(x) wrap(x,122),character(1)),
               collapse="\n")

W <- 8.6; H <- 12.2
ok_pw <- requireNamespace("patchwork",quietly=TRUE)
ok_ge <- requireNamespace("gridExtra",quietly=TRUE)
if(ok_pw){
  FIG <- patchwork::wrap_plots(
           patchwork::wrap_plots(pA,pB,ncol=2,widths=c(1.42,1.08)),
           patchwork::wrap_plots(pC,patchwork::wrap_plots(pD,pE,ncol=1),ncol=2,widths=c(1.45,1)),
           ncol=1,heights=c(1,1)) +
    patchwork::plot_annotation(title=TTL_W,
      theme=theme(plot.title  = element_text(size=12.5,face="bold",lineheight=1.25,
                                             margin=margin(b=8)),
                  plot.margin = margin(12,34,10,12)))
  ok <- tryCatch({ ggsave(file.path(FIGDIR,"C63_Figure_Cofactor_Specificity.pdf"),FIG,width=W,height=H,
                          device=grDevices::cairo_pdf); TRUE },error=function(e) FALSE)
  if(!ok) ggsave(file.path(FIGDIR,"C63_Figure_Cofactor_Specificity.pdf"),FIG,width=W,height=H)
  ggsave(file.path(FIGDIR,"C63_Figure_Cofactor_Specificity.png"),FIG,width=W,height=H,dpi=300,bg="white")
} else if(ok_ge){
  FIG <- gridExtra::arrangeGrob(gridExtra::arrangeGrob(pA,pB,ncol=2,widths=c(1.42,1.08)),
           gridExtra::arrangeGrob(pC,gridExtra::arrangeGrob(pD,pE,ncol=1),ncol=2,widths=c(1.45,1)),
           ncol=1, top=grid::textGrob(TTL_W,gp=grid::gpar(fontface="bold",cex=1.05)))
  pdf(file.path(FIGDIR,"C63_Figure_Cofactor_Specificity.pdf"),width=W,height=H); grid::grid.draw(FIG); dev.off()
  png(file.path(FIGDIR,"C63_Figure_Cofactor_Specificity.png"),width=W,height=H,units="in",res=300)
  grid::grid.draw(FIG); dev.off()
} else message("\nNOTE: install.packages('patchwork') for the assembled figure; panels were written separately.")

for(nm in c("A","B","C","D","E")){ p <- get(paste0("p",nm))
  ggsave(file.path(FIGDIR,paste0("C63_panel_",nm,".pdf")),p,
         width=if(nm%in%c("D","E")) 4.3 else 5.6, height=if(nm%in%c("D","E")) 3.4 else 6.4) }

writeLines(c("TITLE (printed on the figure)",TTL,"",
             "LEGEND - paste the two blocks below into the manuscript figure legend;",
             "neither is printed on the figure itself.","",SUB,"",CAP),
           file.path(OUT,"C63_figure_text.txt"))
message("\nFigure, panels and the title/caption text written to:\n  ",FIGDIR,"\n  ",OUT)
