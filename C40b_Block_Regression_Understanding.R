# =============================================================================
# C40b: same as C40 with ~35% larger text in all panels.
# C40: linear regression view of the model at block level (replaces the GAM views of C38).
# For understanding / supplement. Reads your C30 outputs (Input_paths.csv,
# Predictor_genes.csv, Child_predictions.csv). Child level, GSE18123 (GPL570 + GPL6244).
#
# Block score = PC1 of the block's module scores within cohort, oriented so that a higher
# score means higher mean module expression (PC1 sign is otherwise arbitrary). CAS and block
# scores are z-scored within cohort, so betas are standardized and cohorts can be pooled.
# This is a simplified, interpretable version of the ridge model (one score per block).
#
#   A  Univariate: R2 of each block alone (linear regression only)
#   B  Relative importance: LMG / Shapley decomposition of the multivariable R2 into the
#      share carried by each block (averaged over all 64 orders of entry), plus in-sample
#      R2 and leave-one-child-out R2 of the six-block regression
#   C  Multivariable standardized betas (all six blocks together); * = HC3 95% CI excludes 0
#   D  Interaction block x ASD: does the block-CAS slope differ between ASD and controls?
#      beta of block:ASD (HC3), BH-FDR across all cofactor x block tests; * = q < 0.05
#   E  Collinearity: correlation between block scores and VIF (why betas and univariate R2 differ)
# Run: source(file.choose())
# =============================================================================
suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
ROOT <- path.expand(Sys.getenv("TAO_ROOT","~/Desktop/TAO"))
IN  <- file.path(ROOT,"Inflammasome_IL18_CAS_v2","C30_PreFinal_CAS")
OUT <- file.path(ROOT,"Inflammasome_IL18_CAS_v2","C40b_Block_Regression")
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
ARMS_USE <- c("GPL570","GPL6244"); FINAL <- "M_RNA_CHROM"
BLOCKS <- c("Cells","Inflam","TAO","Chromatin","RNA","ChromAdd")
BLAB <- c(Cells="Cells",Inflam="Inflammation",TAO="TAO energy",Chromatin="Chromatin",RNA="RNA sensing",ChromAdd="Chromatin completion")
for(f in c("Input_paths.csv","Predictor_genes.csv","Child_predictions.csv")) if(!file.exists(file.path(IN,f))) stop("Missing ",f," in ",IN)
zs <- function(v){ s<-sd(v,na.rm=TRUE); if(!is.finite(s)||s<1e-12) rep(NA_real_,length(v)) else (v-mean(v,na.rm=TRUE))/s }
short <- function(x) sub("Vitamin ","",sub(" \\(.*\\)","",x))
write_tab <- function(x,n) write.csv(x,file.path(OUT,paste0(n,".csv")),row.names=FALSE)

# ---- data ----------------------------------------------------------------------
message("Reading Child_predictions.csv ...")
CP <- read.csv(file.path(IN,"Child_predictions.csv"),stringsAsFactors=FALSE)
CP <- CP[CP$Validation=="Primary" & CP$Model==FINAL & CP$Arm%in%ARMS_USE,c("Arm","Pole","Sample","Group","Cofactor","Observed")]
paths <- read.csv(file.path(IN,"Input_paths.csv"),stringsAsFactors=FALSE)
PG <- read.csv(file.path(IN,"Predictor_genes.csv"),stringsAsFactors=FALSE); PG <- PG[PG$Block%in%BLOCKS,]
BS <- list()
for(a in ARMS_USE){
  G <- as.matrix(readRDS(paths$Expression[paths$Arm==a][1])); rownames(G) <- toupper(trimws(rownames(G))); G <- G[!duplicated(rownames(G)),,drop=FALSE]
  smp <- unique(CP$Sample[CP$Arm==a]); G <- G[,smp,drop=FALSE]; storage.mode(G) <- "double"
  pg <- PG[PG$Arm==a,]; out <- data.frame(Arm=a,Sample=smp)
  for(b in BLOCKS){
    mm <- unique(pg$Module[pg$Block==b])
    M <- sapply(mm,function(m){ gs<-intersect(pg$Gene[pg$Module==m],rownames(G)); if(!length(gs)) return(rep(NA_real_,ncol(G)))
      Z<-t(apply(G[gs,,drop=FALSE],1,zs)); if(length(gs)==1) Z<-matrix(Z,1); zs(colMeans(Z,na.rm=TRUE)) })
    M <- as.matrix(M); M <- M[,colSums(is.finite(M))==nrow(M),drop=FALSE]
    out[[b]] <- if(ncol(M)>=2){ p<-prcomp(M,center=TRUE,scale.=TRUE)$x[,1]; if(cor(p,rowMeans(M))<0) p<- -p; zs(p) } else if(ncol(M)==1) zs(M[,1]) else NA_real_
  }
  BS[[a]] <- out
}
BS <- do.call(rbind,BS)
CP$y <- ave(CP$Observed,CP$Arm,CP$Cofactor,FUN=zs)
D <- merge(CP,BS,by=c("Arm","Sample")); D$ASD <- as.integer(D$Group=="ASD")
COF <- unique(D$Cofactor)

# ---- helpers ------------------------------------------------------------------------
hc3 <- function(fit){ X<-model.matrix(fit); e<-residuals(fit); h<-hatvalues(fit); B<-solve(crossprod(X)); B%*%crossprod(X*(e/(1-h)))%*%B }
r2 <- function(y,X) if(!ncol(X)) 0 else summary(lm(y~X))$r.squared
lmg <- function(y,X){ k<-ncol(X); nm<-colnames(X); sh<-setNames(numeric(k),nm)
  subsets <- lapply(0:(2^k-1),function(i) which(bitwAnd(i,2^(0:(k-1)))>0)); R <- sapply(subsets,function(s) r2(y,X[,s,drop=FALSE]))
  key <- sapply(subsets,function(s) paste(s,collapse=","))
  for(j in seq_len(k)) for(i in seq_along(subsets)){ s<-subsets[[i]]; if(j%in%s) next
    w <- factorial(length(s))*factorial(k-length(s)-1)/factorial(k)
    sh[j] <- sh[j] + w*(R[match(paste(sort(c(s,j)),collapse=","),key)]-R[i]) }
  sh }
loocv_r2 <- function(y,X){ X1<-cbind(1,X); H<-X1%*%solve(crossprod(X1))%*%t(X1); e<-(y-H%*%y)/(1-diag(H)); 1-sum(e^2)/sum((y-mean(y))^2) }

UNI <- MUL <- IMP <- INT <- FIT <- list()
for(cf in COF){
  z <- D[D$Cofactor==cf,]; z <- z[complete.cases(z[,c("y",BLOCKS)]),]; X <- as.matrix(z[,BLOCKS])
  for(b in BLOCKS){ f<-lm(z$y~z[[b]]); s<-summary(f)$coefficients
    UNI[[length(UNI)+1L]] <- data.frame(Cofactor=cf,Block=b,beta=s[2,1],p=s[2,4],R2=summary(f)$r.squared) }
  f <- lm(z$y~X); V <- hc3(f); be <- coef(f)[-1]; se <- sqrt(diag(V))[-1]
  MUL[[length(MUL)+1L]] <- data.frame(Cofactor=cf,Block=BLOCKS,beta=unname(be),se_HC3=unname(se),lo=unname(be-1.96*se),hi=unname(be+1.96*se),p=unname(2*pnorm(-abs(be/se))))
  sh <- lmg(z$y,X); IMP[[length(IMP)+1L]] <- data.frame(Cofactor=cf,Block=BLOCKS,LMG_R2=unname(sh),Share=unname(sh/sum(sh)))
  FIT[[length(FIT)+1L]] <- data.frame(Cofactor=cf,n=nrow(z),R2_in_sample=summary(f)$r.squared,R2_adj=summary(f)$adj.r.squared,R2_LOOCV=loocv_r2(z$y,X))
  for(b in BLOCKS){ fi <- lm(y~x*ASD,data=data.frame(y=z$y,x=z[[b]],ASD=z$ASD)); Vi <- hc3(fi); k <- "x:ASD"
    bi <- coef(fi)[k]; si <- sqrt(Vi[k,k]); sl_c <- coef(fi)["x"]; sl_a <- sl_c+bi
    INT[[length(INT)+1L]] <- data.frame(Cofactor=cf,Block=b,slope_controls=unname(sl_c),slope_ASD=unname(sl_a),beta_interaction=unname(bi),se_HC3=si,p=2*pnorm(-abs(bi/si))) }
}
UNI<-do.call(rbind,UNI); MUL<-do.call(rbind,MUL); IMP<-do.call(rbind,IMP); INT<-do.call(rbind,INT); FIT<-do.call(rbind,FIT)
INT$q <- p.adjust(INT$p,"BH"); MUL$q <- p.adjust(MUL$p,"BH")
CORB <- cor(BS[,BLOCKS],use="pairwise.complete.obs"); VIF <- data.frame(Block=BLOCKS,VIF=diag(solve(CORB)))
write_tab(UNI,"A_univariate"); write_tab(IMP,"B_relative_importance_LMG"); write_tab(FIT,"B_model_fit"); write_tab(MUL,"C_multivariable_betas")
write_tab(INT,"D_interaction_block_x_ASD"); write_tab(data.frame(Block=rownames(CORB),CORB,check.names=FALSE),"E_block_correlations"); write_tab(VIF,"E_VIF")

# ---- figure ----------------------------------------------------------------------
th <- theme_bw(base_size=16)+theme(panel.grid.minor=element_blank(),plot.title=element_text(face="bold",size=18),plot.subtitle=element_text(colour="grey35",size=13.5),strip.text=element_text(size=15),legend.text=element_text(size=15),legend.title=element_text(size=15),legend.key.size=unit(0.9,"cm"))
ord <- FIT$Cofactor[order(-FIT$R2_LOOCV)]; cl <- function(x) factor(short(x),short(ord))
BCOL <- c(Cells="#8c8c8c",Inflam="#f47230",TAO="#f2a600",Chromatin="#00b894",RNA="#6a4ce2",ChromAdd="#257de0")
fb <- function(x) factor(x,BLOCKS,labels=BLAB[BLOCKS])
UNI$Cof<-cl(UNI$Cofactor); UNI$Blk<-fb(UNI$Block)
pA <- ggplot(UNI,aes(Blk,R2,fill=Block))+geom_col(width=.7)+facet_wrap(~Cof,ncol=6)+scale_fill_manual(values=BCOL,guide="none")+th+
  theme(axis.text.x=element_text(angle=45,hjust=1,size=11))+labs(title="A  One block alone: linear R2 (child level, GSE18123)",subtitle="Block score = PC1 of its modules; cofactors ordered by cross-validated R2 of the six-block model",x=NULL,y="R2")
IMP$Cof<-cl(IMP$Cofactor); IMP$Blk<-fb(IMP$Block); FITp<-FIT; FITp$Cof<-cl(FITp$Cofactor)
pB <- ggplot(IMP,aes(Cof,LMG_R2,fill=Blk))+geom_col(width=.75)+geom_point(data=FITp,aes(Cof,R2_LOOCV),inherit.aes=FALSE,shape=23,size=3.6,fill="white")+
  scale_fill_manual(values=setNames(BCOL,BLAB[BLOCKS]))+th+theme(axis.text.x=element_text(angle=45,hjust=1),legend.position="right")+
  labs(title="B  Relative importance (LMG): who carries the explained variance?",subtitle="Bar = in-sample R2 of the six-block regression split by block; diamond = leave-one-child-out R2",x=NULL,y="R2",fill=NULL)
MUL$Cof<-cl(MUL$Cofactor); MUL$Blk<-fb(MUL$Block); MUL$star<-ifelse(MUL$lo>0|MUL$hi<0,"*","")
pC <- ggplot(MUL,aes(Blk,Cof,fill=beta))+geom_tile(colour="white")+geom_text(aes(label=paste0(sprintf("%.2f",beta),star)),size=4.1)+
  scale_fill_gradient2(low="#B45432",mid="white",high="#24588D",limits=c(-.8,.8),oob=scales::squish)+th+theme(panel.grid=element_blank(),axis.text.x=element_text(angle=30,hjust=1))+
  labs(title="C  Multivariable standardized betas",subtitle="All six blocks together; * = HC3 95% CI excludes 0",x=NULL,y=NULL,fill="beta")
INT$Cof<-cl(INT$Cofactor); INT$Blk<-fb(INT$Block); INT$star<-ifelse(INT$q<.05,"*",ifelse(INT$p<.05,"'",""))
pD <- ggplot(INT,aes(Blk,Cof,fill=beta_interaction))+geom_tile(colour="white")+geom_text(aes(label=paste0(sprintf("%.2f",beta_interaction),star)),size=4.1)+
  scale_fill_gradient2(low="#B45432",mid="white",high="#24588D",limits=c(-.8,.8),oob=scales::squish)+th+theme(panel.grid=element_blank(),axis.text.x=element_text(angle=30,hjust=1))+
  labs(title="D  Interaction block x ASD (slope in ASD minus slope in controls)",subtitle="Univariate block model with interaction; * = BH-FDR q < 0.05, ' = p < 0.05 unadjusted",x=NULL,y=NULL,fill="beta")
CL <- as.data.frame(as.table(CORB)); CL$Var1<-fb(as.character(CL$Var1)); CL$Var2<-fb(as.character(CL$Var2))
pE <- ggplot(CL,aes(Var1,Var2,fill=Freq))+geom_tile(colour="white")+geom_text(aes(label=sprintf("%.2f",Freq)),size=4.4)+
  scale_fill_gradient2(low="#B45432",mid="white",high="#24588D",limits=c(-1,1))+th+theme(panel.grid=element_blank(),axis.text.x=element_text(angle=30,hjust=1))+
  labs(title="E  Correlation between block scores",subtitle=paste0("VIF: ",paste(sprintf("%s %.1f",BLAB[VIF$Block],VIF$VIF),collapse=", ")),x=NULL,y=NULL,fill="r")
fig <- pA/pB/((pC|pD)+plot_layout(widths=c(1,1)))/(pE|plot_spacer())+plot_layout(heights=c(1.3,.8,1.25,.75))
ggsave(file.path(OUT,"C40b_Block_Regression.png"),fig,width=18,height=29,dpi=300,bg="white")
ggsave(file.path(OUT,"C40b_Block_Regression.pdf"),fig,width=18,height=29,bg="white")
writeLines(c("C40b block-level linear regression (understanding / supplement). GSE18123, child level, z within cohort.",
 "Betas and R2 in-sample except R2_LOOCV. Block score = oriented PC1 of module scores (simplified version of the ridge model)."),file.path(OUT,"README.txt"))
message("C40b written to ",OUT)
