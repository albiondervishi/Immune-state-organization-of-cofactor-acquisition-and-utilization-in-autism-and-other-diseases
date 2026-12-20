# =============================================================================
# C38: univariate views of the C30 final model, FOR UNDERSTANDING ONLY (not manuscript).
# Reads your C30 outputs (Input_paths.csv, Predictor_genes.csv, Child_predictions.csv).
# Child level, ASD = GSE18123 (GPL570 + GPL6244) by default; set ARMS_USE to change.
#   U1  observed vs out-of-fold predicted CAS per cofactor (the model itself, per child)
#   U2  univariate r: every predictor module vs every CAS cofactor (heatmap)
#   U3  top three modules for B2, B3, B9, B12: scatter + linear fit + GAM
#   U4  one block at a time (block score = PC1 of its modules): R2 linear and GAM
# r = Pearson; R2_lm = r^2 (in-sample); GAM = mgcv s(x, k = 4), deviance explained
# (in-sample, so it is an upper bound); R2_oof (U1 only) = 1 - SSE/SST of the
# leave-one-child-out prediction. Scores and CAS are z-scored within cohort before
# pooling, so platform offsets do not create correlations.
# Run: source(file.choose())
# =============================================================================
suppressPackageStartupMessages({library(ggplot2);library(patchwork);library(mgcv)})
ROOT <- path.expand(Sys.getenv("TAO_ROOT","~/Desktop/TAO"))
IN  <- file.path(ROOT,"Inflammasome_IL18_CAS_v2","C30_PreFinal_CAS")
OUT <- file.path(ROOT,"Inflammasome_IL18_CAS_v2","C38_Univariate_Understanding")
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
ARMS_USE <- c("GPL570","GPL6244"); FINAL <- "M_RNA_CHROM"
FOCUS <- c("Vitamin B2 (Riboflavin)","Vitamin B3 / NAD","Vitamin B9 (Folate)","Vitamin B12")
BLOCKS <- c("Cells","Inflam","TAO","Chromatin","RNA","ChromAdd")
for(f in c("Input_paths.csv","Predictor_genes.csv","Child_predictions.csv")) if(!file.exists(file.path(IN,f))) stop("Missing ",f," in ",IN,"; run C30b first.")
zs <- function(v){ s<-sd(v,na.rm=TRUE); if(!is.finite(s)||s<1e-12) rep(NA_real_,length(v)) else (v-mean(v,na.rm=TRUE))/s }
stat <- function(x,y){ ok<-is.finite(x)&is.finite(y); x<-x[ok]; y<-y[ok]; if(length(x)<10||sd(x)<1e-12) return(c(n=length(x),r=NA,R2_lm=NA,GAM_dev=NA,GAM_edf=NA))
  r<-cor(x,y); g<-tryCatch(gam(y~s(x,k=4),method="REML"),error=function(e) NULL)
  c(n=length(x),r=r,R2_lm=r^2,GAM_dev=if(is.null(g)) NA else summary(g)$dev.expl,GAM_edf=if(is.null(g)) NA else sum(g$edf)-1) }
short <- function(x) sub("Vitamin ","",sub(" \\(.*\\)","",x))

# ---- data ----------------------------------------------------------------------
message("Reading Child_predictions.csv (large file) ...")
CP <- read.csv(file.path(IN,"Child_predictions.csv"),stringsAsFactors=FALSE)
CP <- CP[CP$Validation=="Primary" & CP$Model==FINAL & CP$Arm%in%ARMS_USE,c("Arm","Pole","Sample","Group","Cofactor","Observed","Predicted")]
if(!nrow(CP)) stop("No primary final-model rows for ",paste(ARMS_USE,collapse=", "))
paths <- read.csv(file.path(IN,"Input_paths.csv"),stringsAsFactors=FALSE)
PG <- read.csv(file.path(IN,"Predictor_genes.csv"),stringsAsFactors=FALSE); PG <- PG[PG$Block%in%BLOCKS,]
MS <- list()
for(a in ARMS_USE){
  G <- as.matrix(readRDS(paths$Expression[paths$Arm==a][1])); rownames(G) <- toupper(trimws(rownames(G))); G <- G[!duplicated(rownames(G)),,drop=FALSE]
  smp <- unique(CP$Sample[CP$Arm==a]); G <- G[,smp,drop=FALSE]; storage.mode(G) <- "double"
  pg <- PG[PG$Arm==a,]
  sc <- sapply(split(pg$Gene,pg$Module),function(gs){ gs<-intersect(gs,rownames(G)); if(!length(gs)) return(rep(NA_real_,ncol(G)))
    Z<-t(apply(G[gs,,drop=FALSE],1,zs)); if(length(gs)==1) Z<-matrix(Z,1); colMeans(Z,na.rm=TRUE) })
  MS[[a]] <- data.frame(Arm=a,Sample=smp,apply(sc,2,zs),check.names=FALSE)
}
mods <- sort(unique(PG$Module)); MS <- do.call(rbind,lapply(MS,function(d){ for(m in setdiff(mods,names(d))) d[[m]]<-NA_real_; d[,c("Arm","Sample",mods)] }))
CP$Obs_z <- ave(CP$Observed,CP$Arm,CP$Cofactor,FUN=zs); CP$Pred_z <- ave(CP$Predicted,CP$Arm,CP$Cofactor,FUN=zs)
blk <- setNames(sub("__.*","",mods),mods)

# ---- U1: the model per child ---------------------------------------------------------
U1 <- do.call(rbind,lapply(split(CP,CP$Cofactor),function(z){ s<-stat(z$Pred_z,z$Obs_z)
  oof <- do.call(sum,lapply(split(z,z$Arm),function(q) sum((q$Observed-q$Predicted)^2)))/do.call(sum,lapply(split(z,z$Arm),function(q) sum((q$Observed-mean(q$Observed))^2)))
  data.frame(Cofactor=z$Cofactor[1],t(s),R2_oof=1-oof) }))
write.csv(U1,file.path(OUT,"U1_child_level_model_fit.csv"),row.names=FALSE)
lab1 <- transform(U1,txt=sprintf("r = %.2f\nR2 lm = %.2f\nGAM = %.2f\nR2 oof = %.2f",r,R2_lm,GAM_dev,R2_oof),Cof=short(Cofactor))
CP$Cof <- short(CP$Cofactor)
p1 <- ggplot(CP,aes(Pred_z,Obs_z))+geom_point(aes(colour=Group),size=1.4,alpha=.6)+
  geom_smooth(method="lm",se=FALSE,colour="grey20",linewidth=.6,formula=y~x)+
  geom_smooth(method="gam",formula=y~s(x,k=4),se=FALSE,colour="#d55e2c",linewidth=.7,linetype=2)+
  geom_text(data=lab1,aes(x=-Inf,y=Inf,label=txt),hjust=-.05,vjust=1.1,size=2.8,inherit.aes=FALSE)+
  facet_wrap(~Cof,ncol=6)+scale_colour_manual(values=c(ASD="#257de0",Control="grey55"))+theme_bw(base_size=11)+
  labs(title="U1  The model per child: observed vs leave-one-child-out predicted CAS (GSE18123)",
       subtitle="z within cohort. Black = linear, dashed orange = GAM. R2 oof = honest out-of-fold R2; R2 lm and GAM are in-sample.",x="Predicted CAS (z)",y="Observed CAS (z)",colour=NULL)
ggsave(file.path(OUT,"U1_child_level_model_fit.png"),p1,width=16,height=9,dpi=300,bg="white")

# ---- U2: univariate r heatmap ------------------------------------------------------
X <- merge(CP[,c("Arm","Sample","Group","Cofactor","Cof","Obs_z")],MS,by=c("Arm","Sample"))
U2 <- do.call(rbind,lapply(split(X,X$Cofactor),function(z) do.call(rbind,lapply(mods,function(m){ s<-stat(z[[m]],z$Obs_z)
  data.frame(Cofactor=z$Cofactor[1],Module=m,Block=blk[[m]],t(s)) }))))
write.csv(U2,file.path(OUT,"U2_univariate_module_vs_CAS.csv"),row.names=FALSE)
H <- U2; H$Cof <- factor(short(H$Cofactor),unique(short(U1$Cofactor))); H$Mod <- sub("^[^_]+__","",H$Module); H$Block <- factor(H$Block,BLOCKS)
p2 <- ggplot(H,aes(Cof,Mod,fill=r))+geom_tile(colour="white")+geom_text(aes(label=ifelse(abs(r)>=.3,sprintf("%.2f",r),"")),size=2.2)+
  facet_grid(Block~.,scales="free_y",space="free_y")+scale_fill_gradient2(low="#B45432",mid="white",high="#24588D",limits=c(-.8,.8),oob=scales::squish)+
  theme_minimal(base_size=10)+theme(axis.text.x=element_text(angle=45,hjust=1),panel.grid=element_blank(),strip.text.y=element_text(angle=0,face="bold"))+
  labs(title="U2  Each predictor module alone vs each CAS cofactor (child level, GSE18123)",subtitle="Pearson r; numbers shown where |r| >= 0.30",x=NULL,y=NULL)
ggsave(file.path(OUT,"U2_univariate_r_heatmap.png"),p2,width=12,height=max(8,length(mods)*.18),dpi=300,bg="white",limitsize=FALSE)

# ---- U3: top modules for the focus cofactors -------------------------------------------
top <- do.call(rbind,lapply(FOCUS,function(cf){ z<-U2[U2$Cofactor==cf & is.finite(U2$r),]; head(z[order(-abs(z$r)),],3) }))
S3 <- do.call(rbind,lapply(seq_len(nrow(top)),function(i){ z<-X[X$Cofactor==top$Cofactor[i],]
  data.frame(Panel=sprintf("%s ~ %s",short(top$Cofactor[i]),sub("__",": ",top$Module[i])),x=z[[top$Module[i]]],y=z$Obs_z,Group=z$Group) }))
S3$Panel <- factor(S3$Panel,unique(S3$Panel))
lab3 <- data.frame(Panel=factor(levels(S3$Panel),levels(S3$Panel)),txt=sprintf("r = %.2f\nR2 lm = %.2f\nGAM = %.2f (edf %.1f)",top$r,top$R2_lm,top$GAM_dev,top$GAM_edf))
p3 <- ggplot(S3,aes(x,y))+geom_point(aes(colour=Group),size=1.5,alpha=.6)+
  geom_smooth(method="lm",se=TRUE,colour="grey20",fill="grey85",linewidth=.6,formula=y~x)+
  geom_smooth(method="gam",formula=y~s(x,k=4),se=FALSE,colour="#d55e2c",linewidth=.8,linetype=2)+
  geom_text(data=lab3,aes(x=-Inf,y=Inf,label=txt),hjust=-.05,vjust=1.1,size=3,inherit.aes=FALSE)+
  facet_wrap(~Panel,ncol=3,scales="free_x")+scale_colour_manual(values=c(ASD="#257de0",Control="grey55"))+theme_bw(base_size=11)+
  labs(title="U3  Strongest single modules for B2, B3, B9, B12 (child level, GSE18123)",subtitle="Black = linear with 95% band, dashed orange = GAM (edf ~1 means the relation is linear)",
       x="Module score (z)",y="Observed CAS (z)",colour=NULL)
ggsave(file.path(OUT,"U3_top_modules_scatter.png"),p3,width=13,height=13,dpi=300,bg="white")

# ---- U4: one block at a time ------------------------------------------------------
BS <- do.call(rbind,lapply(split(MS,MS$Arm),function(d){ out<-d[,c("Arm","Sample")]
  for(b in BLOCKS){ mm<-mods[blk[mods]==b]; M<-as.matrix(d[,mm,drop=FALSE]); M<-M[,colSums(is.finite(M))==nrow(M),drop=FALSE]
    out[[b]] <- if(ncol(M)>=2){ pc<-prcomp(M)$x[,1]; zs(pc) } else if(ncol(M)==1) M[,1] else NA_real_ }
  out }))
XB <- merge(CP[,c("Arm","Sample","Cofactor","Obs_z")],BS,by=c("Arm","Sample"))
U4 <- do.call(rbind,lapply(split(XB,XB$Cofactor),function(z) do.call(rbind,lapply(BLOCKS,function(b){ s<-stat(z[[b]],z$Obs_z)
  data.frame(Cofactor=z$Cofactor[1],Block=b,t(s)) }))))
write.csv(U4,file.path(OUT,"U4_block_alone_vs_CAS.csv"),row.names=FALSE)
L4 <- rbind(data.frame(U4[,c("Cofactor","Block")],Measure="R2 linear",val=U4$R2_lm),data.frame(U4[,c("Cofactor","Block")],Measure="GAM dev. explained",val=U4$GAM_dev))
L4$Cof <- factor(short(L4$Cofactor),unique(short(U1$Cofactor))); L4$Block <- factor(L4$Block,BLOCKS)
p4 <- ggplot(L4,aes(Block,val,fill=Measure))+geom_col(position=position_dodge(.8),width=.75)+facet_wrap(~Cof,ncol=6)+
  scale_fill_manual(values=c("R2 linear"="#257de0","GAM dev. explained"="#f47230"))+theme_bw(base_size=11)+
  theme(axis.text.x=element_text(angle=45,hjust=1),legend.position="bottom")+
  labs(title="U4  One block alone (PC1 of its modules) vs CAS, child level (GSE18123)",subtitle="In-sample; GAM bar much taller than linear bar = non-linear relation",x=NULL,y="Variance explained",fill=NULL)
ggsave(file.path(OUT,"U4_block_alone.png"),p4,width=16,height=9,dpi=300,bg="white")
writeLines(c("C38 univariate views for understanding (not for the manuscript).",paste("Arms:",paste(ARMS_USE,collapse=", ")),
  "In-sample r, R2 and GAM except R2_oof in U1 (out-of-fold). Child level, not group shifts."),file.path(OUT,"README.txt"))
message("C38 written to ",OUT)
