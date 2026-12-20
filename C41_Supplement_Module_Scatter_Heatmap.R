# =============================================================================
# C41: supplement versions of the C38 module views, linear regression only (no GAM),
# larger text. Reads your C30 outputs (Input_paths.csv, Predictor_genes.csv,
# Child_predictions.csv). Child level, GSE18123 (GPL570 + GPL6244), z within cohort.
#   S1  heatmap: every predictor module vs every CAS cofactor (Pearson r)
#   S2  scatter: strongest module for EACH of the 18 cofactors (18 panels)
#   S3  scatter: three strongest modules for each FOCUS cofactor (18 panels)
# Each panel: linear fit with 95% band, r, R2, p and n. Modules are SELECTED by |r|,
# so r in S2/S3 is optimistic (selection from ~60 modules); S1 shows all pairs.
# Run: source(file.choose())
# =============================================================================
suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
ROOT <- path.expand(Sys.getenv("TAO_ROOT","~/Desktop/TAO"))
IN  <- file.path(ROOT,"Inflammasome_IL18_CAS_v2","C30_PreFinal_CAS")
OUT <- file.path(ROOT,"Inflammasome_IL18_CAS_v2","C41_Supplement_Modules")
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
ARMS_USE <- c("GPL570","GPL6244"); FINAL <- "M_RNA_CHROM"
FOCUS <- c("Vitamin B2 (Riboflavin)","Vitamin B3 / NAD","Vitamin B9 (Folate)","Vitamin B12","Vitamin D","Magnesium")
BLOCKS <- c("Cells","Inflam","TAO","Chromatin","RNA","ChromAdd")
BLAB <- c(Cells="Cells",Inflam="Inflammation",TAO="TAO energy",Chromatin="Chromatin",RNA="RNA sensing",ChromAdd="Chromatin completion")
BCOL <- c(Cells="#8c8c8c",Inflam="#f47230",TAO="#f2a600",Chromatin="#00b894",RNA="#6a4ce2",ChromAdd="#257de0")
for(f in c("Input_paths.csv","Predictor_genes.csv","Child_predictions.csv")) if(!file.exists(file.path(IN,f))) stop("Missing ",f," in ",IN)
zs <- function(v){ s<-sd(v,na.rm=TRUE); if(!is.finite(s)||s<1e-12) rep(NA_real_,length(v)) else (v-mean(v,na.rm=TRUE))/s }
short <- function(x) sub("Vitamin ","",sub(" \\(.*\\)","",x))
modlab <- function(m) sub("^[^_]+__","",m)
lin <- function(x,y){ ok<-is.finite(x)&is.finite(y); x<-x[ok]; y<-y[ok]; if(length(x)<10||sd(x)<1e-12) return(c(n=length(x),r=NA,R2=NA,p=NA))
  ct<-cor.test(x,y); c(n=length(x),r=unname(ct$estimate),R2=unname(ct$estimate)^2,p=ct$p.value) }
pfmt <- function(p) ifelse(p<1e-4,formatC(p,format="e",digits=1),sprintf("%.4f",p))

# ---- data (same construction as C38) ---------------------------------------------
message("Reading Child_predictions.csv ...")
CP <- read.csv(file.path(IN,"Child_predictions.csv"),stringsAsFactors=FALSE)
CP <- CP[CP$Validation=="Primary" & CP$Model==FINAL & CP$Arm%in%ARMS_USE,c("Arm","Sample","Group","Cofactor","Observed")]
paths <- read.csv(file.path(IN,"Input_paths.csv"),stringsAsFactors=FALSE)
PG <- read.csv(file.path(IN,"Predictor_genes.csv"),stringsAsFactors=FALSE); PG <- PG[PG$Block%in%BLOCKS,]
mods <- sort(unique(PG$Module)); blk <- setNames(sub("__.*","",mods),mods)
MS <- list()
for(a in ARMS_USE){
  G <- as.matrix(readRDS(paths$Expression[paths$Arm==a][1])); rownames(G) <- toupper(trimws(rownames(G))); G <- G[!duplicated(rownames(G)),,drop=FALSE]
  smp <- unique(CP$Sample[CP$Arm==a]); G <- G[,smp,drop=FALSE]; storage.mode(G) <- "double"
  pg <- PG[PG$Arm==a,]
  sc <- sapply(split(pg$Gene,pg$Module),function(gs){ gs<-intersect(gs,rownames(G)); if(!length(gs)) return(rep(NA_real_,ncol(G)))
    Z<-t(apply(G[gs,,drop=FALSE],1,zs)); if(length(gs)==1) Z<-matrix(Z,1); colMeans(Z,na.rm=TRUE) })
  d <- data.frame(Arm=a,Sample=smp,apply(sc,2,zs),check.names=FALSE); for(m in setdiff(mods,names(d))) d[[m]] <- NA_real_
  MS[[a]] <- d[,c("Arm","Sample",mods)]
}
MS <- do.call(rbind,MS); CP$y <- ave(CP$Observed,CP$Arm,CP$Cofactor,FUN=zs)
X <- merge(CP,MS,by=c("Arm","Sample"))
U <- do.call(rbind,lapply(split(X,X$Cofactor),function(z) do.call(rbind,lapply(mods,function(m) data.frame(Cofactor=z$Cofactor[1],Module=m,Block=blk[[m]],t(lin(z[[m]],z$y)))))))
U$q <- p.adjust(U$p,"BH"); write.csv(U,file.path(OUT,"S1_module_vs_CAS_linear.csv"),row.names=FALSE)

# ---- S1 heatmap, larger text ---------------------------------------------------
cord <- names(sort(tapply(abs(U$r),U$Cofactor,max,na.rm=TRUE),decreasing=TRUE))
H <- U; H$Cof <- factor(short(H$Cofactor),short(cord)); H$Mod <- modlab(H$Module); H$Block <- factor(BLAB[H$Block],BLAB)
p1 <- ggplot(H,aes(Cof,Mod,fill=r))+geom_tile(colour="white",linewidth=.4)+
  geom_text(aes(label=ifelse(is.finite(r)&abs(r)>=.3,sprintf("%.2f",r),"")),size=3.3)+
  facet_grid(Block~.,scales="free_y",space="free_y")+
  scale_fill_gradient2(low="#B45432",mid="white",high="#24588D",limits=c(-.8,.8),oob=scales::squish)+
  theme_minimal(base_size=15)+theme(axis.text.x=element_text(angle=45,hjust=1,size=14,colour="grey10"),axis.text.y=element_text(size=12.5,colour="grey10"),
    panel.grid=element_blank(),strip.text.y=element_text(angle=0,face="bold",size=13),plot.title=element_text(face="bold",size=18),
    plot.subtitle=element_text(size=13,colour="grey35"),legend.title=element_text(size=14),legend.text=element_text(size=12),legend.key.height=unit(30,"pt"))+
  labs(title="Each predictor module vs each cofactor acquisition score (child level, GSE18123)",
       subtitle="Pearson r, z-scored within cohort; values shown where |r| >= 0.30; cofactors ordered by strongest |r|",x=NULL,y=NULL,fill="r")
ggsave(file.path(OUT,"C41_S1_heatmap.png"),p1,width=17,height=max(14,length(mods)*.30),dpi=300,bg="white",limitsize=FALSE)
ggsave(file.path(OUT,"C41_S1_heatmap.pdf"),p1,width=17,height=max(14,length(mods)*.30),bg="white",limitsize=FALSE)

# ---- scatter helper ---------------------------------------------------------------
scatter_fig <- function(sel,title,file,ncol=6){
  S <- do.call(rbind,lapply(seq_len(nrow(sel)),function(i){ z<-X[X$Cofactor==sel$Cofactor[i],]
    data.frame(Panel=sprintf("%s ~ %s",short(sel$Cofactor[i]),modlab(sel$Module[i])),Block=sel$Block[i],x=z[[sel$Module[i]]],y=z$y,Group=z$Group) }))
  S$Panel <- factor(S$Panel,unique(S$Panel))
  lab <- data.frame(Panel=factor(levels(S$Panel),levels(S$Panel)),Block=sel$Block,
                    txt=sprintf("r = %.2f   R2 = %.2f\np = %s   n = %d",sel$r,sel$R2,pfmt(sel$p),as.integer(sel$n)))
  p <- ggplot(S,aes(x,y))+geom_point(aes(colour=Group),size=2,alpha=.65,stroke=0)+
    geom_smooth(aes(fill=Block),method="lm",formula=y~x,se=TRUE,colour="grey15",linewidth=.8,alpha=.25)+
    geom_text(data=lab,aes(x=-Inf,y=Inf,label=txt),hjust=-.04,vjust=1.15,size=3.9,lineheight=.95,inherit.aes=FALSE)+
    facet_wrap(~Panel,ncol=ncol,scales="free_x",labeller=label_wrap_gen(30))+
    scale_colour_manual(values=c(ASD="#257de0",Control="grey55"))+scale_fill_manual(values=BCOL,labels=BLAB,name="Module block")+
    scale_y_continuous(expand=expansion(mult=c(.05,.28)))+theme_bw(base_size=14)+
    theme(strip.text=element_text(size=12,face="bold"),plot.title=element_text(face="bold",size=17),plot.subtitle=element_text(size=12.5,colour="grey35"),
          legend.position="bottom",legend.text=element_text(size=13),panel.grid.minor=element_blank())+
    labs(title=title,subtitle="Linear regression with 95% band; module selected by |r| (optimistic); z within cohort; band colour = module block",
         x="Module score (z)",y="Acquisition score, CAS (z)",colour=NULL)+guides(fill=guide_legend(override.aes=list(alpha=.6)))
  h <- 4.1*ceiling(nrow(sel)/ncol)+1.6
  ggsave(file.path(OUT,paste0(file,".png")),p,width=24,height=h,dpi=300,bg="white"); ggsave(file.path(OUT,paste0(file,".pdf")),p,width=24,height=h,bg="white") }

# ---- S2: strongest module for every cofactor -----------------------------------------
best <- do.call(rbind,lapply(split(U,U$Cofactor),function(z){ z<-z[is.finite(z$r),]; z[which.max(abs(z$r)),] }))
best <- best[order(-abs(best$r)),]; write.csv(best,file.path(OUT,"S2_strongest_module_per_cofactor.csv"),row.names=FALSE)
scatter_fig(best,"Strongest single module for each cofactor (child level, GSE18123)","C41_S2_scatter_all_cofactors")

# ---- S3: three strongest modules for each focus cofactor ---------------------------------
top <- do.call(rbind,lapply(intersect(FOCUS,unique(U$Cofactor)),function(cf){ z<-U[U$Cofactor==cf & is.finite(U$r),]; head(z[order(-abs(z$r)),],3) }))
write.csv(top,file.path(OUT,"S3_top3_modules_focus.csv"),row.names=FALSE)
scatter_fig(top,"Three strongest modules for B2, B3, B9, B12, vitamin D and magnesium (child level, GSE18123)","C41_S3_scatter_focus_top3")
message("C41 written to ",OUT)
