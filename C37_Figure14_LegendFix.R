# C37: Panel D colorbar correction only; model, statistics and data unchanged.
# =============================================================================
# C35: Figure 14 (main), from C33. Panel B = Figure 7-style measured vs predicted
#   delta CAS for all seven Figure 7 cohorts, read from YOUR C34 run (C34 folder).
#   Text enlarged ~35%. Panels: A scatter (C30/C33), B Figure 7 delta (C34),
#   C architecture, D leave-one-block-out (C30/C33). The GSE18123 measured/predicted
#   panels of C33 are kept as a supplementary file.
# Earlier header (C33): Figure 14 (main) with ASD = GSE18123 only (GPL570 + GPL6244), from C32.
#   Matches the manuscript scope (Figure 13 uses GSE18123 only). Statistics for
#   Panels A, D, E are recomputed here from C30 Deltas.csv (cofactor-cluster bootstrap,
#   2000, same method as C30); no model is refitted. The four-cohort ASD result is
#   written as a Supplementary Figure.
#   Changes: controls-only and ASD-cohort panels removed; delta comparison restricted to
#   GSE18123 (B = GPL570, C = GPL6244), measured and predicted side by side per AIPA pole;
#   architecture labels shortened.
# Draws the figure only; nothing is refitted. Reads the outputs of YOUR C30/C30b run
# (Deltas.csv, Child_predictions.csv, Metrics_*.csv) from the C30 output folder.
#   A  observed vs predicted delta CAS, final model, six diseases
#   B  delta comparison: measured vs predicted delta CAS per cofactor x cohort x pole
#      (Figure 7 layout and colours; black border = Wilcoxon cases vs pole-matched
#       controls, BH-FDR q < 0.05 within disease; bottom row = r per column)
#   C  architecture;  D  leave-one-block-out;  E  controls-only validation;  F  ASD cohorts
# Delta = cases - controls of the SAME AIPA pole, in SD of the CAS score (C30 definition).
# Run: source(file.choose())
# =============================================================================
suppressPackageStartupMessages({library(ggplot2);library(patchwork);library(openxlsx)})
ROOT <- path.expand(Sys.getenv("TAO_ROOT","~/Desktop/TAO"))
IN  <- file.path(ROOT,"Inflammasome_IL18_CAS_v2","C30_PreFinal_CAS")
OUT <- file.path(ROOT,"Inflammasome_IL18_CAS_v2","C37_Figure14_LargeText")
IN34 <- file.path(ROOT,"Inflammasome_IL18_CAS_v2","C34_Fig7_Delta_Prediction")
if(!file.exists(file.path(IN34,"Fig7_delta_measured_vs_predicted.csv"))) stop("Run C34 first: missing ",IN34)
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
need <- c("Deltas.csv","Child_predictions.csv")
miss <- need[!file.exists(file.path(IN,need))]; if(length(miss)) stop("Run C30b first. Missing in ",IN,": ",paste(miss,collapse=", "))
rd <- function(f) read.csv(file.path(IN,f),stringsAsFactors=FALSE,check.names=FALSE)
FINAL <- "M_RNA_CHROM"; Q_CUT <- 0.05; LIM <- 1
DIS_ORDER <- c("ASD","Sepsis","SLE","Crohn","Dementia","Allergy")
DIS_COL <- c(ASD="#257de0",Sepsis="#f47230",SLE="#00b894",Crohn="#f2a600",Dementia="#ee7fac",Allergy="#008a17")
POLE_COL <- c("AIPA+"="#6a4ce2","AIPA-"="#ec4647")
# Figure 7 colour convention: blue = higher in patients, red = lower in patients.
LOW <- "#B45432"; HIGH <- "#24588D"
COF <- c("Vitamin B1 (Thiamine)"="B1","Vitamin B2 (Riboflavin)"="B2","Vitamin B3 / NAD"="B3 / NAD","Vitamin B5 / CoA"="B5 / CoA",
  "Vitamin B6"="B6","Vitamin B7 (Biotin)"="B7","Vitamin B9 (Folate)"="B9 / Folate","Vitamin B12"="B12",
  "Vitamin C"="Vit C","Vitamin A"="Vit A","Vitamin D"="Vit D","Vitamin E"="Vit E","Vitamin K1/K2"="Vit K",
  "Copper"="Copper","Iron"="Iron","Magnesium"="Magnesium","Manganese"="Manganese","Selenium"="Selenium","Zinc"="Zinc")
GRP <- setNames(c(rep("B vitamins",8),rep("Vitamins\nA, C-E, K",5),rep("Minerals",6)),unname(COF))
GRP_LV <- c("B vitamins","Vitamins\nA, C-E, K","Minerals","r")
ARM_LAB <- c(GPL570="570",GPL6244="6244",GSE42133="42133",GSE6575="6575")

ASD_MAIN <- c("GPL570","GPL6244")   # manuscript scope; GSE42133 and GSE6575 -> supplement
DALL <- rd("Deltas.csv"); DALL <- DALL[DALL$Validation=="Primary" & DALL$Status=="OK" & is.finite(DALL$Measured_delta_SD) & is.finite(DALL$Predicted_delta_CV),]
DMAIN <- DALL[DALL$Disease!="ASD" | DALL$Arm%in%ASD_MAIN,]
D <- DMAIN[DMAIN$Model==FINAL,]
if(!nrow(D)) stop("No primary final-model rows in Deltas.csv")
D$Disease <- factor(D$Disease,DIS_ORDER)
D$Unit <- ifelse(D$Disease=="ASD",paste(ARM_LAB[D$Arm],sub("AIPA","",D$Pole)),sub("AIPA","",D$Pole))
ulv <- unique(D[order(D$Disease,match(D$Arm,names(ARM_LAB)),D$Pole!="AIPA+"),"Unit"])

# ---- Wilcoxon on the observed CAS score, cases vs pole-matched controls -------
CP <- read.csv(file.path(IN,"Child_predictions.csv"),stringsAsFactors=FALSE)
CP <- CP[CP$Validation=="Primary" & CP$Model==FINAL,c("Arm","Pole","Sample","Group","Cofactor","Observed")]
W <- do.call(rbind,lapply(split(CP,interaction(CP$Arm,CP$Pole,CP$Cofactor,drop=TRUE)),function(z)
  data.frame(Arm=z$Arm[1],Pole=z$Pole[1],Cofactor=z$Cofactor[1],
             p=suppressWarnings(wilcox.test(z$Observed[z$Group!="Control"],z$Observed[z$Group=="Control"])$p.value))))
D <- merge(D,W,by=c("Arm","Pole","Cofactor"),all.x=TRUE)
D$q <- ave(D$p,D$Disease,FUN=function(p) p.adjust(p,"BH")); D$sig <- is.finite(D$q) & D$q<Q_CUT
rU <- do.call(rbind,lapply(split(D,interaction(D$Disease,D$Unit,drop=TRUE)),function(z) data.frame(Unit=z$Unit[1],Disease=z$Disease[1],r=cor(z$Measured_delta_SD,z$Predicted_delta_CV))))

# ---- Panels B and C: GSE18123 delta comparison, measured vs predicted side by side ----
fmt <- function(x) ifelse(is.finite(x),sub("^-0.00$","0.00",sprintf("%.2f",x)),"")
# BH-FDR within each cohort (all cofactors x both poles), as in Figure 7.
G <- D[D$Arm%in%c("GPL570","GPL6244"),]
G$q_arm <- ave(G$p,G$Arm,FUN=function(p) p.adjust(p,"BH")); G$sig_arm <- is.finite(G$q_arm) & G$q_arm<Q_CUT
rP <- do.call(rbind,lapply(split(G,interaction(G$Arm,G$Pole,drop=TRUE)),function(z)
  data.frame(Arm=z$Arm[1],Pole=z$Pole[1],r=cor(z$Measured_delta_SD,z$Predicted_delta_CV),
             sign_agree=mean(sign(z$Measured_delta_SD)==sign(z$Predicted_delta_CV)),N_ASD=z$N_ASD[1],N_Control=z$N_Control[1])))
fill_delta <- function() scale_fill_gradient2(low=LOW,mid="white",high=HIGH,midpoint=0,limits=c(-LIM,LIM),oob=scales::squish,na.value="grey97",
  name="Delta CAS (SD): ASD - pole-matched controls   (blue = higher in ASD, red = lower)",guide=guide_colorbar(title.position="top",title.hjust=.5))
side <- function(arm,title,show_y){
  z <- G[G$Arm==arm,]
  h <- rbind(data.frame(Pole=z$Pole,Type="Measured",Cof=unname(COF[z$Cofactor]),val=z$Measured_delta_SD,sig=z$sig_arm),
             data.frame(Pole=z$Pole,Type="Predicted",Cof=unname(COF[z$Cofactor]),val=z$Predicted_delta_CV,sig=FALSE))
  rp <- rP[rP$Arm==arm,]
  plab <- setNames(sprintf("%s  (n = %d ASD / %d ctrl)\nr = %.2f, same sign %.0f%%",rp$Pole,rp$N_ASD,rp$N_Control,rp$r,100*rp$sign_agree),rp$Pole)
  h$Pole <- factor(plab[h$Pole],plab[c("AIPA+","AIPA-")]); h$Type <- factor(h$Type,c("Measured","Predicted"))
  h$Grp <- factor(GRP[h$Cof],GRP_LV[1:3]); h$Cof <- factor(h$Cof,rev(unname(COF))); h$lab <- fmt(h$val)
  ggplot(h,aes(Type,Cof,fill=val))+geom_tile(colour="white",linewidth=.6)+
    geom_tile(data=h[h$sig,],fill=NA,colour="black",linewidth=.5,width=.92,height=.86)+
    geom_text(aes(label=lab,colour=is.finite(val)&abs(val)>.7*LIM),size=3,show.legend=FALSE)+
    scale_colour_manual(values=c(`TRUE`="white",`FALSE`="grey10"))+fill_delta()+
    facet_grid(Grp~Pole,scales="free_y",space="free_y",switch="y")+scale_x_discrete(position="top")+
    labs(title=title,x=NULL,y=NULL)+theme_minimal(base_size=11)+
    theme(panel.grid=element_blank(),strip.placement="outside",strip.text.x=element_text(face="bold",size=9.5),
      strip.text.y.left=if(show_y) element_text(face="bold",angle=90,size=9) else element_blank(),
      axis.text.y=if(show_y) element_text(size=10,colour="grey10") else element_blank(),
      axis.text.x.top=element_text(size=9.5,colour="grey10",face="bold"),panel.spacing.x=unit(10,"pt"),panel.spacing.y=unit(4,"pt"),
      plot.title=element_text(face="bold",size=13),legend.position="bottom",legend.key.width=unit(80,"pt"),legend.key.height=unit(8,"pt"))
}
pB <- side("GPL570","B  GSE18123 GPL570: measured vs predicted delta CAS",TRUE)
pC <- side("GPL6244","C  GSE18123 GPL6244: measured vs predicted delta CAS",FALSE)
pBC <- (pB|pC)+plot_layout(guides="collect")&theme(legend.position="bottom")
pBC <- wrap_elements(full=pBC+plot_annotation(
  caption="Predicted = leave-one-child-out, final model. Black border: Wilcoxon ASD vs pole-matched controls, BH-FDR q < 0.05 within cohort. r and same sign: across the 18 cofactors.",
  theme=theme(plot.caption=element_text(colour="grey35",size=10,hjust=0))))

# ---- Panels A, D, E ---- ---------------------------------------------
th <- theme_bw(base_size=22)+theme(panel.grid.minor=element_blank(),panel.grid.major=element_line(colour="grey92"),strip.background=element_rect(fill="grey95",colour=NA),
  strip.text=element_text(size=21,face="bold"),plot.title=element_text(face="bold",size=25),plot.subtitle=element_text(colour="grey35",size=18),legend.position="bottom",legend.text=element_text(size=18),axis.text=element_text(size=18),axis.title=element_text(size=20),legend.title=element_text(size=19),plot.title.position="plot",plot.margin=margin(8,10,8,10))
# ---- cofactor-cluster bootstrap (same method as C30), on the main-scope cells ----
N_BOOT <- 2000L; set.seed(20261126)
K <- c("Disease","Arm","Pole","Cofactor")
wide <- function(Z){ w<-reshape(Z[,c(K,"Model","Measured_delta_SD","Predicted_delta_CV")],idvar=c(K,"Measured_delta_SD"),timevar="Model",direction="wide"); names(w)<-sub("^Predicted_delta_CV\\.","",names(w)); w }
mstat <- function(y,p) c(r=cor(y,p),RMSE=sqrt(mean((y-p)^2)),R2=1-sum((y-p)^2)/sum((y-mean(y))^2))
boot_models <- function(z,models,ref=NULL){
  z <- z[complete.cases(z[,c("Measured_delta_SD",models)]),,drop=FALSE]; if(nrow(z)<6) return(NULL)
  cf <- unique(z$Cofactor); idx <- split(seq_len(nrow(z)),z$Cofactor)
  est <- sapply(models,function(m) mstat(z$Measured_delta_SD,z[[m]]))
  B <- replicate(N_BOOT,{ ii<-unlist(idx[sample(cf,replace=TRUE)],use.names=FALSE); sapply(models,function(m) mstat(z$Measured_delta_SD[ii],z[[m]][ii])) },simplify="array")
  do.call(rbind,lapply(models,function(m) data.frame(Model=m,N_cells=nrow(z),N_cofactors=length(cf),r=est["r",m],
    r_lo=unname(quantile(B["r",m,],.025,na.rm=TRUE)),r_hi=unname(quantile(B["r",m,],.975,na.rm=TRUE)),RMSE=est["RMSE",m],R2=est["R2",m],
    dRMSE_vs_ref=if(is.null(ref)) NA_real_ else est["RMSE",m]-est["RMSE",ref],
    dRMSE_lo=if(is.null(ref)) NA_real_ else unname(quantile(B["RMSE",m,]-B["RMSE",ref,],.025)),
    dRMSE_hi=if(is.null(ref)) NA_real_ else unname(quantile(B["RMSE",m,]-B["RMSE",ref,],.975))))) }
ARCH <- c("M4_TAO","M_RNA","M_RNA_CHROM"); LOBO <- c("LOBO_no_Cells","LOBO_no_Inflam","LOBO_no_TAO","LOBO_no_Chromatin","LOBO_no_RNA")
run_boot <- function(DD){ W <- wide(DD); out <- list(val=list(),arch=list(),lobo=list())
  for(d in DIS_ORDER){ z <- W[W$Disease==d,]; if(!nrow(z)) next
    v <- boot_models(z,FINAL); if(!is.null(v)) out$val[[d]] <- cbind(Disease=d,Validation="Primary",v)
    a <- boot_models(z,ARCH,FINAL); if(!is.null(a)) out$arch[[d]] <- cbind(Disease=d,a)
    l <- boot_models(z,c(FINAL,LOBO),FINAL); if(!is.null(l)) out$lobo[[d]] <- cbind(Disease=d,l) }
  lapply(out,function(x) do.call(rbind,x)) }
BM <- run_boot(DMAIN); R_val <- BM$val; R_arch <- BM$arch; R_lobo <- BM$lobo
write.csv(R_val,file.path(OUT,"Metrics_main_validation.csv"),row.names=FALSE); write.csv(R_arch,file.path(OUT,"Metrics_main_architecture.csv"),row.names=FALSE)
write.csv(R_lobo,file.path(OUT,"Metrics_main_leave_one_block_out.csv"),row.names=FALSE)

A <- D; lab <- R_val[R_val$Validation=="Primary",]; lab$Disease<-factor(lab$Disease,DIS_ORDER)
lab$txt <- sprintf("r = %.2f [%.2f, %.2f]\nRMSE = %.2f\n%d cells, %d cofactors",lab$r,lab$r_lo,lab$r_hi,lab$RMSE,lab$N_cells,lab$N_cofactors)
lim <- range(c(A$Measured_delta_SD,A$Predicted_delta_CV))*1.05
pA <- ggplot(A,aes(Predicted_delta_CV,Measured_delta_SD))+geom_abline(slope=1,intercept=0,linetype=2,colour="grey60")+
  geom_hline(yintercept=0,colour="grey85")+geom_vline(xintercept=0,colour="grey85")+
  geom_point(aes(colour=Pole),size=3.5,alpha=.8,stroke=0)+geom_text(data=lab,aes(x=lim[1],y=lim[2],label=txt),hjust=0,vjust=1,size=5.1,lineheight=1.05,colour="grey20",inherit.aes=FALSE)+
  facet_wrap(~Disease,nrow=1,drop=FALSE)+coord_equal(xlim=lim,ylim=lim)+scale_colour_manual(values=POLE_COL)+th+
  labs(title="A  Cellular state reconstructs case-control acquisition (CAS) shifts",subtitle="Final model, leave-one-child-out; each point = cohort x AIPA pole x cofactor.\nASD = GSE18123 (GPL570 + GPL6244); 95% CI from cofactor-cluster bootstrap",
       x="Predicted delta CAS (SD, out-of-fold)",y="Measured delta CAS (SD)",colour="AIPA pole")
lab_model <- c(M4_TAO="Cells + Inflammation\n+ TAO + Chromatin",M_RNA="+ RNA sensing",M_RNA_CHROM="+ Chromatin")
Bb <- R_arch; Bb$Disease<-factor(Bb$Disease,DIS_ORDER); Bb$Model<-factor(Bb$Model,ARCH,labels=lab_model[ARCH])
pC2 <- ggplot(Bb,aes(Model,r,colour=Disease,group=Disease))+geom_line(position=position_dodge(.45),linewidth=.6,alpha=.6)+
  geom_pointrange(aes(ymin=r_lo,ymax=r_hi),position=position_dodge(.45),size=.5,linewidth=.8)+
  scale_colour_manual(values=DIS_COL,drop=FALSE)+coord_cartesian(ylim=c(min(0,min(Bb$r_lo,na.rm=TRUE)),1))+th+
  labs(title="C  Architecture progression",subtitle="Same cells for all three models; r with 95% CI",x=NULL,y="Pearson r\n(measured vs predicted delta CAS)",colour=NULL)+theme(axis.text.x=element_text(size=17),legend.position="bottom")+guides(colour=guide_legend(nrow=2))
Cc <- R_lobo[R_lobo$Model!=FINAL,]; Cc$Block <- factor(sub("LOBO_no_","",Cc$Model),c("Cells","Inflam","TAO","Chromatin","RNA"),labels=c("Cells","Inflammation","TAO\nenergy","Chromatin\n(all)","RNA\nsensing"))
Cc$Disease<-factor(Cc$Disease,rev(DIS_ORDER)); Cc$sig <- ifelse(Cc$dRMSE_lo>0,"*",""); cm <- max(abs(Cc$dRMSE_vs_ref),na.rm=TRUE)
pD2 <- ggplot(Cc,aes(Block,Disease,fill=dRMSE_vs_ref))+geom_tile(colour="white",linewidth=1.5)+
  geom_text(aes(label=paste0(sprintf("%+.3f",dRMSE_vs_ref),sig)),size=5.8,colour="grey15")+
  scale_fill_gradient2(low="#2370cd",mid="grey97",high="#d55e2c",midpoint=0,limits=c(-cm,cm))+th+theme(panel.grid=element_blank(),legend.position="bottom",axis.text.x=element_text(size=17,face="bold"),axis.text.y=element_text(size=19,face="bold"))+
  labs(title="D  Which block carries the reconstruction?",subtitle="delta RMSE when the block is removed from the final model\n(+ = block helps; * = 95% CI > 0)",x=NULL,y=NULL,fill="Delta RMSE")+
  guides(fill=guide_colorbar(direction="horizontal",title.position="top",title.hjust=.5,
    barwidth=grid::unit(4.5,"in"),barheight=grid::unit(0.19,"in"),
    label.position="bottom"))+
  theme(legend.position="bottom",legend.justification="center",
    legend.title=element_text(size=18,face="bold"),legend.text=element_text(size=16),
    legend.margin=margin(t=5,r=10,b=5,l=10))
# ---- Panel B: Figure 7-style delta, measured vs predicted (from C34) -------------
R34 <- read.csv(file.path(IN34,"Fig7_delta_measured_vs_predicted.csv"),stringsAsFactors=FALSE); R34 <- R34[R34$Layer=="CAS",]
A34 <- read.csv(file.path(IN34,"Agreement_by_cohort_pole_layer.csv"),stringsAsFactors=FALSE); A34 <- A34[A34$Layer=="CAS",]
LIM7 <- 0.5; coh7 <- c(GPL570="ASD 570",GPL6244="ASD 6244",Allergy="Allergy",Sepsis="Sepsis",Dementia="Dementia",Crohn="Crohn",SLE="SLE")
cof7 <- COF[c("Vitamin B1 (Thiamine)","Vitamin B2 (Riboflavin)","Vitamin B3 / NAD","Vitamin B5 / CoA","Vitamin B6","Vitamin B7 (Biotin)","Vitamin B9 (Folate)","Vitamin B12","Vitamin A","Vitamin C","Vitamin D","Vitamin E","Vitamin K1/K2","Copper","Iron","Magnesium","Manganese","Selenium","Zinc")]
grp7 <- setNames(c(rep("B vitamins",8),rep("Vitamins\nA, C-E, K",5),rep("Minerals",6)),unname(cof7))
h <- rbind(data.frame(R34[,c("Arm","Pole","System","q")],Type="M",val=R34$Delta_measured),data.frame(R34[,c("Arm","Pole","System","q")],Type="P",val=R34$Delta_predicted))
h$sig <- h$Type=="M" & is.finite(h$q) & h$q<0.05
h$Cof <- factor(cof7[h$System],rev(unname(cof7))); h$Grp <- factor(grp7[as.character(h$Cof)],c("B vitamins","Vitamins\nA, C-E, K","Minerals"))
rl <- sapply(names(coh7),function(a){ x<-A34[A34$Arm==a,]; paste(sprintf("%.2f",x$r[match(c("AIPA+","AIPA-"),x$Pole)]),collapse=" / ") })
h$Cohort <- factor(paste0(coh7[h$Arm],"\nr ",rl[h$Arm]),paste0(coh7,"\nr ",rl[names(coh7)]))
h$Col <- factor(paste(sub("AIPA","",h$Pole),h$Type),c("+ M","+ P","- M","- P"))
pB7 <- ggplot(h,aes(Col,Cof,fill=val))+geom_tile(colour="white",linewidth=.4)+
  geom_tile(data=h[h$sig,],fill=NA,colour="black",linewidth=.6,width=.9,height=.86)+
  geom_text(aes(label=fmt(val),colour=is.finite(val)&abs(val)>.75*LIM7),size=4.5,show.legend=FALSE)+
  scale_colour_manual(values=c(`TRUE`="white",`FALSE`="grey10"))+
  scale_fill_gradient2(low=LOW,mid="white",high=HIGH,midpoint=0,limits=c(-LIM7,LIM7),oob=scales::squish,na.value="grey93",
    name="Delta CAS, patients - pole-matched controls (log2):  blue = higher in patients, red = lower",
    guide=guide_colorbar(title.position="top",title.hjust=.5,barwidth=unit(320,"pt"),barheight=unit(11,"pt")))+
  facet_grid(Grp~Cohort,scales="free_y",space="free_y",switch="y")+scale_x_discrete(position="top")+
  labs(title="B  Measured (M) vs predicted (P) pole-matched delta, Figure 7 definitions",
       subtitle="Poles by AIPA-H sign (+ / -), same rule for patients and controls. Strip r = agreement across cofactors (AIPA+ / AIPA-).\nBlack border = Wilcoxon BH-FDR q < 0.05 within cohort.",x=NULL,y=NULL)+
  theme_minimal(base_size=21)+
  theme(panel.grid=element_blank(),strip.placement="outside",strip.text.x=element_text(face="bold",size=19),
    strip.text.y.left=element_text(face="bold",angle=90,size=17),axis.text.y=element_text(size=18,colour="grey10",face="bold"),
    axis.text.x.top=element_text(size=16,colour="grey10",face="bold"),panel.spacing.x=unit(8,"pt"),panel.spacing.y=unit(5,"pt"),
    plot.title=element_text(face="bold",size=25),plot.subtitle=element_text(colour="grey35",size=17),
    legend.position="bottom",legend.title=element_text(size=18),legend.text=element_text(size=17),plot.title.position="plot",plot.margin=margin(8,10,8,10))
fig <- wrap_plots(pA,pB7,(pC2|pD2),ncol=1,heights=c(.95,1.95,1.15))
ggsave(file.path(OUT,"C37_Figure14.png"),fig,width=22,height=27,dpi=400,bg="white")
ggsave(file.path(OUT,"C37_Figure14.pdf"),fig,width=22,height=27,bg="white")
# Standalone panel B for detailed reading at manuscript review scale.
ggsave(file.path(OUT,"C37_PanelB_Large.pdf"),pB7,width=22,height=13,bg="white")
ggsave(file.path(OUT,"C37_PanelB_Large.png"),pB7,width=22,height=13,dpi=400,bg="white")
ggsave(file.path(OUT,"C37_Supplement_GSE18123_measured_vs_predicted.png"),pBC,width=19,height=9,dpi=400,bg="white")
# ---- Supplementary Figure: ASD across all four cohorts --------------------------
SA <- DALL[DALL$Disease=="ASD" & DALL$Model==FINAL,]
WS <- wide(DALL[DALL$Disease=="ASD",])
s_all <- cbind(Set="All four ASD cohorts",boot_models(WS,FINAL))
s_arm <- do.call(rbind,lapply(c("GPL570","GPL6244","GSE42133","GSE6575"),function(a){ z<-WS[WS$Arm==a,]; if(nrow(z)<6) return(NULL); cbind(Set=a,boot_models(z,FINAL)) }))
s_main <- cbind(Set="GSE18123 (main figure)",R_val[R_val$Disease=="ASD",setdiff(names(R_val),c("Disease","Validation"))])
SM <- rbind(s_all,s_main,s_arm); write.csv(SM,file.path(OUT,"Supplement_ASD_four_cohorts_metrics.csv"),row.names=FALSE)
coh <- c(GPL570="GSE18123 GPL570",GPL6244="GSE18123 GPL6244",GSE42133="GSE42133",GSE6575="GSE6575")
SA$Cohort <- factor(coh[SA$Arm],coh); sl <- range(c(SA$Measured_delta_SD,SA$Predicted_delta_CV))*1.05
s1 <- ggplot(SA,aes(Predicted_delta_CV,Measured_delta_SD,colour=Pole))+geom_abline(linetype=2,colour="grey60")+geom_hline(yintercept=0,colour="grey85")+geom_vline(xintercept=0,colour="grey85")+
  geom_point(size=2.2,alpha=.8,stroke=0)+facet_wrap(~Cohort,nrow=1)+coord_equal(xlim=sl,ylim=sl)+scale_colour_manual(values=POLE_COL)+th+
  labs(title="A  ASD: final model in each cohort",x="Predicted delta CAS (SD, out-of-fold)",y="Measured delta CAS (SD)",colour="AIPA pole")
SM$Set <- factor(SM$Set,rev(c("All four ASD cohorts","GSE18123 (main figure)","GPL570","GPL6244","GSE42133","GSE6575")),
  labels=rev(c("All four ASD cohorts","GSE18123 (main figure)","GSE18123 GPL570","GSE18123 GPL6244","GSE42133","GSE6575")))
s2 <- ggplot(SM,aes(r,Set))+geom_vline(xintercept=0,colour="grey70")+geom_pointrange(aes(xmin=r_lo,xmax=r_hi),colour=DIS_COL[["ASD"]],size=.45,linewidth=.7)+
  geom_text(aes(label=sprintf("%d cells",N_cells)),nudge_y=.3,size=3,colour="grey35")+coord_cartesian(xlim=c(-.5,1))+th+
  labs(title="B  Reconstruction accuracy by cohort",subtitle="r with 95% CI (cofactor-cluster bootstrap)",x="Pearson r",y=NULL)
ggsave(file.path(OUT,"C37_Supplement_ASD_four_cohorts.png"),s1/s2+plot_layout(heights=c(1,.8)),width=15,height=9,dpi=400,bg="white")
wb <- createWorkbook(); addWorksheet(wb,"Panels_BC_cells"); writeData(wb,"Panels_BC_cells",G[,c("Arm","Pole","Cofactor","N","N_ASD","N_Control","Measured_delta_SD","Predicted_delta_CV","p","q_arm","sig_arm")])
addWorksheet(wb,"Panels_BC_r_per_pole"); writeData(wb,"Panels_BC_r_per_pole",rP); addWorksheet(wb,"Panel_A_cells"); writeData(wb,"Panel_A_cells",D[,c("Disease","Arm","Pole","Cofactor","Measured_delta_SD","Predicted_delta_CV")]); addWorksheet(wb,"Panel_A_metrics"); writeData(wb,"Panel_A_metrics",R_val); addWorksheet(wb,"Panel_C_architecture"); writeData(wb,"Panel_C_architecture",R_arch); addWorksheet(wb,"Panel_D_LOBO"); writeData(wb,"Panel_D_LOBO",R_lobo); addWorksheet(wb,"Panel_B_Fig7_delta"); writeData(wb,"Panel_B_Fig7_delta",R34); addWorksheet(wb,"Panel_B_r"); writeData(wb,"Panel_B_r",A34); saveWorkbook(wb,file.path(OUT,"C37_SourceData_Figure14.xlsx"),overwrite=TRUE)
writeLines(c("Completed C35 Figure 14 (drawn from C30 outputs; no refit).",paste("Input:",IN)),file.path(OUT,"RUN_COMPLETE.txt"))
message("C35 written to ",OUT)
