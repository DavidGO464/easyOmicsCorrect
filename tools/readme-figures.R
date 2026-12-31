# Run from the repository root after installing easyOmicsCorrect 0.3.2.
# The optional third figure uses the FF4_qc example distributed with TIGERr.
library(easyOmicsCorrect)
stopifnot(packageVersion("easyOmicsCorrect") == "0.3.2")
s <- example_study(707, scenario = "combined", features = 50)
d <- assess_design(s$x, s$metadata, "linear", "Uncorrected simulation")
r <- run_suite(d, seed = 31)
stopifnot(r$selected == "loess_align", sum(r$common)==50)
print(r)
navy <- "#0B2048"; blue <- "#184CC8"; teal <- "#007D72"; gray <- "#52647C"
grid <- "#DCE5EF"; light <- "#F3F7FC"; mint <- "#E6F7F3"
canvas <- function(name,h){
  png(file.path("man","figures",paste0(name,".png")),width=2000,height=h*2,
      res=144,pointsize=12,bg="white")
  par(mar=rep(0,4),family="sans",xaxs="i",yaxs="i",lend=1)
  plot.new(); plot.window(c(0,1000), c(h,0))
}
txt <- function(x,y,s,c=navy,size=16,b=FALSE,a=0)
  text(x,y,s,adj=c(a,.5),col=c,cex=size/12,font=if(b)2 else 1)
boxfill <- function(x,y,w,h,c) rect(x,y,x+w,y+h,border=NA,col=c)
# A QC trajectory from a single feature. Split lines at batch boundaries.
canvas("drift",464)
txt(30,34,"One feature across three analytical batches",size=25,b=TRUE)
txt(30,68,"Simulated L0003   /   QC injections only   /   Same log2 intensity scale",gray,17)
for(j in 1:2){
  id <- c("raw",r$selected)[j]; ink <- c(blue,teal)[j]
  left <- c(85,561)[j]; y <- r$fits[[id]]$log["L0003",]
  ix <- r$plan$role %in% c("qc","check")
  txt(left,115,c("Before correction","After LOESS + alignment")[j],ink,19,TRUE)
  rng <- range(sapply(c("raw",r$selected),function(i)r$fits[[i]]$log["L0003",ix]))
  ticks <- pretty(rng,n=4)
  yy <- function(y) 345-198*(y-min(ticks))/diff(range(ticks))
  for(t in ticks){
    segments(left,yy(t),left+394,yy(t),col=grid,lwd=1.3)
    txt(left-12,yy(t),sprintf("%.1f",t),gray,15,a=1)
  }
  for(k in 1:3) {
    idx <- which(ix & d$m$batch==paste0("b",k))
    xx <- left+4+(k-1)*135+116*(d$m$order[idx]-1)/55
    lines(xx,yy(y[idx]),col=ink,lwd=2.1)
    tr <- r$plan$role[idx]=="qc"
    points(xx,yy(y[idx]),pch=21,bg=ifelse(tr,ink,"white"),col=ink,
           cex=ifelse(tr,1.02,1.45),lwd=2.3)
    txt(left+62+(k-1)*135,373,paste("Batch",k),gray,15,a=.5)
  }
}
boxfill(28,403,944,48,light)
points(c(55,224),rep(426,2),pch=21,col=navy,bg=c(navy,"white"),cex=1.4,lwd=2)
txt(73,426,"Training QC",size=16);txt(242,426,"Check QC",size=16)
txt(945,426,"Injection order increases within each batch",gray,16,a=1)
dev.off()
canvas("scores",436)
txt(28,35,"Which pipeline had the lowest QC error?",size=25,b=TRUE)
txt(28,72,"50 shared features   /   9 check injections   /   3 batches",gray,17)
scores <- r$scores[order(r$scores$qc_error),]
labels <- c(raw="Uncorrected",align="Alignment",linear="Linear drift",loess="LOESS",
            loess_align="LOESS + alignment")
xx <- function(v) 278+v*2390
boxfill(20,104,960,49,mint)
for(t in seq(0,.25,.05)){
  segments(xx(t),105,xx(t),345,col=grid,lwd=1.3)
  txt(xx(t),367,sprintf("%.2f",t),gray,15,a=.5)
}
for(i in seq_len(nrow(scores))){
  u <- scores[i,]; pick <- u$id==r$selected
  ink <- if(pick) teal else blue
  y <- 129+49*(i-1)
  txt(34,y,labels[u$id],if(pick)teal else navy,17,pick)
  lo <- xx(u$qc_error-u$se); hi <- xx(u$qc_error+u$se)
  segments(lo,y,hi,y,col=ink,lwd=3)
  segments(c(lo,hi),y-6,c(lo,hi),y+6,col=ink,lwd=2)
  points(xx(u$qc_error),y,pch=21,col="white",bg=ink,cex=1.8,lwd=1)
  txt(960,y,sprintf("%.4f",u$qc_error),ink,17,TRUE,1)
}
txt(28,408,"Mean of batch errors (log2 units)",size=16,b=TRUE)
txt(969,408,"Whiskers show one standard error",gray,16,a=1)
dev.off()
if (requireNamespace("TIGERr",quietly=TRUE)) {
  data("FF4_qc",package="TIGERr")
  a <- FF4_qc
  x <- t(as.matrix(a[,-(1:5)])); colnames(x) <- a$sampleID
  m <- data.frame(id=a$sampleID,batch=a$plateID,order=a$injectionOrder,
                  type=ifelse(a$sampleType=="QC","qc","reserve"),
                  pool=ifelse(a$sampleType=="QC","common",NA))
  kd <- assess_design(x,m,"linear","KORA FF4 targeted concentrations. Prior corrections unknown.")
  p <- plan_pipelines(kd,ids=c("P0","P1"))
  z <- compare_pipelines(p)
  stopifnot(z$selected=="P1",all(table(m$batch,p$role)[,"check"]==1),
            all(table(m$batch,p$role)[,"qc"]==4),nrow(x)==103)
  groups <- c("QC1","QC2","QC3")
  vals <- sapply(c("P0","P1"),function(id) vapply(groups,function(g){
    sub <- z$fits[[id]]$log[,a$sampleType==g]
    stopifnot(ncol(sub)==29)
    median(apply(sub,1,mad,constant=1))
  },numeric(1)))
  print(vals); print(colMeans(vals))
  canvas("kora",365)
  txt(30,34,"KORA FF4  /  Variation across 29 plates",size=25,b=TRUE)
  txt(30,72,"103 metabolites   /   Three reserved QC materials   /   Lower is better",gray,17)
  xx <- function(v) 155+(v-.03)*8350
  for(t in seq(.04,.12,.02)){
    segments(xx(t),106,xx(t),251,col=grid,lwd=1.2)
    txt(xx(t),275,sprintf("%.2f",t),gray,15,a=.5)
  }
  for(i in 1:3) {
    y <- 127+(i-1)*51
    txt(36,y,groups[i],navy,18,TRUE)
    segments(xx(vals[i,1]),y,xx(vals[i,2]),y,col="#B3C5DC",lwd=4)
    points(xx(vals[i,]),rep(y,2),pch=19,col=c(blue,teal),cex=2)
    txt(xx(vals[i,1])+17,y,sprintf("%.4f",vals[i,1]),blue,16,TRUE)
    txt(xx(vals[i,2])-17,y,sprintf("%.4f",vals[i,2]),teal,16,TRUE,1)
  }
  boxfill(27,301,946,50,light)
  points(c(55,233),c(326,326),pch=19,col=c(blue,teal),cex=1.6)
  txt(73,326,"As supplied",navy,16);txt(250,326,"QC alignment",navy,16)
  txt(945,326,"Median unscaled MAD on log2 concentrations",gray,16,a=1)
  dev.off()
} else message("Install TIGERr to regenerate the KORA illustration.")
# The reference workflow describes the QC-based branch. Individual stages are conditional.
canvas("pipeline",631)
txt(27,34,"Reference workflow for multi-batch studies",size=25,b=TRUE)
txt(27,68,"Start with a shared QC pool and verified injection order. Skip unsupported steps.",gray,17)
title <- c("Import and audit","Split the QCs","Correct drift","Align batches",
           "Test normalization","Compare pipelines","Prepare and export")
desc <- c("Match IDs, confirm scale, inspect missingness and confounding.",
          "Fit on training QCs. Use checks to select. Keep reserves separate.",
          "Model each feature within each run using linear fits or LOESS.",
          "Match feature medians across batches using the same QC pool.",
          "Compare with and without PQN, median or TIC if dilution is plausible.",
          "Keep the raw baseline. Select, retain raw or report insufficient evidence.",
          "Preserve the master matrix. Transform and scale an analysis copy.")
boxfill(15,222,970,202,mint)
for(k in 1:7){
  y <- 121+(k-1)*67
  ink <- if(k %in% 3:5) teal else blue
  if(k!=7) arrows(49,y+22,49,y+43,length=.053,angle=30,col="#7F95AB",lwd=1.9)
  points(49,y,pch=19,cex=4.3,col=ink)
  txt(49,y,k,"white",17,TRUE,.5)
  txt(89,y,title[k],ink,18,TRUE)
  txt(316,y,desc[k],navy,16)
}
boxfill(15,568,970,49,navy)
txt(34,592,"Complete input required? Temporarily fill eligible biological values only. Never impute QC.", "white",17,TRUE)
dev.off()
