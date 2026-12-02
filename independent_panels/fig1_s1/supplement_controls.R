# Six reference-class calibration panels for each set of non-epileptic controls.
library(grid)
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3)
f1 <- args[1]
tables <- args[2]
output <- args[3]
ink <- "#21343E"; muted <- "#50636B"; teal <- "#207D80"; blue <- "#607D99"
W <- 210
H <- 94
lab <- function(x,y,s,sz=8,col=ink,face="bold",just="left",rot=0)
 grid.text(s,x/W,1-y/H,just=just,rot=rot,gp=gpar(fontfamily="Arial",fontface=face,fontsize=sz,col=col))
ln <- function(x,y,x2,y2,col=ink,lw=.95,lt=1)
 grid.segments(x/W,1-y/H,x2/W,1-y2/H,gp=gpar(col=col,lwd=lw,lty=lt,lineend="butt"))
box <- function(x,y,w,h,col) grid.rect((x+w/2)/W,1-(y+h/2)/H,width=w/W,height=h/H,gp=gpar(fill=col,col=NA))
dot <- function(x,y,col=teal,r=1.15,shape=16)
 grid.points(unit(x/W,"npc"),unit(1-y/H,"npc"),pch=shape,size=unit(r*2.8,"mm"),gp=gpar(col=col,fill=col,lwd=.9))
path <- function(x,y,col,lw=1.1,lt=1) grid.lines(x/W,1-y/H,gp=gpar(col=col,lwd=lw,lty=lt,linejoin="round"))
pan <- function(x,y,p,title){lab(x,y,p,14);lab(x+7,y,title,10)}
scaleX <- function(l,r,min,max) function(x) l+(r-l)*(x-min)/(max-min)
axisX <- function(fun,y,v,labels=v) {ln(fun(min(v)),y,fun(max(v)),y);for(i in seq_along(v)){ln(fun(v[i]),y,fun(v[i]),y+1.1);lab(fun(v[i]),y+3.5,labels[i],7,just="centre")}}
pred<-read.csv(gzfile(file.path(f1,"external_control_predictions.csv.gz")));perf<-read.csv(file.path(tables,"control_transfer_metrics.csv"))
cts<-c("Excitatory_Neurons","Inhibitory_Neurons","Astrocytes","Oligodendrocytes","OPCs","Microglia")
for(ci in 1:2){
 co<-c("GSE190452","Hodge")[ci];oy<-5
 cairo_pdf(file.path(output,paste0("FigureS1",c("A","B")[ci],".pdf")),width=W/25.4,height=H/25.4,family="Arial",bg="white",fallback_resolution=400)
 grid.newpage()
 total <- pred[pred$cohort==co,]
 n_donors <- length(unique(total$donor))
 stopifnot(nrow(total)==c(41350,14981)[ci], n_donors==4)
 pan(3,oy,c("A","B")[ci],paste(co,"controls"))
 lab(205,oy,sprintf("%s nuclei  ·  %d donors",format(nrow(total),big.mark=","), n_donors),8,muted,just="right")
 for(i in 1:6){
  x0<-c(16,82,148)[(i-1)%%3+1]; y0<-oy+11+floor((i-1)/3)*37
  v<-pred[pred$cohort==co & pred$cell_type==cts[i],];s<-perf[perf$cohort==co & perf$cell_type==cts[i],]
  stopifnot(nrow(s)==1, nrow(v)==s$n_nuclei, abs(cor(v$age,v$clock_age)-s$pearson_r)<1e-8,
            abs(mean(abs(v$age-v$clock_age))-s$MAE_years)<1e-8)
  xx<-scaleX(x0,x0+55,39,70);yy<-scaleX(y0+25,y0,12,110)
  title<-c("Excitatory neurons","Inhibitory neurons","Astrocytes","Oligodendrocytes","OPCs","Myeloid / microglial clock")[i]
  if(i==6 && ci==2)title<-"Microglia"
  lab(x0,y0-5,title,8.3);lab(x0,y0-.9,sprintf("r %.2f   MAE %.2f y   n %s",s$pearson_r,s$MAE_years,format(nrow(v),big.mark=",")),7,muted)
  ln(xx(39),yy(39),xx(70),yy(70),muted,.65,2)
  grid.points(unit(xx(v$age)/W,"npc"),unit(1-yy(v$clock_age)/H,"npc"),pch=16,size=unit(.7,"mm"),gp=gpar(col=adjustcolor(if(ci==1)teal else blue,.22)))
  a<-range(v$age);cf<-coef(lm(clock_age~age,data=v));ln(xx(a[1]),yy(cf[1]+cf[2]*a[1]),xx(a[2]),yy(cf[1]+cf[2]*a[2]),ink,1.2)
  ln(x0,y0+2,x0,y0+25);for(vv in c(25,60,100)){ln(x0-.8,yy(vv),x0,yy(vv));lab(x0-1.6,yy(vv),vv,6.6,just="right")}
  axisX(xx,y0+25,c(40,50,60,70))
 }
 lab(4,oy+42,"Predicted age (years)",7.6,just="centre",rot=90)
 lab(109,oy+85,"Chronological age (years)",7.7,just="centre")
 dev.off()
}
