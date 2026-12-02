# Called by run.py with resolved archive paths. One fresh device per panel and format.
argv <- commandArgs(trailingOnly=TRUE)
stopifnot(length(argv)==3L)
nuclei_file <- argv[1]; archive <- argv[2]; selection <- strsplit(argv[3],",",fixed=TRUE)[[1]]
library(grid)
open_panel <- function(figure, letter, ext, width_mm, height_mm) {
  directory <- file.path(archive,"figures",figure,"panels")
  dir.create(directory,recursive=TRUE,showWarnings=FALSE)
  destination <- file.path(directory,paste0(figure,letter,".",ext))
  if (ext=="pdf") {
    cairo_pdf(destination,width=width_mm/25.4,height=height_mm/25.4,family="Arial",bg="white")
  } else {
    png(destination,width=width_mm,height=height_mm,units="mm",res=320,type="cairo",bg="white")
  }
}
source2 <- file.path(archive,"results/FigureS2")
ink <- "#21343E"; muted <- "#50636B"; light <- "#D6DFE0"; teal <- "#207D80"
blue <- "#607D99"; red <- "#C76D4E"; b1 <- "#325C76"; b2 <- "#CA7950"
W <- 210
lab <- function(x,y,s,sz=8,col=ink,face="bold",just="left",rot=0)
 grid.text(s,x/W,1-(y-origin)/H,just=just,rot=rot,gp=gpar(fontfamily="Arial",fontface=face,fontsize=sz,col=col))
ln <- function(x,y,x2,y2,col=ink,lw=.95,lt=1)
 grid.segments(x/W,1-(y-origin)/H,x2/W,1-(y2-origin)/H,gp=gpar(col=col,lwd=lw,lty=lt,lineend="butt"))
box <- function(x,y,w,h,col) grid.rect((x+w/2)/W,1-(y+h/2-origin)/H,width=w/W,height=h/H,gp=gpar(fill=col,col=NA))
dot <- function(x,y,col=teal,r=1.15,shape=16)
 grid.points(unit(x/W,"npc"),unit(1-(y-origin)/H,"npc"),pch=shape,size=unit(r*2.8,"mm"),gp=gpar(col=col,fill=col,lwd=.9))
path <- function(x,y,col,lw=1.1,lt=1) grid.lines(x/W,1-(y-origin)/H,gp=gpar(col=col,lwd=lw,lty=lt,linejoin="round"))
pan <- function(x,y,p,title){lab(x,y,p,14);lab(x+7,y,title,10)}
scaleX <- function(l,r,min,max) function(x) l+(r-l)*(x-min)/(max-min)
axisX <- function(fun,y,v,labels=v) {ln(fun(min(v)),y,fun(max(v)),y);for(i in seq_along(v)){ln(fun(v[i]),y,fun(v[i]),y+1.1);lab(fun(v[i]),y+3.5,labels[i],7,just="centre")}}
draw_contrasts <- function() {
z<-read.delim(file.path(source2,"donor_contrasts.tsv"))
stopifnot(nrow(z)==4, !anyDuplicated(z[c("gene","contrast")]),
          setequal(z$gene,c("FOS","FOSB")), setequal(z$BH_family,c(16420,17790)))
pan(3,5,"A","Whole-class excitatory-neuron donor contrasts")
for(i in 1:2){left<-c(8,109)[i];kind<-c("case_four","case_interaction_Hodge_vs_HVS")[i];vv<-z[z$contrast==kind,]
 lab(left,14,if(i==1)"Common four-cohort case effect" else "Hodge × case relative to HVS",9.2)
 lab(left,20,paste0("BH across ",format(unique(vv$BH_family),big.mark=",")," genes"),7.6,muted)
 xx<-scaleX(left+18,left+73,0,5);ln(xx(0),23,xx(0),38,light,1)
 for(k in 1:2){gene<-c("FOSB","FOS")[k];v<-vv[vv$gene==gene,];yy<-c(27,35)[k]
  lab(left,yy,gene,8.5,face="italic");ln(xx(0),yy,xx(v$logFC),yy,light,1.7);dot(xx(v$logFC),yy,teal,1.2);lab(left+78,yy,paste0("q ",sprintf("%.3f",v$FDR)),7.4)}
 axisX(xx,41,0:5);lab(left+46,50,"edgeR coefficient (log2 scale)",7.7,just="centre")
}
}
draw_coverage <- function() {
pan(3,61,"B",expression(italic(FOS) * bold(" detection among L5 ET donors")))
z<-read.delim(file.path(source2,"L5_ET_coverage.tsv"))
for(i in 1:4){left<-c(18,66,114,162)[i];co<-c("GSE190452","Hodge","HVS","HBCC")[i];sub<-z[z$cohort==co,]
 lab(left+17,71,co,9,just="centre");yy<-scaleX(100,77,0,1);ln(left,100,left+35,100)
 for(k in 0:1){v<-sub[sub$case==k,];x<-left+3+18*k;frac<-v$FOS_nonzero/v$donors
 if(frac>0)box(x,yy(frac),12,100-yy(frac),if(k==0)blue else red)
 lab(x+6,yy(frac)-2.2,paste0(v$FOS_nonzero,"/",v$donors),8,just="centre")
 lab(x+6,104,if(k==0)"Reference" else "Epilepsy",6.9,just="centre")}
 if(i==1){ln(left,77,left,100);for(j in c(0,.5,1))lab(left-2,yy(j),paste0(j*100,"%"),7,just="right")}
}
stopifnot(nrow(z)==8,!anyDuplicated(z[c("case","cohort")]),all(z$FOS_nonzero<=z$donors))
cases<-z[z$case==1,]
nmax<-cases$FOS_max[cases$cohort=="Hodge"];ntotal<-sum(cases$FOS_sum)
stopifnot(nmax==295,ntotal==477)
lab(10,113,sprintf("One Hodge case contributed %d of %d L5 ET case counts (%.1f%%).",nmax,ntotal,100*nmax/ntotal),8,muted)
}
for (letter in intersect(selection,c("S2A","S2B"))) {
    origin <- if (letter=="S2A") 0 else 56
    H <- if (letter=="S2A") 55 else 62
    draw <- if (letter=="S2A") draw_contrasts else draw_coverage
    for (ext in c("pdf","png")) {
        open_panel("FigureS2",substring(letter,3),ext,W,H)
        grid.newpage()
        draw()
        dev.off()
    }
}
