# Data-driven Figure 1F. The 4 models retain the archived 6-class BH families.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2)
library(grid)
heat <- read.delim(args[1],na.strings="NA")
stopifnot(nrow(heat)==48,all(is.finite(heat$r)),all(is.finite(heat$q)))
H <- 58
ink <- "#182B39"; mid <- "#526571"; line <- "#C8D2D5"
palette <- c("#DE8E61","#8172AD","#33A18D","#5785A6","#CDB158","#B96B7A","#7A9B67","#A9AEB6")
cohorts <- c("GSE190452","Hodge")
ids <- c("Excitatory_neuron","Inhibitory_neuron","Astrocyte","Oligodendrocyte","OPC","Myeloid","Endothelial","Unresolved")
clock_types <- c("Excitatory_Neurons","Inhibitory_Neurons","Astrocytes","Oligodendrocytes","OPCs","Microglia")
mm <- function(v) unit(v,"mm")
label <- function(x,y,z,pt=8,col=ink,pos="left",font="bold",angle=0){
  grid.text(z,mm(x),mm(H-y),just=c(pos,"centre"),rot=angle,
            gp=gpar(fontfamily="Arial",fontsize=pt,fontface=font,col=col,lineheight=.96))
}
box <- function(x,y,w,h,col) grid.rect(mm(x),mm(H-y),width=mm(w),height=mm(h),
                    just=c("left","top"),gp=gpar(fill=col,col=NA))
rule <- function(x,y,a,b,col=line,wd=.65) grid.segments(mm(x),mm(H-y),mm(a),mm(H-b),gp=gpar(col=col,lwd=wd))
dot <- function(x,y,r,fill) grid.circle(mm(x),mm(H-y),r=mm(r),gp=gpar(fill=fill,col=NA))
title <- function(x,y,id,name) {label(x,y,id,13);label(x+6.3,y,name,9.4)}
ramp <- function(x,lims,pal) {
  f <- pmax(0,pmin(1,(x-lims[1])/diff(lims)))
  rgb(colorRamp(pal)(f),maxColorValue=255)
}
expression_color <- function(v) ramp(v,c(-2.5,2.5),c("#F0EDF4","#BCA7CF","#755190","#36234F"))
corr_color <- function(v) ramp(v,c(-1,1),c("#A14C50","#F7F8F4","#287F73"))
strip <- function(x,y,w,h,values,fun){
  grid.raster(as.raster(matrix(fun(values),nrow=1)),mm(x),mm(H-y),mm(w),mm(h),just=c("left","top"))
}
heatmap_panel <- function(y) {
  title(4,y,"F","Predicted and chronological age in non-epileptic controls")
  label(4,y+12.5,"Clock",7.5,mid)
  mods <- c("sc","pseudobulk_celltype","pseudobulk_celltype_bootstrapped","GMA")
  modnames <- c("Single-nucleus","Simple pseudobulk","Bootstrap pseudobulk","scAgeClock")
  cellnames <- c("Exc.","Inh.","Astro.","Oligo.","OPC","Myeloid")
  ys <- y+19.05+(0:3)*6.5
  for(i in seq_along(mods)) label(4,ys[i],modnames[i],7.7)
  w <- 13.52
  for(k in 1:2) {
    x0 <- c(40,124.8)[k]; centers <- x0+((1:6)-.5)*w
    label(mean(centers),y+7,cohorts[k],8.45,pos="centre")
    rule(x0,y+9.5,x0+w*6,y+9.5,line,1.05)
    if(k==2) cellnames[6] <- "Microglia"
    for(j in 1:6) label(centers[j],y+12.7,cellnames[j],7.0,pos="centre")
    for(i in seq_along(mods)) for(j in 1:6) {
      z <- heat[heat$cohort==cohorts[k]&heat$model==mods[i]&heat$cell_type==clock_types[j],]
      stopifnot(nrow(z)==1)
      active <- is.finite(z$r)
      color <- if(active)corr_color(z$r) else "#ECEFF0"
      box(centers[j]-w/2+.10,ys[i]-3.15,w-.20,6.3,color)
      if(active){
        value <- sprintf("%.3f", z$r)
        value <- sub("^-","\u2212", value)
        star <- if(z$q<.05)"*" else if(z$p<.05)"\u2020" else ""
        label(centers[j],ys[i],paste0(value,star),7.6,if(abs(z$r)>.67)"white" else ink,"centre")
      } else label(centers[j],ys[i],"\u2014",7.3,"#737F82","centre")
    }
  }
  label(4,y+45.6,"Pearson r",7.2);label(19.6,y+45.6,"\u22121",6.8,pos="right")
  strip(20.8,y+44.7,16,1.8,seq(-1,1,length.out=70),corr_color);label(37.9,y+45.6,"1",6.8)
  label(45.8,y+45.6,"* BH q < 0.05",7.1)
  label(70.8,y+45.6,"\u2020 P < 0.05 only",7.1)
  label(4,y+50.1,"4 control donors per cohort (Hodge microglia, 3). BH correction within each model and cohort.",7.1,mid)
}
cairo_pdf(args[2],width=210/25.4,height=H/25.4,family="Arial",bg="white",fallback_resolution=400)
grid.newpage()
heatmap_panel(4.5)
dev.off()
