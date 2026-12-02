# Draw each atlas and marker panel directly from nucleus coordinates and marker statistics.
# Arguments: discovery coordinate directory, Hodge coordinate directory, result table directory, output.
library(grid)
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==4)
discovery <- args[1]
validation <- args[2]
tables <- args[3]
output <- args[4]
gse <- read.csv(gzfile(file.path(discovery,"atlas_all_nuclei_UMAP.csv.gz")))
hodge <- read.csv(gzfile(file.path(validation,"Hodge_UMAP.csv.gz")))
markers1 <- read.csv(file.path(tables,"marker_dotplots.csv"))
markers2 <- read.csv(file.path(tables,"control_benchmark","Hodge_marker_dotplots.csv"))
coverage <- subset(read.csv(file.path(tables,"coverage.csv")),case==1)
genes <- read.csv(file.path(tables,"marker_plot_order.csv"))$gene
stopifnot(nrow(gse)==65207, nrow(hodge)==15928, !anyDuplicated(gse$cell_id), !anyDuplicated(hodge$cell_id))
H <- 55
ink <- "#182B39"; mid <- "#526571"; line <- "#C8D2D5"
palette <- c("#DE8E61","#8172AD","#33A18D","#5785A6","#CDB158","#B96B7A","#7A9B67","#A9AEB6")
cohorts <- c("GSE190452","Hodge")
ids <- c("Excitatory_neuron","Inhibitory_neuron","Astrocyte","Oligodendrocyte","OPC","Myeloid","Endothelial","Unresolved")
clock_types <- c("Excitatory_Neurons","Inhibitory_Neurons","Astrocytes","Oligodendrocytes","OPCs","Microglia")
mm <- function(v) unit(v,"mm")
label <- function(x,y,z,pt=8,col=ink,pos="left",font="bold",angle=0){
  grid.text(z,mm(x - origin),mm(H-y),just=c(pos,"centre"),rot=angle,
            gp=gpar(fontfamily="Arial",fontsize=pt,fontface=font,col=col,lineheight=.96))
}
box <- function(x,y,w,h,col) grid.rect(mm(x - origin),mm(H-y),width=mm(w),height=mm(h),
                    just=c("left","top"),gp=gpar(fill=col,col=NA))
rule <- function(x,y,a,b,col=line,wd=.65) grid.segments(mm(x - origin),mm(H-y),mm(a - origin),mm(H-b),gp=gpar(col=col,lwd=wd))
dot <- function(x,y,r,fill) grid.circle(mm(x - origin),mm(H-y),r=mm(r),gp=gpar(fill=fill,col=NA))
title <- function(x,y,id,name) {label(x,y,id,13);label(x+6.3,y,name,9.4)}
ramp <- function(x,lims,pal) {
  f <- pmax(0,pmin(1,(x-lims[1])/diff(lims)))
  rgb(colorRamp(pal)(f),maxColorValue=255)
}
expression_color <- function(v) ramp(v,c(-2.5,2.5),c("#F0EDF4","#BCA7CF","#755190","#36234F"))
corr_color <- function(v) ramp(v,c(-1,1),c("#A14C50","#F7F8F4","#287F73"))
strip <- function(x,y,w,h,values,fun){
  grid.raster(as.raster(matrix(fun(values),nrow=1)),mm(x - origin),mm(H-y),mm(w),mm(h),just=c("left","top"))
}
# Rasterize only the points. Draw all nuclei in reproducibly shuffled order,
# with equal scales on both axes; retain native vectors for text and legends.
draw_umap <- function(atlas,levels,x,y,size){
  set.seed(20261115)
  atlas <- atlas[sample.int(nrow(atlas)),]
  ix <- match(atlas$cell_type,levels)
  stopifnot(!anyNA(ix),all(is.finite(atlas$UMAP_1)),all(is.finite(atlas$UMAP_2)))
  rx <- range(atlas$UMAP_1); ry <- range(atlas$UMAP_2)
  span <- max(diff(rx),diff(ry))*1.055
  side <- 900
  px <- as.integer(round(((atlas$UMAP_1-mean(rx))/span+.5)*(side-1)))+1L
  py <- as.integer(round((.5-(atlas$UMAP_2-mean(ry))/span)*(side-1)))+1L
  dots <- matrix("#FFFFFF",side,side)
  # A thin halo and opaque centre keep isolated and overlapping nuclei visible.
  halo <- rgb((col2rgb(palette)[1,]+255)/2,(col2rgb(palette)[2,]+255)/2,
              (col2rgb(palette)[3,]+255)/2,maxColorValue=255)
  for(dx in -2:2) for(dy in -2:2) if(dx^2+dy^2<=5) dots[cbind(py+dy,px+dx)] <- halo[ix]
  for(dx in -1:1) for(dy in -1:1) dots[cbind(py+dy,px+dx)] <- palette[ix]
  grid.raster(as.raster(dots),mm(x - origin),mm(H-y),mm(size),mm(size),just=c("left","top"),interpolate=TRUE)
}
atlas_panel <- function(y,k,atlas,table_letter){
  co <- cohorts[k]
  levels <- ids
  if(k==2) levels[6] <- "Microglia"
  short <- c("Exc.","Inh.","Astro.","Oligo.","OPC",if(k==1)"Myeloid" else "Microglia","Endo.","Unres.")
  long <- c("Exc. neurons","Inh. neurons","Astrocytes","Oligodendrocytes","OPCs",short[6],"Endothelial","Unresolved")
  title(4,y,table_letter,co)
  label(4,y+5.2,paste(format(nrow(atlas),big.mark=","),"nuclei"),7.8,mid)
  draw_umap(atlas,levels,4,y+7.7,41.8)
  rule(5.8,y+46.4,12.6,y+46.4,mid,.9);rule(5.8,y+46.4,5.8,y+39.6,mid,.9)
  label(9.3,y+48.25,"UMAP 1",5.3,mid,"centre")
  label(3.75,y+42.9,"UMAP 2",5.3,mid,"centre",angle=90)
  label(49,y+3,"Epilepsy coverage",8)
  label(49,y+8.2,"Class",6.7,mid)
  label(76.0,y+8.2,"Donors",6.7,mid,"right")
  label(90.4,y+8.2,"Nuclei",6.7,mid,"right")
  rule(49,y+10.5,90.4,y+10.5)
  yy <- y+13.5+(0:7)*4.18
  cases <- if(k==1) atlas[atlas$condition=="TLE",] else atlas[atlas$case==1,]
  donor <- if(k==1) cases$donor_id else cases$donor
  cases$cell_type <- factor(cases$cell_type,levels=levels)
  n_nuclei <- as.integer(table(cases$cell_type))
  n_donors <- as.integer(tapply(donor,cases$cell_type,function(z) length(unique(z))))
  d <- coverage[coverage$cohort==co,]
  check <- match(clock_types,d$cell_type)
  stopifnot(identical(n_nuclei[1:6],d$n_nuclei[check]),identical(n_donors[1:6],d$n_donors[check]))
  for(i in 1:8) {
    dot(49.95,yy[i],.72,palette[i])
    label(52,yy[i],short[i],7.3)
    label(76,yy[i],n_donors[i],7.4,pos="right")
    label(90.4,yy[i],format(n_nuclei[i],big.mark=","),7.4,pos="right")
  }
}
marker_panel <- function(y,k,markers,marker_letter){
  co <- cohorts[k]
  levels <- ids
  if(k==2) levels[6] <- "Microglia"
  short <- c("Exc.","Inh.","Astro.","Oligo.","OPC",if(k==1)"Myeloid" else "Microglia","Endo.","Unres.")
  long <- c("Exc. neurons","Inh. neurons","Astrocytes","Oligodendrocytes","OPCs",short[6],"Endothelial","Unresolved")
  title(95,y,marker_letter,if(k==1)"Discovery cohort markers" else "Validation cohort markers")
  m <- subset(markers,view=="cell_type")
  stopifnot(nrow(m)==length(levels)*length(genes),all(levels %in% m$label),all(genes%in%m$gene))
  stopifnot(!anyDuplicated(m[c("gene","label")]), all(m$pct_expressed >= 0 & m$pct_expressed <= 100))
  n <- m$n_cells * m$pct_expressed / 100
  stopifnot(max(abs(n-round(n))) < 1e-7)
  standardized <- ave(log1p(m$avg_expression), m$gene, FUN=function(v) (v-mean(v))/sd(v))
  stopifnot(max(abs(m$scaled_avg-pmin(2.5,pmax(-2.5,standardized)))) < 1e-8)
  yy <- y+9.6+(0:7)*3.46
  gx <- 121.8+(0:13)*6.16+(0:13)%/%2*.36
  abb <- c("Exc.","Inh.","Astro.","Oligo.","OPC",if(k==1)"Myel." else "Micr.","Endo.")
  for(b in 1:7) {
    xx <- gx[2*b-1:0]
    box(min(xx)-2.8,y+3.25,diff(range(xx))+5.6,3.9,"#EEF2F2")
    label(mean(xx),y+5.1,abb[b],6.9,pos="centre")
  }
  for(i in 1:8) label(95,yy[i],long[i],7.25)
  dot(gx[match(m$gene,genes)],yy[match(m$label,levels)],1.40*sqrt(m$pct_expressed/100),expression_color(m$scaled_avg))
  for(i in seq_along(genes)) label(gx[i]+.55,y+36.8,genes[i],6.7,pos="right",font="italic",angle=60)
  label(95,y+47.5,"Expressed (%)",6.9)
  for(i in 1:3) {
    n <- c(25,50,100)[i]; xx <- c(115.5,125,134.5)[i]
    dot(xx,y+47.5,1.40*sqrt(n/100),mid);label(xx+1.9,y+47.5,n,6.45)
  }
  label(147.7,y+47.5,"Scaled expression",6.9)
  strip(176.5,y+46.75,16,1.5,seq(-2.5,2.5,length.out=60),expression_color)
  label(175.7,y+47.5,"−2.5",6.4,pos="right");label(193.6,y+47.5,"2.5",6.4)
}
for (i in seq_len(2)) {
  atlas <- list(gse,hodge)[[i]]
  markers <- list(markers1,markers2)[[i]]
  letter <- c("B","D")[i]
  origin <- 0
  cairo_pdf(file.path(output,paste0("Figure1",letter,".pdf")),width=94/25.4,height=H/25.4,family="Arial",bg="white")
  grid.newpage()
  atlas_panel(4,i,atlas,letter)
  dev.off()
  letter <- c("C","E")[i]
  origin <- 91
  cairo_pdf(file.path(output,paste0("Figure1",letter,".pdf")),width=118/25.4,height=H/25.4,family="Arial",bg="white")
  grid.newpage()
  marker_panel(4,i,markers,letter)
  dev.off()
}
