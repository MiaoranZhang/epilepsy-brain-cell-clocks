# Original Figure5/scripts/plot.R. Source TSVs are in the archived locus folder.
links <- tsv("human/doc2a_links.tsv")
cts <- tsv("cortex/DOC2A_neuron_contacts.tsv")
ts <- tsv("reference/DOC2A_transcripts.tsv")
peaks <- tsv("human/local_ccres.tsv")
windows <- tsv("occupancy/peak_overlap.tsv")
pairs <- tsv("occupancy/matched_FOS_IgG.tsv")
core <- tsv("shared349_pairs.tsv")
bins <- tsv("occupancy/plot_bins_200bp.tsv")
mouse <- tsv("mouse/results/elements_mm9.tsv")
active <- tsv("cortex/NeuN_peaks.tsv")
abc <- tsv("human/ABC_doc2a.tsv")
ink <- "#203440"; grey <- "#536B76"; pale <- "#D4DDDE"; teal <- "#187F80"; blue <- "#4A7297"; red <- "#BB6846"; purple <- "#775E89"
tx <- function(x,y,s,n=8,color=ink,bold=FALSE,j="left",style=NULL)
  grid.text(s,px(x),py(y),just=j,gp=gpar(col=color,fontsize=n,fontfamily="Arial",fontface=if(!is.null(style))style else if(bold)"bold" else "plain"))
path <- function(x,y,col=ink,lw=1,lt=1) grid.lines(px(x),py(y),gp=gpar(col=col,lwd=lw,lty=lt,lineend="butt",linejoin="round"))
ln <- function(a,y,b,z,col=ink,lw=1,lt=1) path(c(a,b),c(y,z),col,lw,lt)
box <- function(a,y,b,z,col) grid.rect(px((a+b)/2),py((y+z)/2),unit((b-a),"mm"),unit((z-y),"mm"),gp=gpar(fill=col,col=NA))
pt <- function(x,y,col,shape=16,mm=2.7) grid.points(px(x),py(y),pch=shape,size=unit(mm,"mm"),gp=gpar(col=col,fill=col,lwd=1))
 title <- function(x,y,l,s){tx(x,y,l,14,bold=T);tx(x+7,y,s,10.4,bold=T)}
 sc <- function(a,b,l,r) function(x)l+(r-l)*(x-a)/(b-a)
 axis <- function(x,y,l,r,ticks,labs){ln(x(l),y,x(r),y,grey,.9);for(i in seq_along(ticks)){u<-x(ticks[i]);ln(u,y,u,y+1,grey,.9);tx(u,y+3.1,labs[i],7.1,grey,j="centre")}}
 arc <- function(a,b,y,h,col,lw=1){v<-seq(0,1,length.out=140);path(a+(b-a)*v,y-h*sin(pi*v),col,lw)}

panel_A <- function() {
 title(3,5,"A",expression(bold("Human cortical elements linked to ") * italic(DOC2A)))
 tx(3,12,"Adult L4/L5 IT accessibility–expression links and primary cortical NeuN+ chromatin contacts",8.4,grey)
 x<-sc(29780000,30442000,45,205);endpoint<-(links$prox_start[1]+links$prox_end[1])/2
 yy<-25
 tx(3,yy,"L4 / L5 IT links",8.4,bold=T);ln(45,yy,205,yy,pale,.7)
 for(i in 1:nrow(links)){
  d<-links[i,];a<-x((d$start+d$end)/2);b<-x(endpoint);col<-if(d$cell_type=="ITL4") teal else purple
  arc(a,b,yy,6,col,1.65);pt(a,yy,col,16,2.9)
  tx(a,yy+4.7,paste0(if(d$cell_type=="ITL4") "L4 IT" else "L5 IT","   r = ",sprintf("%.2f",d$corr)),7.7,col,TRUE,if(d$cell_type=="ITL4") "centre" else "right")
 }
 pt(x(endpoint),yy,ink,17,3.4);tx(x(endpoint)+2,yy+4.5,"Shared proximal anchor",7.7,ink)
 yy<-42
 tx(3,yy,"NeuN+ PLAC-seq",8.4,bold=T);ln(45,yy,205,yy,pale,.7)
 for(i in seq_len(nrow(cts))){
  d<-cts[i,];a<-x((d$start38+d$end38)/2);b<-x((d$anchor_start38+d$anchor_end38)/2);is4<-any(links$cell_type=='ITL4' & links$end>d$start38 & links$start<d$end38)
  arc(a,b,yy,2+abs(b-a)*.14,if(is4) teal else grey,if(is4) 1.7 else .85)
  box(x(d$start38),yy-.65,x(d$end38),yy+.65,if(is4) teal else grey)
 }
 box(x(cts$anchor_start38[1]),yy-.85,x(cts$anchor_end38[1]),yy+.85,ink)
 tx(45,47.5,"Four 5-kb partner bins; one contains the L4 IT element",7.7,grey)
 axis(x,51,29780000,30442000,c(298,300,302,304)*1e5,c("29.8","30.0","30.2","30.4"));tx(3,53,"hg38 chr16 (Mb)",7.7,grey)
}

panel_B <- function() {
 title(3,64,"B",expression(bold("Accessibility and FOS binding near human ") * italic(DOC2A)))
 tx(3,71,"Reference cortex and induced neurons   |   shaded bands mark the four curated TSS windows (union) and the local FOS consensus peak",7.9,grey)
 x<-sc(30004000,30026500,45,205);l<-windows[windows$region=="DOC2A_near_FOS_consensus" & windows$dataset=="consensus",]
 box(x(min(ts$tss0)-2000),75,x(max(ts$tss0)+2001),147,"#E8F2EF")
 box(x(l$start),75,x(l$end),147,"#F9E8DF")
 rows<-c(78,85,92,99,106,113,120,127)
 tx(3,rows[1],"Curated transcripts",8.1,bold=T)
 ln(x(min(ts$txStart)),78,x(max(ts$txEnd)),78,teal,1.4)
 for(v in unique(ts$tss0))ln(x(v),76.8,x(v),79.2,teal,1.7)
 tx(x(min(ts$txStart))+.3,75.4,expression(italic(DOC2A)),7.5,teal)
 pr<-links[1,];tx(x(pr$prox_start),75.2,"Proximal anchor",7.2,ink,j="centre");box(x(pr$prox_start),76.9,x(pr$prox_end),79.1,ink)
 for(i in 1:2){
   k<-c("ITL4","ITL5")[i];y<-rows[i+1];tx(3,y,paste(c("L4","L5")[i],"IT open elements"),8.1,bold=T);ln(45,y,205,y,pale,.65)
   d<-peaks[peaks$cell_type==k & peaks$end>30004000 & peaks$start<30026500,]
   for(j in seq_len(nrow(d)))box(x(max(30004000,d$start[j])),y-1,x(min(30026500,d$end[j])),y+1,if(i==1)teal else purple)
 }
 y<-99;tx(3,y,"NeuN+ H3K27ac",8.1,bold=T);ln(45,y,205,y,pale,.65)
 d<-active[active$assay=="H3K27ac" & active$chr38=="chr16" & active$end38>30004000 & active$start38<30026500,]
 for(i in seq_len(nrow(d)))box(x(max(30004000,d$start38[i])),y-1,x(min(30026500,d$end38[i])),y+1,blue)
 y<-105;tx(3,y,expression(bold("L5 IT ABC to ") * italic(DOC2A)),8.1,bold=T);ln(45,y,205,y,pale,.65)
 loc<-abc[abc$CellType=="L5IT" & abc$end>30004000 & abc$start<30026500,]
 stopifnot(any(loc$start==30018453))
 for(j in seq_len(nrow(loc)))box(x(max(30004000,loc$start[j])),y-1,x(min(30026500,loc$end[j])),y+1,purple)
 for(i in 1:2){
   dt<-windows[windows$region=="DOC2A_near_FOS_consensus" & windows$dataset==c("consensus","NCRM5")[i],]
   y<-c(111,117)[i];tx(3,y,c("FOS consensus","NCRM5 FOS regions")[i],8.1,bold=T)
   ln(45,y,205,y,pale,.65);box(x(dt$nearest_start),y-1.05,x(dt$nearest_end),y+1.05,if(i==1)red else ink)
   if(i==2){
     hit <- loc[loc$start < dt$nearest_end & loc$end > dt$nearest_start,]
     stopifnot(nrow(hit)==1L)
     span <- min(hit$end,dt$nearest_end) - max(hit$start,dt$nearest_start)
     tx(x(dt$nearest_end)+2,y-1.2,paste(span,"bp shared with L5 IT ABC element"),7.3,purple)
   }
 }
 materials<-c("human","hybrid_human_allele","NCRM5_FOSHu")
 d<-bins[bins$segment=="proximal" & bins$material %in% materials & bins$state=="2hrKCl" & bins$start+100>=30004000 & bins$start+100<=30026500,]
 k<-c("material","line","state","rep","segment","start","end")
 z<-merge(d[d$factor=="FOS",],d[d$factor=="IgG",],by=k)
 z$delta<-z$global_area_per_billion.x-z$global_area_per_billion.y
 agg<-aggregate(delta~material+start,z,median)
 sy<-5/max(abs(agg$delta))
 for(i in 1:3){
   u<-agg[agg$material==materials[i],];u<-u[order(u$start),]
   y<-c(125.5,135,144.5)[i];tx(3,y,c("Human FOS − IgG","Hybrid FOS − IgG","FOSHu FOS − IgG")[i],8.1,bold=T)
   ln(45,y,205,y,pale,.7);path(x(u$start+100),y-sy*u$delta,c(blue,red,purple)[i],1.15)
 }
 ln(42,144.5,42,144.5-10*sy,ink,1.0);tx(40.5,143,"10",6.8,grey,j="right")
 axis(x,150,30004000,30026500,c(30005,30010,30015,30020,30025)*1000,c("30.005","30.010","30.015","30.020","30.025"))
 tx(3,151.5,"hg38 chr16 (Mb)",7.7,grey)
 tx(45,157,"FOS minus IgG, KCl 2 h: median across library pairs; scale bar = 10 normalized units. Window width, 200 bp.",7.4,grey)
}

panel_C <- function() {
 title(3,170,"C","FOS signal across paired libraries")
 tx(3,177,"KCl 2 h   ·   pairs with FOS above matched IgG",7.8,grey)
 cols<-c(48,62,77.5,92)
 for(j in 1:4)tx(cols[j],183,c("Human","Hybrid","FOSHu","FOSCh")[j],7.7,c(blue,red,ink,ink)[j],TRUE,j="centre")
 ww<-c("RefSeq_promoter_union","DOC2A_near_FOS_consensus","shared349","ITL4_distal_CRE","ITL5_distal_CRE","technical_control")
 for(i in seq_along(ww)){
  y<-188.5+(i-1)*5.1;tx(3,y,c("Curated promoters","Local consensus peak",sprintf("%d-bp intersection",shared_bp()),"L4 IT distal element","L5 IT distal element","Positive-control locus")[i],8)
  for(j in 1:4){
   u<-pairs[pairs$state=="2hrKCl" & pairs$window==ww[i] & pairs$material==c("human","hybrid_human_allele","NCRM5_FOSHu","NCRM5_FOSCh")[j],]
   if(ww[i]=="shared349"){
    u<-core[core$state=="2hrKCl" & core$material==c("human","hybrid_human_allele","NCRM5_FOSHu","NCRM5_FOSCh")[j],]
    u$FOS_minus_IgG<-u$difference
   }
   stopifnot(nrow(u)==c(4,9,6,5)[j])
   tx(cols[j],y,paste0(sum(u$FOS_minus_IgG>0),"/",nrow(u)),8.7,c(blue,red,ink,ink)[j],TRUE,j="centre")
  }
 }
}

panel_D <- function() {
 title(101,170,"D",expression(bold("Mouse peaks around ") * italic(Doc2a)))
 pm <- subset(mouse,region=="promoter")
 pairing <- subset(tsv("mouse/results/matched_pair_reproducibility.tsv"),region=="promoter")
 n_ip <- length(unique(c(pairing$gsm_1,pairing$gsm_2)))
 mapping <- subset(tsv("mouse/results/human_linked_elements_mouse_occupancy.tsv"),ccre_id=="cCRE_180037")
 stopifnot(nrow(pm)==1L,pm$author_chips==pm$atlas_chips,nrow(mapping)==1L)
 tx(101,177,sprintf("GSE60192   ·   %d FOS/FOSB immunoprecipitations",n_ip),7.8,grey)
 x<-sc(-100,100,122,205);y<-199
 elems<-mouse[grepl("^R",mouse$region),];box(x(-2),183,x(2.164),y,"#E8F2EF")
 for(i in seq_len(nrow(elems))){
  r<-elems[i,];a<-x(r$midpoint_kb)
  ln(a-.45,y,a-.45,y-r$author_chips*1.15,teal,1.8);ln(a+.45,y,a+.45,y-r$atlas_chips*1.15,red,1.8)
 }
 ln(122,199,122,185.2,grey,.85)
 for(t in c(0,5,10)){tx(120.5,199-t*1.15,t,7,grey,j="right")}
 tx(101,193,"ChIP sets",7.6,grey)
 ln(124,181,129,181,teal,1.8);tx(130,181,"Author",7.3,teal)
 ln(147,181,152,181,red,1.8);tx(153,181,"ChIP-Atlas",7.3,red)
 axis(x,199,-100,100,c(-100,-50,0,50,100),c("−100","−50","TSS","+50","+100"))
 tx(164,207,"Distance from mouse TSS (kb, mm9)",7.9,grey,j="centre")
 tx(101,212,bquote(bold(.(sprintf("Promoter  %d/%d in each call set; recurrent upstream peak spans ",pm$author_chips,n_ip))) * italic(Aldoa)),7.4)
 tx(101,217,sprintf("Human %s: %d/%d bp with reciprocal mouse alignment",mapping$ccre_id,mapping$aligned_src_bp,mapping$source_bp),7.4,purple)
}
