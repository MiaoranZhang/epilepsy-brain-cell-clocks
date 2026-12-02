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
suppressPackageStartupMessages({library(ggplot2);library(data.table);library(scattermore)})
font<-'Arial';ink<-'#162431';blue<-'#4A83A5';red<-'#D76B48'
theme_set(theme_classic(base_size=8,base_family=font)+theme(
 text=element_text(family=font,face='bold',colour=ink),axis.text=element_text(face='bold',colour=ink,size=7),axis.title=element_text(size=7.3),
 axis.line=element_line(linewidth=.52),axis.ticks=element_line(linewidth=.45),axis.ticks.length=unit(1,'mm'),
 plot.title.position='plot',plot.title=element_text(size=10,face='bold',margin=margin(b=1)),
 plot.subtitle=element_text(size=7.5,face='bold',lineheight=1,margin=margin(b=2)),
 strip.background=element_rect(fill='#edf1f4',colour=NA),strip.text=element_text(size=6.3,margin=margin(1.5,0,1.5,0)),
 legend.text=element_text(size=6.4),legend.title=element_text(size=6.8),legend.key.size=unit(2.7,'mm'),
 legend.margin=margin(0,0,0,0),legend.box.margin=margin(0,0,0,0),plot.margin=margin(2.5,3,2,3),
 panel.spacing=unit(1,'mm')))
order_st<-c('L2/3 IT','L4 IT','L5 IT','L6 IT','L6 IT Car3','L5 ET','L5/6 NP','L6 CT','L6b','unresolved')
# Figure 1 atlas hues, extended for the finer excitatory-neuron taxonomy.
pal<-setNames(c('#DE8E61','#33A18D','#5785A6','#8172AD','#B96B7A','#CDB158','#7A9B67','#35677D','#99694E','#B5B7BE'),order_st)
cluster_pal<-setNames(c('#DE8E61','#5785A6','#33A18D','#8172AD','#CDB158',
 '#B96B7A','#7A9B67','#35677D','#EFA07F','#A694BC','#A56842','#539EAC',
 '#AA8C37','#4C7563','#815670','#B38094','#576B84','#88B5AF','#8E735E','#67754E'),as.character(0:19))
lab<-function(v)ifelse(v=='unresolved','Unresolved',v)
u<-fread(nuclei_file)
stopifnot(nrow(u)==357621,!anyDuplicated(u$cell_id))
u[,cluster:=factor(cluster,levels=as.character(0:19))];u[,identity:=factor(identity,levels=order_st)]
set.seed(20261118);u<-u[sample.int(.N)]
span<-1.055*max(diff(range(u$UMAP1)),diff(range(u$UMAP2)))
xl<-mean(range(u$UMAP1))+c(-.5,.5)*span;yl<-mean(range(u$UMAP2))+c(-.5,.5)*span
umap<-function(col,palette,title,sub){
 h<-u[,.(x=median(UMAP1),y=median(UMAP2)),by=col]
 h[,txt:=lab(as.character(get(col)))]
 h[,label_vjust:=.5]
 if(col=='cluster'){h[txt=='0',label_vjust:=1];h[txt=='3',label_vjust:=0]}
 q<-ggplot(u,aes(UMAP1,UMAP2,colour=.data[[col]]))+
   geom_scattermore(pointsize=1.05,pixels=c(850,850))+
   geom_label(data=h,aes(x,y,label=txt,vjust=label_vjust),inherit.aes=FALSE,family=font,fontface='bold',size=if(col=='cluster')2.05 else 1.88,
    lineheight=.9,label.padding=unit(.025,'lines'),fill='#FFFFFFCE',colour=ink,linewidth=0)+
   scale_colour_manual(values=palette,labels=lab,drop=FALSE,name=NULL)+coord_fixed(xlim=xl,ylim=yl,expand=FALSE)+
   labs(title=title,subtitle=sub,x=NULL,y=NULL)+theme(axis.text=element_blank(),axis.line=element_blank(),axis.ticks=element_blank(),
    legend.position='bottom',legend.key.width=unit(2.8,'mm'),legend.key.height=unit(2.6,'mm'),legend.spacing.x=unit(.1,'mm'),
    legend.text=element_text(size=6.2,margin=margin(r=1)),legend.box.spacing=unit(0,'mm'))+
   guides(colour=guide_legend(nrow=if(col=='cluster')2 else 3,byrow=TRUE,override.aes=list(size=2,alpha=1)))
 q
}
A=umap('cluster',cluster_pal,'A   Joint clusters','357,621 nuclei  |  206 donors')+theme(plot.title=element_text(size=9.2),plot.subtitle=element_text(size=6.7),legend.text=element_text(size=5.8),plot.margin=margin(0,1,1,2))+
 guides(colour=guide_legend(nrow=2,byrow=TRUE,override.aes=list(size=1.65,alpha=1)))+theme(legend.key.width=unit(2.05,'mm'),legend.spacing.x=unit(0,'mm'),legend.key.spacing.x=unit(.25,'mm'))
Bp=umap('identity',pal,'B   Excitatory subclasses','9 assigned subclasses  |  gray: unresolved')+
 theme(plot.title=element_text(size=9.2),plot.subtitle=element_text(size=6.7),legend.text=element_text(size=5.8),plot.margin=margin(1,1,0,2),legend.key.width=unit(2.05,'mm'),legend.key.spacing.x=unit(.25,'mm'))+
 guides(colour=guide_legend(nrow=3,byrow=TRUE,override.aes=list(size=1.65,alpha=1)))

stopifnot(length(unique(u$sample))==206L, nlevels(droplevels(u$cluster))==20L,
          nlevels(droplevels(u$identity))==10L, sum(u$identity!="unresolved")==295736L)
for (letter in intersect(selection,c("3A","3B"))) {
    plot <- if (letter=="3A") A else Bp
    for (ext in c("pdf","png")) {
        open_panel("Figure3",substring(letter,2),ext,76,81)
        print(plot)
        dev.off()
    }
}
