# Historical Figure 4, separated by biological panel.
ink <- "#21343E"; muted <- "#50636B"; light <- "#D6DFE0"; teal <- "#207D80"
blue <- "#607D99"; red <- "#C76D4E"; b1 <- "#325C76"; b2 <- "#CA7950"
lab <- function(x,y,s,sz=8,col=ink,face="bold",just="left",rot=0)
  grid.text(s, px(x), py(y), just=just, rot=rot, gp=gpar(fontfamily="Arial",fontface=face,fontsize=sz,col=col))
ln <- function(x,y,x2,y2,col=ink,lw=.95,lt=1)
  grid.segments(px(x),py(y),px(x2),py(y2),gp=gpar(col=col,lwd=lw,lty=lt,lineend="butt"))
box <- function(x,y,w,h,col) grid.rect(px(x+w/2),py(y+h/2),unit(w,"mm"),unit(h,"mm"),gp=gpar(fill=col,col=NA))
dot <- function(x,y,col=teal,r=1.15,shape=16)
  grid.points(px(x),py(y),pch=shape,size=unit(r*2.8,"mm"),gp=gpar(col=col,fill=col,lwd=.9))
path <- function(x,y,col,lw=1.1,lt=1) grid.lines(px(x),py(y),gp=gpar(col=col,lwd=lw,lty=lt,linejoin="round"))
pan <- function(x,y,p,title){lab(x,y,p,14);lab(x+7,y,title,10)}
scaleX <- function(l,r,min,max) function(x) l+(r-l)*(x-min)/(max-min)
axisX <- function(fun,y,v,labels=v) {ln(fun(min(v)),y,fun(max(v)),y);for(i in seq_along(v)){ln(fun(v[i]),y,fun(v[i]),y+1.1);lab(fun(v[i]),y+3.5,labels[i],7,just="centre")}}
qfmt <- function(x) sprintf("%.3f",x)

panel_A <- function() {
pan(2.5,5,"A","Human IT target programs")
lab(2.5,12,"60 cases and 142 references per subclass",7.6,muted)
z <- audit_tab("program")
xx <- scaleX(25,55,-2,3)
rows <- c(28,35,45,52)
ln(xx(0),24,xx(0),54.8,light,.95,2)
lab(62.6,20,"BH q",7.7,just="centre")
for (i in seq_along(rows)) {
  st <- rep(c("L4 IT","L5 IT"),each=2)[i]; tf <- rep(c("FOSB","FOS"),2)[i]
  v <- z[z$subtype==st & z$program==paste0(tf,"_full"),]
  y <- rows[i]
  if (i%%2==1) lab(2.5,y+3.5,st,8)
  lab(13,y,tf,8.3,face="italic")
  ln(xx(v$lo),y,xx(v$hi),y,teal,1.6); dot(xx(v$effect),y,teal,1)
  lab(62.6,y,qfmt(v$q),8,just="centre")
}
axisX(xx,56,-2:3)
lab(34.5,65,"Case − reference (percentile points)",8,just="centre")
}

panel_B <- function() {
pan(71,5,"B",expression(bold("Mouse cortical ") * italic(Doc2a)))
lab(71,12,"GSE60049  ·  two biological blocks",7.6,muted)
ln(71.5,19,75,19,blue,1.8); lab(76,19,"Control",7.5)
ln(87.2,19,90.7,19,red,1.8); lab(91.8,19,expression(italic(Fos) * bold(" shRNA")),7.5)
dot(111,19,muted,.75); lab(113.1,19,"B1",7.4)
dot(122.4,19,muted,.8,17); lab(124.6,19,"B2",7.4)
a <- audit_tab("arrays")
xx <- scaleX(82,133,0,6); yy <- scaleX(55.5,24,6.65,9)
for (g in c("control","c-Fos")) for (i in 1:2) {
  v <- a[a$treatment==g & a$bio_rep==i,]; v <- v[order(v$hours),]
  cc <- if (g=="control") blue else red
  path(xx(v$hours),yy(v$Doc2a_log2),cc,1.25,if(i==1) 1 else 3)
  dot(xx(v$hours),yy(v$Doc2a_log2),cc,.92,if(i==1) 16 else 17)
}
for (y in 7:9) {ln(81,yy(y),82,yy(y)); lab(79.9,yy(y),y,7.5,just="right")}
ln(82,yy(9),82,56); axisX(xx,56,c(0,1,3,6))
lab(73.3,40,"log2 intensity",7.8,rot=90,just="centre")
lab(107,65,"Hours after KCl",8,just="centre")
}

panel_C <- function() {
pan(140,5,"C",expression(bold("Response to ") * italic(Fos) * bold(" knockdown")))
lab(140,12,expression(bold("Mouse ") * italic(Doc2a) * bold("  ·  block-adjusted 95% CI")),7.6,muted)
z <- audit_tab("effects"); z <- z[z$hours!="equal_weight_four_times",]
xx <- scaleX(151,192,-1,.25)
ln(xx(0),24,xx(0),54.8,light,.95,2); lab(202,20,"BH q",7.7,just="centre")
for (i in seq_len(nrow(z))) {
  v <- z[i,]; y <- seq(28,52,length.out=4)[i]
  lab(140,y,paste0(v$hours," h"),8)
  ln(xx(v$lower),y,xx(v$upper),y,red,1.6); dot(xx(v$log2FC),y,red,1)
  lab(202,y,qfmt(v$q_four_times),8,just="centre")
}
axisX(xx,56,c(-1,-.5,0,.25),c("−1","−0.5","0","+0.25"))
lab(174,65,"Knockdown − control (log2 expression)",8,just="centre")
}

panel_D <- function() {
pan(2.5,76,"D","ChIP enrichment by locus")
lab(2.5,83,"Stimulated mouse neurons  ·  matched input",7.6,muted)
dot(6,90,teal,.9); lab(8.2,90,"Promoter",7.7)
dot(27,90,muted,.95,18); lab(29.4,90,"Positive-control locus",7.7)
z <- audit_tab("paired_loci"); xx <- scaleX(22,65,-.45,5.12)
ln(xx(0),94,xx(0),120,light,.95,2)
for (i in seq_len(nrow(z))) {
  v <- z[i,]; y <- c(97,103,112,118)[i]
  lab(2.5,y,paste(v$factor,paste0("B",v$batch)),8)
  ln(xx(log2(v$chip_over_input)),y,xx(log2(v$ratio)),y,light,1.6)
  dot(xx(log2(v$chip_over_input)),y,teal,1)
  dot(xx(log2(v$ratio)),y,muted,1.1,18)
}
axisX(xx,123,0:5,2^(0:5))
lab(43,132,"ChIP / input (fold)",8,just="centre")
}

panel_E <- function() {
pan(71,76,"E",expression(bold("ChIP signal at the mouse ") * italic(Doc2a) * bold(" locus")))
ln(161.3,76,166,76,b1,1.65); lab(167.2,76,"Sample 3",7.7)
ln(185,76,189.7,76,b2,1.65); lab(191,76,"Sample 4",7.7)
tt <- audit_tab("tracks"); xx <- scaleX(96,207,-9.066,23.934)
box(xx(-2),86.5,xx(2.164)-xx(-2),27,"#E1F0EB")
lab(xx(.082),83,"Promoter",7.4,teal,just="centre")
ln(93.8,82.8,93.8,87.6,ink,1.1); lab(91.7,85.2,"0.1 RPM",7,just="right")
for (i in 1:3) {
  k <- c("sc52","sc7202","sc48")[i]; v <- tt[tt$antibody==k,]; y <- c(91,100.6,110.2)[i]
  ln(96,y,207,y,light,.75)
  lab(71.5,y,paste(if(i<3) "FOS" else "FOSB",k),7.9)
  for (b in 3:4) {
    h <- v[v$batch==b,]
    path(xx(h$kb),y-h$difference*48,if(b==3) b1 else b2,1.05)
  }
}
for (i in 1:3) {
  g <- c("Doc2a","Ino80e","Hirip3")[i]
  l <- c(0,4.880,14.419)[i]; r <- c(5.153,14.820,17.570)[i]; y <- c(117,120.8,117)[i]
  ln(xx(l),y,xx(r),y,if(i==1) teal else muted,2.1)
  lab(xx((l+r)/2),y-2,g,7.5,face="italic",just="centre")
}
axisX(xx,123,c(-5,0,5,10,15,20))
lab(151.5,132,expression(bold("Distance from the ") * italic(Doc2a) * bold(" transcription start site (kb)")),8,just="centre")
}
