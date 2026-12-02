# Submission Figure 4, biological panel positions. Source coordinates in mm.
ink <- "#21343E"
muted <- "#50636B"
light <- "#D6DFE0"
teal <- "#207D80"
purple <- "#775E89"
red <- "#C76D4E"
blue <- "#607D99"
ux <- function(x) unit(x, "mm")
uy <- function(y) unit(1, "npc") - unit(y, "mm")
tx <- function(x,y,text,size=8,col=ink,face="bold",just="left",rot=0) {
  grid.text(text, ux(mx(x)), uy(my(y)), just=just, rot=rot,
            gp=gpar(fontfamily="Arial",fontface=face,fontsize=size*fs,col=col))
}
seg <- function(x1,y1,x2,y2,col=ink,lw=1,lty=1) {
  grid.segments(ux(mx(x1)),uy(my(y1)),ux(mx(x2)),uy(my(y2)),
                gp=gpar(col=col,lwd=lw,lty=lty,lineend="butt"))
}
path <- function(x,y,col=ink,lw=1,lty=1) {
  grid.lines(ux(mx(x)),uy(my(y)),gp=gpar(col=col,lwd=lw,lty=lty,lineend="butt",linejoin="round"))
}
rect <- function(x1,y1,x2,y2,col) {
  grid.rect(ux(mx((x1+x2)/2)),uy(my((y1+y2)/2)),ux(abs(mx(x2)-mx(x1))),ux(abs(my(y2)-my(y1))),gp=gpar(fill=col,col=NA))
}
dot <- function(x,y,col,r=1,pch=16) {
  grid.points(ux(mx(x)),uy(my(y)),pch=pch,size=ux(2.8*r),gp=gpar(col=col,fill=col,lwd=1))
}
titlep <- function(x,y,letter,text) {
  tx(x,y,letter,13.5)
  tx(x+6,y,text,9.3)
}
sc <- function(from,to,left,right) function(x) left+(right-left)*(x-from)/(to-from)
  muted <- "#50636B"; pale <- "#D6DFE0"; teal <- "#207D80"
  blue <- "#607D99"; rust <- "#C76D4E"; sample3 <- "#325C76"; sample4 <- "#CA7950"

  axis_x <- function(map, y, ticks, labels = ticks) {
    seg(map(min(ticks)), y, map(max(ticks)), y)
    for (i in seq_along(ticks)) {
      x <- map(ticks[i])
      seg(x, y, x, y + 1)
      tx(x, y + 3, labels[i], 7.4, just = "centre")
    }
  }

# Local coordinates on the blank panel canvas. No external page or image is opened.
frame <- function(x,y,X,Y,sx,sy,font=1) {
 mx <<- function(v) X-origin_x+(v-x)*sx
 my <<- function(v) Y-origin_y+(v-y)*sy
 fs <<- font
}

panel_A <- function() {
frame(3,4,2,4,.88,1,.90)
  # Point estimates, robust intervals and multiplicity-adjusted P values all use the main model.
  titlep(3, 4, "A", "Human IT target programs")
  tx(3, 9.3, "GSE190452 · Hodge · HVS · HBCC", 7.6, muted)
  programs <- subset(audit_tab("program"), mode == "all")
  xx <- sc(-2, 3, 26, 55)
  rows <- c(19, 24.7, 31.8, 37.5)
  seg(xx(0), 16.5, xx(0), 39, pale, 1, 2)
  tx(63, 14, "BH q", 7.6, just = "centre")
  for (i in seq_along(rows)) {
    subtype <- rep(c("L4 IT", "L5 IT"), each = 2)[i]
    tf <- rep(c("FOSB", "FOS"), 2)[i]
    v <- programs[programs$subtype == subtype & programs$program == paste0(tf, "_full"), ]
    stopifnot(nrow(v) == 1L, v$n_case == 60, v$n_reference == 142)
    y <- rows[i]
    if (i %% 2 == 1) tx(3, y + 2.8, subtype, 8)
    tx(14.2, y, tf, 8, face = "italic")
    seg(xx(v$lo), y, xx(v$hi), y, teal, 1.6)
    dot(xx(v$effect), y, teal, .88)
    tx(63, y, sprintf("%.3f", v$q), 8, just = "centre")
  }
  axis_x(xx, 40.7, -2:3)
  tx(34, 48.1, "Case − reference (percentile points)", 7.8, just = "centre")
}

panel_B <- function() {
frame(0,-3,63,4,.53,.52,.89)
local({
a <- audit_tab("arrays")
e <- subset(audit_tab("effects"),gene=="Doc2a" & mode=="biorep_number_sensitivity" & hours!="equal_weight_four_times")
a$block <- factor(a$bio_rep)
a$cell <- interaction(a$treatment,a$hours)
fit <- lm(Doc2a_log2 ~ cell + block,data=a)
times <- c(0,1,3,6)
group_mean <- function(trt) sapply(times,function(h) {
  d <- subset(a,treatment==trt & hours==h)
  stopifnot(nrow(d)==2,nlevels(droplevels(d$block))==2)
  mean(predict(fit,newdata=d))
})
control <- group_mean("control"); kd <- group_mean("c-Fos")
e <- e[match(times,e$hours),]
stopifnot(all(abs(kd-control-e$log2FC)<1e-8),nrow(a)==16)

tx(0,-3,"B",13.5); tx(10,-3,expression(italic(Doc2a)*bold(" after ")*italic(Fos)*bold(" knockdown")),9.3)
tx(0,5,"GSE60049",7.6,muted)
blue <- "#476B8C"; rust <- "#B96241"; fill <- "#B7D8D3"
line <- seg
point <- function(x,y,col,shape) dot(x,y,col,.7,shape)
lab <- function(x,y,s,size=8,col=ink,just="centre",rot=0) tx(x,y,s,size,col,just=just,rot=rot)
bar <- function(x,y,w,h,col) rect(x-w/2,y-h/2,x+w/2,y+h/2,col)
X <- function(t) 25+17*t
left <- function(v) 77-(v-5.5)*55/3.4
right <- function(v) 77-(v+1)*55/1.5
 line(12,13,19,13,blue,2);point(15.5,13,blue,16);lab(21,13,"Control",8,just="left")
 line(52,13,59,13,rust,2);point(55.5,13,rust,17);lab(61,13,expression(italic(Fos)*bold(" shRNA")),8,just="left")
 bar(97,13,5,2.8,fill);line(97,10.7,97,15.3,teal,1);lab(101,13,"KD − control",8,teal,just="left")
 x <- X(times); y0 <- right(0)
 for(i in seq_along(times)){
  v <- e[i,]; y <- right(v$log2FC)
  bar(x[i],(y+y0)/2,7,abs(y-y0),fill)
 }
 line(18,y0,135,y0,"#669494",.85,2)
 for(i in seq_along(times)){
  v <- e[i,]; lo <- right(v$lower); hi <- right(v$upper)
  line(x[i],hi,x[i],lo,teal,1.35)
  for(y in c(lo,hi)) line(x[i]-1.4,y,x[i]+1.4,y,teal,1.35)
  lab(x[i],lo+3.2,sprintf("q %.3f",v$q_four_times),7.8,teal)
 }
 for(g in c("control","kd")){
  y <- left(if(g=="control") control else kd); col <- if(g=="control") blue else rust
  path(x,y,col,1.6)
  point(x,y,col,if(g=="control") 16 else 17)
 }
 line(18,22,18,77);line(18,77,135,77);line(135,22,135,77,teal)
 for(v in c(6,7,8)){line(17,left(v),18,left(v));lab(15.7,left(v),sprintf("%.1f",v),8,just="right")}
 for(v in c(-1,-.5,0,.5)){line(135,right(v),136,right(v),teal);lab(137,right(v),if(v==0)"0" else sprintf("%.2f",v),8,teal,"left")}
 for(i in seq_along(times)){line(x[i],77,x[i],78);lab(x[i],81,times[i],8.4)}
 lab(5.5,50,"Expression (log2)",8.6,rot=90)
 lab(151,50,"KD − control (log2)",8.6,teal,rot=90)
 lab(77,86,"Hours after KCl",9)


})
}

panel_C <- function() {
frame(3,55.7,148,4,.91,1,.90)
  titlep(3, 55.7, "C", "ChIP enrichment by locus")
  tx(3, 61, "GSE60192", 7.6, muted)
  dot(4.8, 66.1, teal, .82); tx(7, 66.1, "Promoter", 7.5)
  dot(26, 66.1, muted, .9, 18); tx(28.3, 66.1, "Positive control", 7.5)
  loci <- audit_tab("paired_loci")
  stopifnot(nrow(loci) == 4)
  xx <- sc(-.45, 5.12, 24, 65)
  seg(xx(0), 68.8, xx(0), 89.2, pale, 1, 2)
  for (i in seq_len(nrow(loci))) {
    v <- loci[i, ]; y <- c(71, 76, 82.5, 87.5)[i]
    tx(3, y, paste(v$factor, paste0("S", v$batch)), 8)
    seg(xx(log2(v$chip_over_input)), y, xx(log2(v$ratio)), y, pale, 1.6)
    dot(xx(log2(v$chip_over_input)), y, teal, .88)
    dot(xx(log2(v$ratio)), y, muted, .98, 18)
  }
  axis_x(xx, 91, 0:5, 2^(0:5))
  tx(43, 98, "ChIP / input (fold)", 7.8, just = "centre")
}

panel_D <- function() {
frame(71,55.7,2,58,.82,1,.96)
  titlep(71, 55.7, "D", expression(bold("Mouse ChIP signal at ") * italic(Doc2a)))
  seg(156, 55.7, 160, 55.7, sample3, 1.7); tx(161.2, 55.7, "Sample 3", 7.6)
  seg(186.2, 55.7, 190.2, 55.7, sample4, 1.7); tx(191.4, 55.7, "Sample 4", 7.6)
  tracks <- audit_tab("tracks")
  xx <- sc(-9.066, 23.934, 98, 206)
  rect(xx(-2), 64, xx(2.164), 83.5, "#E1F0EB")
  tx(xx(.082), 61.5, "Promoter", 7.4, teal, just = "centre")
  seg(95.5, 60.5, 95.5, 64, ink, 1.15)
  tx(94.1, 62.1, "0.1 RPM", 7.3, just = "right")
  for (i in 1:3) {
    ab <- c("sc52", "sc7202", "sc48")[i]
    y <- c(67.4, 74.1, 80.8)[i]
    seg(98, y, 206, y, pale, .8)
    tx(71.3, y, paste(if (i < 3) "FOS" else "FOSB", ab), 7.8)
    for (batch in 3:4) {
      v <- tracks[tracks$antibody == ab & tracks$batch == batch, ]
      v <- v[order(v$kb), ]
      stopifnot(nrow(v) > 0)
      path(xx(v$kb), y - 35 * v$difference, if (batch == 3) sample3 else sample4, 1.05)
    }
  }
  # RefGene spans, relative to the same mm9 TSS used for the input-subtracted traces.
  gb <- c(0, 4.880, 14.419); ge <- c(5.153, 14.820, 17.570)
  for (i in 1:3) {
    y <- c(86.3, 89.5, 86.3)[i]
    seg(xx(gb[i]), y, xx(ge[i]), y, if (i == 1) teal else muted, 1.8)
    tx(xx(mean(c(gb[i], ge[i]))), y - 1.65, c("Doc2a", "Ino80e", "Hirip3")[i],
       7.3, face = "italic", just = "centre")
  }
  axis_x(xx, 91.4, c(-5, 0, 5, 10, 15, 20))
  tx(152, 98, expression(bold("Distance from the ") * italic(Doc2a) * bold(" TSS (kb, mm9)")),
     7.8, just = "centre")
tx(71,60,"GSE60192",7.3,muted)
}

panel_E <- function() {
frame(3,105,118,58,.99,1,.98)
  intervals <- tsv("mouse/results/elements_mm9.tsv")
  prom <- intervals[intervals$region=="promoter",]
  peaks <- intervals[grepl("^R[0-9]+$",intervals$region),]
  stopifnot(nrow(prom)==1L, prom$author_chips==0, prom$atlas_chips==0, nrow(peaks)==15)
  titlep(3,105,"E",expression(bold("Mouse peaks around ") * italic(Doc2a)))
  tx(3,111,"GSE60192",7.5,muted)
  x <- sc(-100,100,10,90)
  y <- sc(0,13,134,117)
  rect(x(-2),y(13),x(2.164),y(0),"#E3F0EB")
  seg(10,y(0),10,y(13),muted,.9)
  for (v in c(0,5,10)) {
    seg(9.2,y(v),10,y(v),muted,.8)
    tx(8.1,y(v),v,7.2,muted,just="right")
  }
  for (i in seq_len(nrow(peaks))) {
    xp <- x(peaks$midpoint_kb[i])
    seg(xp-.4,y(0),xp-.4,y(peaks$author_chips[i]),teal,1.8)
    seg(xp+.4,y(0),xp+.4,y(peaks$atlas_chips[i]),red,1.8)
  }
  seg(10,134,90,134,muted,.9)
  for (v in c(-100,-50,0,50,100)) {
    seg(x(v),134,x(v),135,muted,.8)
    tx(x(v),137.4,if(v==0) "TSS" else sprintf("%+d",v),7.1,muted,just="centre")
  }
  tx(3,115.8,"Peak-positive IPs",7.25)
  seg(43,115.8,46.2,115.8,teal,1.8);tx(47.2,115.8,"Author",7.25)
  seg(59,115.8,62.2,115.8,red,1.8);tx(63.2,115.8,"ChIP-Atlas",7.25)
  tx(x(-48.1),117.7,expression(italic(Aldoa)),7.15,muted,just="centre")
  tx(50,142.3,expression(bold("Distance from ") * italic(Doc2a) * bold(" TSS (kb, mm9)")),7.6,just="centre")
}

panel_F <- function() {
frame(97,105,2,108,.52,1,.85)
  links <- tsv("human/doc2a_links.tsv")
  contacts <- tsv("cortex/DOC2A_neuron_contacts.tsv")
  stopifnot(setequal(links$cell_type,c("ITL4","ITL5")),nrow(contacts)==4L)
  titlep(97,105,"F",expression(italic(DOC2A)*bold(" cortical links")))
  tx(97,111,"Li CATlas · Nott PLAC-seq",7.5,muted)
  x <- sc(29780000,30442000,113,206)
  arc <- function(start,end,y,h,col,lw) {
    t <- seq(0,1,length.out=120)
    path(start+t*(end-start),y-h*sin(pi*t),col,lw)
  }
  prox <- x(mean(c(links$prox_start[1],links$prox_end[1])))
  seg(113,121.5,206,121.5,light,.9)
  tx(97,121.5,"IT links",7.1)
  for (i in seq_len(nrow(links))) {
    z <- links[i,]
    left <- z$cell_type=="ITL4"
    col <- if(left) teal else purple
    u <- x(mean(c(z$start,z$end)))
    arc(u,prox,121.5,6.7,col,1.4)
    dot(u,121.5,col,.82)
    tx(u,125.3,paste(if(left) "L4" else "L5"," r =",sprintf("%.2f",z$corr)),7.1,col,
       just=if(left) "centre" else "right")
  }
  dot(prox,121.5,ink,1,17)
  tx(prox+2.2,125.2,"Anchor",7.05)
  seg(113,135.4,206,135.4,light,.9)
  tx(97,135.4,"PLAC",7.2)
  for (i in seq_len(nrow(contacts))) {
    z <- contacts[i,]
    u <- x(mean(c(z$start38,z$end38)))
    v <- x(mean(c(z$anchor_start38,z$anchor_end38)))
    hits <- any(links$cell_type=="ITL4" & links$end>z$start38 & links$start<z$end38)
    col <- if(hits) teal else muted
    arc(u,v,135.4,1.8+(v-u)*.175,col,if(hits) 1.65 else 1)
    rect(x(z$start38),134.85,x(z$end38),136.0,col)
  }
  rect(x(contacts$anchor_start38[1]),134.65,x(contacts$anchor_end38[1]),136.1,ink)
  seg(113,140,206,140,muted,.9)
  for(v in c(29.8,30,30.2,30.4)) {
    seg(x(v*1e6),140,x(v*1e6),141,muted,.85)
    tx(x(v*1e6),143.3,sprintf("%.1f",v),7.1,muted,just="centre")
  }
  tx(97,147,"Human chromosome 16 (Mb, hg38)",7.5,muted)
}

panel_G <- function() {
frame(3,153,62,108,.65,.69,.84)
  read_locus <- function(name) {
    read.delim(file.path(locus, name), check.names = FALSE, stringsAsFactors = FALSE)
  }
  transcripts <- read_locus("reference/DOC2A_transcripts.tsv")
  links <- read_locus("human/doc2a_links.tsv")
  ccres <- read_locus("human/local_ccres.tsv")
  active <- read_locus("cortex/NeuN_peaks.tsv")
  abc <- read_locus("human/ABC_doc2a.tsv")
  peaks <- read_locus("occupancy/peak_overlap.tsv")
  bins <- read_locus("occupancy/plot_bins_200bp.tsv")
  paired <- read_locus("occupancy/matched_FOS_IgG.tsv")
  shared <- read_locus("shared349_pairs.tsv")
  candidate <- subset(ccres, cell_type == "ITL5" & ccre_id == "cCRE_180037")
  fos <- subset(peaks, region == "DOC2A_near_FOS_consensus")
  ncrm5 <- subset(fos, dataset == "NCRM5")
  consensus <- subset(fos, dataset == "consensus")
  overlap <- c(max(ncrm5$nearest_start, candidate$start), min(ncrm5$nearest_end, candidate$end))
  stopifnot(nrow(candidate) == 1, nrow(ncrm5) == 1, nrow(consensus) == 1,
            diff(overlap) == 349, all(shared$start == overlap[1]), all(shared$end == overlap[2]))

  # Adult cortical annotations and induced-neuron tracks use one hg38 axis.
  titlep(3, 153, "G", expression(bold("Human ") * italic(DOC2A) * bold(" regulatory locus")))
  tx(3, 159, "CATlas · Nott · GSE292529", 7.6, muted)
  rect(64, 158, 67, 160, "#DBEDE6")
  tx(68, 159, "TSS ±2 kb", 7.2, muted)
  rect(88, 158, 91, 160, "#F8DECF")
  tx(92, 159, "Consensus FOS peak", 7.2, muted)
  low <- 30004000
  high <- 30026500
  left <- 32.5
  right <- 133
  x <- sc(low, high, left, right)
  inside <- function(start, end) end > low & start < high
  lane <- function(y, label) {
    tx(3, y, label, 7.25)
    seg(left, y, right, y, light, 0.65)
  }
  intervals <- function(start, end, y, color) {
    for (i in seq_along(start)) {
      rect(x(max(low, start[i])), y - 0.85, x(min(high, end[i])), y + 0.85, color)
    }
  }
  rect(x(min(transcripts$tss0) - 2000), 164, x(max(transcripts$tss0) + 2001), 217.2, "#E6F1EB")
  rect(x(consensus$nearest_start), 164, x(consensus$nearest_end), 217.2, "#F8E4DA")
  tx(3, 166, "Transcripts", 7.25)
  tx(x(min(transcripts$txStart)), 163.7, expression(italic(DOC2A)), 7.2, teal)
  seg(x(min(transcripts$txStart)), 166, x(max(transcripts$txEnd)), 166, teal, 1.4)
  for (tss in unique(transcripts$tss0)) seg(x(tss), 164.9, x(tss), 167.1, teal, 1.7)
  anchor <- unique(links[c("prox_start", "prox_end")])
  stopifnot(nrow(anchor) == 1)
  rect(x(anchor$prox_start), 165.2, x(anchor$prox_end), 166.8, ink)
  tx(x(mean(c(anchor$prox_start, anchor$prox_end))), 163.7, "Anchor", 7.1, ink, just = "centre")

  for (k in 1:2) {
    y <- c(171, 175.5)[k]
    cl <- c("ITL4", "ITL5")[k]
    lane(y, c("L4 IT open", "L5 IT open")[k])
    rows <- ccres[ccres$cell_type == cl & inside(ccres$start, ccres$end), ]
    intervals(rows$start, rows$end, y, c(teal, purple)[k])
  }
  lane(180, "NeuN+ H3K27ac")
  acc <- active[active$assay == "H3K27ac" & active$chr38 == "chr16" &
                  inside(active$start38, active$end38), ]
  intervals(acc$start38, acc$end38, 180, blue)
  lane(184.5, expression(bold("L5 IT ABC–") * italic(DOC2A)))
  abc_l5 <- abc[abc$CellType == "L5IT" & abc$TargetGene == "DOC2A" & inside(abc$start, abc$end), ]
  stopifnot(any(abc_l5$start == candidate$start & abc_l5$end == candidate$end))
  intervals(abc_l5$start, abc_l5$end, 184.5, purple)
  lane(189, "Consensus FOS")
  intervals(consensus$nearest_start, consensus$nearest_end, 189, red)
  lane(193.5, "NCRM5 FOS")
  intervals(ncrm5$nearest_start, ncrm5$nearest_end, 193.5, ink)
  tx(x(ncrm5$nearest_end) + 1.3, 192.2, paste(diff(overlap),"bp"), 7.1, purple)
  mid <- x(mean(overlap))
  seg(mid, 185.5, mid, 192.5, purple, 0.85, 3)

  materials <- c("human", "hybrid_human_allele", "NCRM5_FOSHu", "NCRM5_FOSCh")
  dat <- bins[bins$segment == "proximal" & bins$material %in% materials[1:3] &
                bins$state == "2hrKCl" & bins$start + 100 >= low & bins$start + 100 <= high, ]
  keys <- c("material", "line", "state", "rep", "segment", "start", "end")
  paired_bins <- merge(subset(dat, factor == "FOS"), subset(dat, factor == "IgG"), by = keys)
  paired_bins$delta <- paired_bins$global_area_per_billion.x - paired_bins$global_area_per_billion.y
  med <- aggregate(delta ~ material + start, paired_bins, median)
  scale_y <- 3.5 / max(abs(med$delta))
  for (k in 1:3) {
    y <- c(201.5, 208.2, 214.9)[k]
    lane(y, c("Human FOS − IgG", "Hybrid FOS − IgG", "FOSHu FOS − IgG")[k])
    cur <- med[med$material == materials[k], ]
    cur <- cur[order(cur$start), ]
    path(x(cur$start + 100), y - scale_y * cur$delta, c(blue, red, purple)[k], 1.12)
  }
  # A shared scale bar is drawn inside the unmeasured left margin of the track.
  seg(x(low) + 0.8, 214.9, x(low) + 0.8, 214.9 - 10 * scale_y, ink, 1.1)
  tx(x(low) + 2.1, 214.9 - 4.5 * scale_y - 0.9, "10", 7.1, muted)
  seg(left, 218.2, right, 218.2, muted, 1)
  ticks <- c(30005, 30010, 30015, 30020, 30025) * 1000
  for (t in ticks) {
    seg(x(t), 218.2, x(t), 219.2, muted, 0.9)
    tx(x(t), 221.4, sprintf("%.3f", t / 1e6), 7.1, muted, just = "centre")
  }
  tx(3, 221.4, "hg38 chr16 (Mb)", 7.2)
}

panel_H <- function() {
  shared <- tsv("shared349_pairs.tsv")
  paired <- tsv("occupancy/matched_FOS_IgG.tsv")
  materials <- c("human", "hybrid_human_allele", "NCRM5_FOSHu", "NCRM5_FOSCh")
frame(138,153,150,108,.83,.78,.88)
  i_left <- 138
  titlep(i_left, 153, "H", "Paired FOS signal")
  tx(i_left, 159, "GSE292529 · FOS > IgG (n/N)", 7.45, muted)
  headers <- c("Human", "Hybrid", "FOSHu", "FOSCh")
  col_x <- c(171, 181.8, 192.6, 203.4)
  for (j in 1:4) tx(col_x[j], 166, headers[j], 7.1, just = "centre")
  seg(i_left, 168.5, 207, 168.5, light, 0.9)
  region <- c("RefSeq_promoter_union", "DOC2A_near_FOS_consensus", "shared349",
              "ITL4_distal_CRE", "ITL5_distal_CRE", "technical_control")
  row_labs <- c("Promoters", "Consensus peak", sprintf("%d-bp overlap",shared_bp()), "L4 IT distal", "L5 IT distal", "Positive control")
  for (i in seq_along(region)) {
    y <- 172 + (i - 1) * 4.8
    if (region[i] == "shared349") rect(i_left - 0.6, y - 2.2, 207.5, y + 2.2, "#E6F1EB")
    tx(i_left, y, row_labs[i], 7.4)
    for (j in 1:4) {
      if (region[i] == "shared349") {
        vals <- shared$difference[shared$material == materials[j] & shared$state == "2hrKCl"]
      } else {
        take <- paired$window == region[i] & paired$material == materials[j] & paired$state == "2hrKCl"
        vals <- paired$FOS_minus_IgG[take]
      }
      stopifnot(length(vals) == c(4, 9, 6, 5)[j], all(is.finite(vals)))
      tx(col_x[j], y, paste0(sum(vals > 0), "/", length(vals)), 8, just = "centre")
    }
  }
  seg(i_left, 199.1, 207, 199.1, light, 0.9)
  tx(i_left, 202.8, sprintf("%d bp · mean FOS / mean IgG",shared_bp()), 7.45, teal)
  for (j in 1:4) {
    u <- shared[shared$material == materials[j] & shared$state == "2hrKCl", ]
    tx(col_x[j], 207.7, sprintf("%.2f", mean(u$FOS) / mean(u$IgG)), 7.7, teal, just = "centre")
  }
}
