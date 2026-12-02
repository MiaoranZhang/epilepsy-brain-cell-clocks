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
cohorts <- c("GSE190452", "Hodge", "HVS", "HBCC")
colors <- c("#875D9F", "#C66656", "#328E87", "#4376A1")
if ("3C" %in% selection) {
  nuclei <- read.csv(gzfile(nuclei_file), stringsAsFactors=FALSE, check.names=FALSE)
  stopifnot(nrow(nuclei)==357621, !anyDuplicated(nuclei$cell_id),
            length(unique(nuclei$sample))==206, setequal(nuclei$cohort,cohorts),
            all(is.finite(nuclei$UMAP1)), all(is.finite(nuclei$UMAP2)))
  stopifnot(identical(as.integer(table(factor(nuclei$cohort,levels=cohorts))),c(20615L,10525L,179183L,147298L)))
}
if ("3D" %in% selection) {
  dots <- read.csv(file.path(archive,"results/Figure3/subclass_annotation/dot_subtype.csv"),stringsAsFactors=FALSE)
}
W <- 433 * 25.4 / 72
ink <- "#162534"
mm <- function(x) unit(x, "mm")
yp <- function(y) mm(H - (y - origin))
txt <- function(label, x, y, size, color = ink, face = "plain", just = "centre", rot = 0) {
  grid.text(label, mm(x), yp(y), just = just, rot = rot,
            gp = gpar(fontfamily = "Arial", fontsize = size, fontface = face, col = color))
}
line <- function(x1, y1, x2, y2, color, width) {
  grid.lines(mm(c(x1, x2)), yp(c(y1, y2)), gp = gpar(col = color, lwd = width, lineend = "butt"))
}
box <- function(x, y, width, height, fill, border = NA) {
  grid.rect(mm(x), yp(y), width = mm(width), height = mm(height),
            gp = gpar(fill = fill, col = border, lwd = .4))
}
point <- function(x, y, radius, fill, border = NA) {
  grid.circle(mm(x), yp(y), r = mm(radius), gp = gpar(fill = fill, col = border, lwd = .35))
}
title <- function(letter, label, y) {
  txt(letter, 2.1, y, 10.1, face = "bold", just = "left")
  txt(label, 8.1, y, 9.8, face = "bold", just = "left")
}
draw_cohort <- function() {
title("C", "Joint UMAP by cohort", 4.0)
extent <- 1.055 * max(diff(range(nuclei$UMAP1)), diff(range(nuclei$UMAP2)))
xl <- mean(range(nuclei$UMAP1)) + c(-.5, .5) * extent
yl <- mean(range(nuclei$UMAP2)) + c(-.5, .5) * extent
side <- 30.1
top <- 18.0
left <- c(9.1, 45.65, 82.2, 118.75)
# A one-nucleus mark has constant physical diameter in all facets. Composite
# overlapping marks at each pixel. This retains even the sparsest cohort in full.
render_points <- function(x, y, color, pixels = 650L) {
  ix <- 1L + as.integer((x - xl[1]) / extent * (pixels - 1))
  iy <- 1L + as.integer((yl[2] - y) / extent * (pixels - 1))
  stopifnot(all(ix > 1 & ix < pixels), all(iy > 1 & iy < pixels))
  pos <- iy + (ix - 1L) * pixels
  counts <- matrix(tabulate(pos, nbins = pixels * pixels), pixels, pixels)
  # A symmetric dot footprint with soft edges. Raster values are opacity only.
  sums <- counts
  shifts <- expand.grid(y = -1:1, x = -1:1)
  for (k in seq_len(nrow(shifts))) {
    dx <- shifts$x[k]; dy <- shifts$y[k]
    if (dx == 0 && dy == 0) next
    ii <- seq.int(2L, pixels - 1L)
    weight <- if (dx * dy == 0) .72 else .34
    sums[ii + dy, ii + dx] <- sums[ii + dy, ii + dx] + weight * counts[ii, ii]
  }
  opacity <- 1 - exp(-1.55 * sums)
  rgb0 <- col2rgb(color) / 255
  matrix(rgb(1 - opacity * (1 - rgb0[1]), 1 - opacity * (1 - rgb0[2]),
             1 - opacity * (1 - rgb0[3])), pixels, pixels)
}
for (i in seq_along(cohorts)) {
  group <- nuclei[nuclei$cohort == cohorts[i], ]
  x0 <- left[i]; center <- x0 + side / 2
  txt(cohorts[i], center, 10.7, 8.1, color = colors[i], face = "bold")
  txt(paste(format(nrow(group), big.mark = ","), "nuclei"), center, 15.0, 6.4)
  grid.raster(render_points(group$UMAP1, group$UMAP2, colors[i]), mm(center),
              yp(top + side / 2), width = mm(side), height = mm(side), interpolate = FALSE)
  line(x0, top + side, x0 + side, top + side, "#667781", .55)
  for (v in c(-10, 0, 10)) {
    xx <- x0 + (v - xl[1]) / extent * side
    line(xx, top + side, xx, top + side + .8, "#667781", .5)
    txt(as.character(v), xx, top + side + 2.7, 5.7)
  }
  if (i == 1L) {
    line(x0, top, x0, top + side, "#667781", .55)
    for (v in c(-10, 0, 10)) {
      yy <- top + (yl[2] - v) / extent * side
      line(x0 - .8, yy, x0, yy, "#667781", .5)
      txt(as.character(v), x0 - 1.15, yy, 5.7, just = "right")
    }
    txt("UMAP 2", 1.6, top + side / 2, 6.2, rot = 90)
  }
}
txt("UMAP 1", W / 2, 55, 6.6)

}
draw_markers <- function() {
title("D", "RNA markers supporting subclass identity", 62)
rows <- c("L2/3 IT", "L4 IT", "L5 IT", "L6 IT", "L6 IT Car3", "L5 ET",
          "L5/6 NP", "L6 CT", "L6b", "unresolved")
genes <- unique(dots[order(dots$gene_rank), c("gene", "marker_group", "gene_rank")])
stopifnot(nrow(genes) == 30, nrow(dots) == 300, !anyDuplicated(dots[c("identity", "gene")]),
          setequal(rows, dots$identity), all(is.finite(dots$scaled)))
labels <- c(Neuron="Neuron", "L2/3 IT"="L2/3", "L4 IT"="L4 IT", "L5 IT"="L5 IT",
            "L6 IT"="L6 IT", Car3="Car3", "L5 ET"="L5 ET", NP="NP", CT="L6 CT",
            L6b="L6b", GABA="GABA", Glial="Glia")
groups <- unique(genes$marker_group)
# Allow small gutters between marker families. Coordinates denote marker centres.
step <- 4.00; gap <- .46
xs <- 22.7 + (seq_len(nrow(genes)) - 1) * step + (match(genes$marker_group, groups) - 1) * gap
ys <- 76.6 + (seq_along(rows) - 1) * 3.75
pal <- colorRampPalette(c("#F0EDF4", "#BAA5CD", "#755190", "#36234F"), space = "Lab")(256)
tone <- function(v) pal[1L + as.integer((pmax(-2.5, pmin(2.5, v)) + 2.5) / 5 * 255)]
# ggplot scale_radius equivalent: radius, rather than circle area, grows with percent.
rad <- function(v) 1.58 * v / 100
for (j in seq_along(groups)) {
  loc <- xs[genes$marker_group == groups[j]]
  box(mean(range(loc)), 70.0, diff(range(loc)) + step - .15, 4.8,
      if (j %% 2) "#EEF1F3" else "#E6EDF0")
  txt(labels[[groups[j]]], mean(range(loc)), 70, 6.15, face = "bold")
}
for (i in seq_along(rows)) {
  if (i %% 2 == 0) box(mean(range(xs)), ys[i], diff(range(xs)) + step, 3.75, "#F8F9FA")
  txt(rows[i], 19.65, ys[i], 6.75, just = "right")
}
for (j in seq_len(nrow(dots))) {
  r <- dots[j, ]
  point(xs[match(r$gene, genes$gene)], ys[match(r$identity, rows)], rad(r$pct_expressed), tone(r$scaled))
}
for (j in seq_len(nrow(genes))) {
  txt(genes$gene[j], xs[j] + .55, 113.5, 6.25, face = "italic", just = c("right", "center"), rot = 63)
}
txt("Nuclei expressing", 6.7, 131.2, 6.8, just = "left", face = "bold")
for (j in seq_along(c(25, 50, 100))) {
  xx <- c(34, 44.5, 55)[j]; vv <- c(25, 50, 100)[j]
  point(xx, 131.2, rad(vv), "#695478")
  txt(paste0(vv, "%"), xx + 2.0, 131.2, 6.3, just = "left")
}
txt("Scaled expression", 76, 131.2, 6.8, just = "left", face = "bold")
barx <- 102.9; barw <- 29; bary <- 130.3
grid.raster(matrix(pal, nrow = 1), mm(barx + barw / 2), yp(bary),
            width = mm(barw), height = mm(2.1), interpolate = TRUE)
for (v in c(-2, 0, 2)) txt(as.character(v), barx + (v + 2.5) / 5 * barw, 133.6, 5.9)
}
for (letter in intersect(selection,c("3C","3D"))) {
    origin <- if (letter=="3C") 0 else 58
    H <- if (letter=="3C") 58 else 79
    draw <- if (letter=="3C") draw_cohort else draw_markers
    for (ext in c("pdf","png")) {
        open_panel("Figure3",substring(letter,2),ext,W,H)
        grid.newpage()
        draw()
        dev.off()
    }
}
