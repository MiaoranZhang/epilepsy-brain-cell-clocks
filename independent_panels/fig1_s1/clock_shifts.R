# Arguments: directory of per-nucleus clock residuals, results directory, output.
library(grid)
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3)
src <- args[1]
tables <- args[2]
output <- args[3]
models <- read.csv(file.path(tables, "primary_mixedlm_results.csv"))
nuclei <- read.csv(gzfile(file.path(src, "all_clock_cells.csv.gz")))
cohorts <- c("GSE190452", "Hodge")
classes <- c("Excitatory_Neurons", "Inhibitory_Neurons", "Astrocytes", "Oligodendrocytes", "OPCs", "Microglia")
display <- c("Exc. neurons", "Inh. neurons", "Astrocytes", "Oligodendrocytes", "OPCs", "Microglia*")
stopifnot(all(table(models$cohort, models$label) == 1), identical(sort(unique(models$label)), sort(classes)))

height_mm <- 63
ink <- "#182B39"
muted <- "#51646E"
line <- "#B9C6C8"
accent <- "#147769"
neutral <- "#75858B"
cohort_colours <- c("#447C9E", "#C65C36")
mm <- function(z) unit(z, "mm")
yy <- function(y) mm(height_mm - y)
label <- function(x, y, value, size = 7, col = ink, face = "plain", just = "centre", rot = 0) {
  grid.text(value, x = mm(x), y = yy(y), just = c(just, "centre"), rot = rot,
            gp = gpar(fontfamily = "Arial", fontsize = size, fontface = face, col = col))
}
segment <- function(x1, y1, x2, y2, col, lwd = .66, lty = 1) {
  grid.segments(mm(x1), yy(y1), mm(x2), yy(y2), gp = gpar(col = col, lwd = lwd, lty = lty, lineend = "butt"))
}
box <- function(x1, y1, x2, y2, colour) {
  grid.rect(x = mm(x1), y = yy(y1), width = mm(x2 - x1), height = mm(y2 - y1),
            just = c("left", "top"), gp = gpar(fill = colour, col = NA))
}
header <- function(x, id, name) {
  label(x, 4.3, id, 12.1, face = "bold", just = "left")
  label(x + 5, 4.4, name, 8.7, face = "bold", just = "left")
}
format_q <- function(x) {
  if (is.na(x)) return("NE")
  if (x < 1e-4) return(sub("e-0", "e-", sprintf("%.1e", x)))
  if (x < .01) return(sprintf("%.4f", x))
  sprintf("%.3f", x)
}
row_y <- seq(15.8, 45.6, length.out = 6)
forest <- function(cohort, id, bounds, plot, qx, show_labels) {
  header(bounds[1], id, cohort)
  rows <- models[models$cohort == cohort, ]
  rows <- rows[match(classes, rows$label), ]
  xf <- function(x) plot[1] + (x + 27) / 68 * diff(plot)
  label(qx, 10.1, "BH q", 7.2, muted, "bold", "right")
  for (j in c(2, 4, 6)) box(bounds[1],row_y[j] - 2.77,bounds[2],row_y[j] + 2.77,"#F3F6F6")
  segment(xf(0), row_y[1] - 2.7, xf(0), row_y[6] + 2.7, "#91A3A6", .73, 2)
  for (j in seq_along(classes)) {
    highlight <- j %in% c(1, 3)
    colour <- if (highlight) accent else neutral
    if (show_labels) label(bounds[1], row_y[j], display[j], 7, if (highlight) accent else ink, just = "left")
    if (!is.na(rows$effect[j])) {
      x1 <- xf(rows$ci_low[j])
      x2 <- xf(rows$ci_high[j])
      segment(x1, row_y[j], x2, row_y[j], colour, 1.12)
      segment(x1, row_y[j] - .68, x1, row_y[j] + .68, colour, .87)
      segment(x2, row_y[j] - .68, x2, row_y[j] + .68, colour, .87)
      grid.circle(mm(xf(rows$effect[j])), yy(row_y[j]), r = mm(.70), gp = gpar(col = NA, fill = colour))
    }
    label(qx, row_y[j], format_q(rows$q_BH[j]), 7.05, if (highlight) accent else muted, just = "right")
  }
  segment(plot[1], 51.7, plot[2], 51.7, line, .65)
  for (tick in c(-20, 0, 20, 40)) {
    segment(xf(tick), 51.7, xf(tick), 52.65, line)
    label(xf(tick), 54.65, as.character(tick), 7, muted)
  }
}
draw_ecdf <- function(cohort, type, panel_name, left, right, top, bottom, xticks) {
  xf <- function(x) left + (x + 50) / 90 * (right - left)
  yf <- function(y) bottom - (y + .018) / 1.036 * (bottom - top)
  box(left, top - 4.9, right, top - .6, "#EDF2F2")
  label((left + right) / 2, top - 2.72, panel_name, 7.4, face = "bold")
  segment(left, yf(.5), right, yf(.5), "#E2E7E8", .6)
  for (group in 0:1) {
    ids <- nuclei$cohort == cohort & nuclei$cell_type == type & nuclei$case == group
    values <- sort(nuclei$age_residual[ids])
    stopifnot(length(values) > 0, all(is.finite(values)))
    # Include every distinct visible step, and account for observations beyond the axes.
    x <- c(-50, unique(values[values > -50 & values < 40]), 40)
    y <- findInterval(x, values) / length(values)
    step_x <- c(x[1], rep(x[-1], each = 2))
    step_y <- c(rep(head(y, -1), each = 2), tail(y, 1))
    grid.lines(mm(xf(step_x)), yy(yf(step_y)),
               gp = gpar(col = cohort_colours[group + 1], lwd = 1.18, linejoin = "round", lineend = "butt"))
  }
  segment(left, top, left, bottom, line, .75)
  segment(left, bottom, right, bottom, line, .75)
  for (v in c(0, .5, 1)) {
    segment(left - .7, yf(v), left, yf(v), line)
    label(left - 1.05, yf(v), as.character(v * 100), 6.8, muted, just = "right")
  }
  if (xticks) for (v in c(-40, 0, 40)) {
    segment(xf(v), bottom, xf(v), bottom + .85, line)
    label(xf(v), bottom + 2.8, as.character(v), 7, muted)
  }
}

for (i in seq_along(cohorts)) {
  letter <- c("G","H")[i]
  if (i==2) display[6] <- "Microglia"
  cairo_pdf(file.path(output,paste0("Figure1",letter,".pdf")), width=69/25.4, height=height_mm/25.4, family="Arial", bg="white")
  grid.newpage()
  forest(cohorts[i],letter,c(2.6,66),c(28,51.8),65.2,TRUE)
  label(34.5,60.3,"Clock age difference, epilepsy − control (years)",7.7)
  dev.off()
  letter <- c("I","J")[i]
  cairo_pdf(file.path(output,paste0("Figure1",letter,".pdf")), width=62/25.4, height=height_mm/25.4, family="Arial", bg="white")
  grid.newpage()
  header(2.6,letter,cohorts[i])
  segment(22.5,9.4,26.5,9.4,cohort_colours[1],1.4)
  label(27.4,9.4,"Control",7.1,just="left")
  segment(39,9.4,43,9.4,cohort_colours[2],1.4)
  label(43.9,9.4,"Epilepsy",7.1,just="left")
  label(3.7,34.2,"Cumulative nuclei (%)",7.35,rot=90)
  label(35,60.3,"Age-adjusted clock residual (years)",7.7)
  draw_ecdf(cohorts[i],classes[1],"Exc. neurons",14,58,17,31.2,FALSE)
  draw_ecdf(cohorts[i],classes[3],"Astrocytes",14,58,38.3,52.6,TRUE)
  dev.off()
}
