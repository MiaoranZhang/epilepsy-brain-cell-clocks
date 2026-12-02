# Draw exactly one native panel on each device, in millimetres at its original scale.
library(grid)
args <- commandArgs(trailingOnly=TRUE)
module_dir <- args[1]
csv_dir <- args[2]
locus_dir <- args[3]
output <- args[4]
group <- args[5]
selection <- args[6]
layout_specs <- list(
  Figure4=list(file="figure4_legacy.R", prefix="Figure4", frames=rbind(
    A=c(0,0,71,70), B=c(68,0,72,70), C=c(137,0,77,70),
    D=c(0,70,73,68), E=c(68,70,146,68))),
  Figure5=list(file="figure5_legacy.R", prefix="Figure5", frames=rbind(
    A=c(0,0,212,61), B=c(0,59,213,107), C=c(0,164,103,60), D=c(98,164,130,60))),
  submission=list(file="figure4_submission.R", prefix="Figure4", frames=rbind(
    A=c(-2,-1,65,53), B=c(60,-1,85,55), C=c(145,-1,68,54),
    D=c(-1,53,118,52), E=c(115,53,99,52), F=c(-1,103,61,52),
    G=c(59,103,92,56), H=c(146,103,70,52))))
spec <- layout_specs[[group]]
stopifnot(!is.null(spec))
letters_to_draw <- if (selection == "all") rownames(spec$frames) else selection
stopifnot(all(letters_to_draw %in% rownames(spec$frames)))
env <- new.env(parent=globalenv())
env$locus <- locus_dir
env$audit_tab <- function(name) read.csv(file.path(csv_dir, paste0(name, ".csv")), check.names=FALSE)
env$tsv <- function(name) read.delim(file.path(locus_dir, name), check.names=FALSE)
env$shared_bp <- function() {
  pairs <- env$tsv("shared349_pairs.tsv")
  interval <- unique(pairs[c("start","end")])
  stopifnot(nrow(interval)==1L)
  interval$end - interval$start
}
env$px <- function(x) unit(x-env$origin_x, "mm")
env$py <- function(y) unit(1,"npc")-unit(y-env$origin_y,"mm")
source(file.path(module_dir, spec$file), local=env, encoding="UTF-8", keep.source=FALSE)
dir.create(output, recursive=TRUE, showWarnings=FALSE)
for (letter in letters_to_draw) {
  frame <- spec$frames[letter, ]
  env$origin_x <- frame[1]
  env$origin_y <- frame[2]
  prefix <- file.path(output, paste0(spec$prefix,letter))
  render <- function() {
    on.exit(dev.off())
    grid.newpage()
    env[[paste0("panel_",letter)]]()
  }
  cairo_pdf(paste0(prefix,".pdf"),width=frame[3]/25.4,height=frame[4]/25.4,family="Arial",bg="white")
  render()
  png(paste0(prefix,".png"),width=frame[3],height=frame[4],units="mm",res=350,type="cairo",bg="white")
  render()
  message(group," ",letter)
}
