#!/usr/bin/env Rscript
# riboWaltz P-site QC for one sample (transcriptome BAM from STAR --quantMode TranscriptomeSAM)
#
# usage:
#   Rscript _ribowaltz_qc.R annotation gtf=<gtf> out=<tsv>
#   Rscript _ribowaltz_qc.R qc tx_bam=<bam> annotation=<tsv> sample=<name> outdir=<dir> \
#       [len_min=25] [len_max=35] [min_cds_reads=1000] [flanking=6] [extremity=auto] \
#       [utr5l=25] [cdsl=40] [utr3l=25]
#
# "annotation" runs create_annotation() once per workdir; "qc" reads that table back,
# so the GTF is parsed once instead of once per sample.
#
# Checked against riboWaltz 2.0: frame_psite() takes the annotation as well,
# length_filter() takes sample=, and every plot function returns a list whose
# ggplot elements are saved below.

suppressPackageStartupMessages({
  library(riboWaltz)
  library(data.table)
  library(ggplot2)
})

argv <- commandArgs(trailingOnly = TRUE)
mode <- argv[1]
kv <- strsplit(argv[-1], "=", fixed = TRUE)
opts <- setNames(lapply(kv, function(x) paste(x[-1], collapse = "=")), vapply(kv, `[`, "", 1))
opt <- function(key, default = NULL) {
  if (!is.null(opts[[key]])) {
    return(opts[[key]])
  }
  if (is.null(default)) stop("missing required argument: ", key)
  default
}

if (identical(mode, "annotation")) {
  annotation_dt <- create_annotation(gtfpath = opt("gtf"))
  fwrite(annotation_dt, opt("out"), sep = "\t")
  quit(status = 0)
}

stopifnot(identical(mode, "qc"))
tx_bam <- normalizePath(opt("tx_bam"))
annotation_tsv <- opt("annotation")
sample <- opt("sample")
outdir <- opt("outdir")
len_min <- as.integer(opt("len_min", "25"))
len_max <- as.integer(opt("len_max", "35"))
min_cds_reads <- as.integer(opt("min_cds_reads", "1000"))
flanking <- as.integer(opt("flanking", "6"))
extremity <- opt("extremity", "auto")
utr5l <- as.integer(opt("utr5l", "25"))
cdsl <- as.integer(opt("cdsl", "40"))
utr3l <- as.integer(opt("utr3l", "25"))
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

out <- function(suffix) file.path(outdir, paste0(sample, ".", suffix))
plot_names <- c("length_distribution", "frame_psite_region", "metaprofile_start_stop", "region_psite")

save_plot <- function(p, name, width = 8, height = 5) {
  ggsave(out(paste0(name, ".png")), p, width = width, height = height, dpi = 150)
  ggsave(out(paste0(name, ".pdf")), p, width = width, height = height)
}

# riboWaltz plot functions return a list; keep its first ggplot element
first_ggplot <- function(res) {
  if (inherits(res, "ggplot")) {
    return(res)
  }
  Filter(function(x) inherits(x, "ggplot"), res)[[1]]
}

write_frame_summary <- function(n, status) {
  pct <- if (sum(n) > 0) round(100 * n / sum(n), 2) else rep(NA_real_, 3)
  fwrite(data.table(sample = sample, frame = 0:2, n_psites = n, pct = pct, status = status),
    out("frame_summary.tsv"),
    sep = "\t"
  )
}

annotation_dt <- fread(annotation_tsv, colClasses = list(character = "transcript"))

# bamtolist() reads every BAM in a folder
bamdir <- file.path(tempdir(), "bam")
dir.create(bamdir, showWarnings = FALSE)
file.symlink(tx_bam, file.path(bamdir, paste0(sample, ".bam")))

reads_list <- bamtolist(bamfolder = bamdir, annotation = annotation_dt, name_samples = setNames(sample, sample))
reads_list <- length_filter(
  data = reads_list, sample = sample,
  length_filter_mode = "custom", length_range = len_min:len_max
)
reads <- reads_list[[sample]]
n_cds <- if (is.null(reads)) 0L else reads[end5 >= cds_start & end5 <= cds_stop & cds_start > 0, .N]
message(sprintf("%s: %d reads %d-%d nt with 5' end in a CDS", sample, n_cds, len_min, len_max))

if (n_cds < min_cds_reads) {
  message(sprintf("%s: fewer than %d CDS reads; writing placeholder QC", sample, min_cds_reads))
  write_frame_summary(c(0L, 0L, 0L), "low_counts")
  fwrite(data.table(length = integer(), offset_from_5 = integer(), corrected_offset_from_5 = integer(), sample = character()),
    out("psite_offsets.tsv"),
    sep = "\t"
  )
  placeholder <- ggplot() +
    annotate("text", x = 0, y = 0, label = sprintf("%s: insufficient CDS reads (%d < %d)", sample, n_cds, min_cds_reads)) +
    theme_void()
  for (name in plot_names) save_plot(placeholder, name)
  quit(status = 0)
}

psite_offset <- psite(reads_list, flanking = flanking, extremity = extremity)
fwrite(psite_offset, out("psite_offsets.tsv"), sep = "\t")
reads_psite_list <- psite_info(reads_list, psite_offset)

save_plot(first_ggplot(rlength_distr(reads_psite_list, sample = sample)), "length_distribution")
save_plot(
  first_ggplot(frame_psite(reads_psite_list, annotation = annotation_dt, sample = sample, region = "all")),
  "frame_psite_region",
  width = 10
)
save_plot(
  first_ggplot(metaprofile_psite(reads_psite_list, annotation_dt, sample = sample, utr5l = utr5l, cdsl = cdsl, utr3l = utr3l)),
  "metaprofile_start_stop",
  width = 12
)
save_plot(first_ggplot(region_psite(reads_psite_list, annotation_dt, sample = sample)), "region_psite", width = 5)

psites <- reads_psite_list[[sample]]
cds_frames <- psites[psite_region == "cds", .N, by = .(frame = psite_from_start %% 3)]
n <- vapply(0:2, function(f) cds_frames[frame == f, sum(N)], integer(1))
write_frame_summary(n, "ok")
