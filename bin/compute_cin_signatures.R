#!/usr/bin/env Rscript
# CIN signature activities (Drews and Macintyre methods) for one unrounded copy number segment
# table, adapted from swgs-absolutecn workflow/scripts/computeSignatures.R.
#
# Licensed under the GAP Available Source License v1.0 (non-commercial academic use only),
# because this script depends on and is a derivative interface to CINSignatureQuantification:
# https://github.com/markowetzlab/CINSignatureQuantification/blob/main/LICENSE
#
# Input: chromosome, start, end, segVal, sample (extra columns are ignored); segVal is the
# unrounded total copy number. Writes <prefix>_{DREWS,MAC}_CIN_signature_acts.tsv, with the sample
# in the first column, and the matching _obj.rds signature objects.

if (!requireNamespace("CINSignatureQuantification", quietly = TRUE)) {
  stop("CINSignatureQuantification is not installed in this container (see --container_cinsig)")
}
# attached as the package data sets are not referenced explicitly
suppressPackageStartupMessages(library(CINSignatureQuantification))

opt <- optparse::parse_args(optparse::OptionParser(option_list = list(
  optparse::make_option("--tsv", type = "character", help = "segment table path"),
  optparse::make_option("--prefix", type = "character", help = "output file prefix"),
  optparse::make_option("--experiment", type = "character", default = "Default",
                        help = "experiment name stored in the signature objects"),
  optparse::make_option("--genome", type = "character", help = "hg19 or hg38"),
  optparse::make_option("--autosomes_only", type = "character", default = "TRUE",
                        help = "drop sex chromosomes before quantification")
)))
missing_args <- setdiff(c("tsv", "prefix", "genome"), names(opt))
if (length(missing_args)) stop("Missing required arguments: ", paste0("--", missing_args, collapse = ", "))
autosomes_only <- toupper(opt$autosomes_only) %in% c("TRUE", "T", "1", "YES")

segs <- read.table(file = opt$tsv, header = TRUE, sep = "\t", quote = "", comment.char = "",
                   colClasses = c(sample = "character", chromosome = "character",
                                  start = "numeric", end = "numeric", segVal = "numeric"))
missing_cols <- setdiff(c("chromosome", "start", "end", "segVal", "sample"), colnames(segs))
if (length(missing_cols)) stop(opt$tsv, " lacks columns: ", paste(missing_cols, collapse = ", "))
# createCNQuant() accepts only these five columns
segs <- segs[, c("chromosome", "start", "end", "segVal", "sample")]

segs$chromosome <- sub("^chr", "", segs$chromosome)
n_in <- nrow(segs)
segs <- segs[!is.na(segs$segVal), , drop = FALSE]
if (autosomes_only) segs <- segs[segs$chromosome %in% as.character(1:22), , drop = FALSE]
cat("[compute_cin_signatures]", nrow(segs), "of", n_in, "segments used",
    if (autosomes_only) "(autosomes with copy number)" else "(with copy number)", "\n")
if (nrow(segs) == 0) stop("No usable segments in ", opt$tsv)

segs$segVal[segs$segVal < 0] <- 0

for (method in c("drews", "mac")) {
  sigs <- CINSignatureQuantification::quantifyCNSignatures(segs, experimentName = opt$experiment,
                                                           method = method, build = opt$genome)
  acts <- CINSignatureQuantification::getActivities(sigs)
  acts <- data.frame(sample = rownames(acts), acts, check.names = FALSE)
  tag <- toupper(method)
  write.table(acts, paste0(opt$prefix, "_", tag, "_CIN_signature_acts.tsv"),
              sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
  saveRDS(sigs, paste0(opt$prefix, "_", tag, "_CIN_signature_obj.rds"))
}
sessionInfo()
