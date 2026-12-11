#!/usr/bin/env Rscript
# Unrounded allele-specific and total copy number segment table for a Battenberg or ASCAT fit.
# Output columns: chromosome, start, end, segVal, sample, nMajor, nMinor.
# segVal is the unrounded total copy number (nMajor + nMinor). The first five columns match the
# swgs-absolutecn segment table, which CINSignatureQuantification reads.
#
# battenberg: from <tumour>_copynumber_extended.txt (segment BAF folded to >= 0.5, mean LogR,
#   continuous ntot) with Battenberg's own formula in callSubclones/determine_copynumber (v3.0.0):
#     psi    = rho * psit + 2 * (1 - rho)
#     nMinor = (rho - 1 + (1 - BAF) * psi * 2^(LogR / gamma)) / rho, set to 0.01 when < 0
#     nMajor = ntot - nMinor   (ntot = Battenberg's nMajor + nMinor after that adjustment)
#   Rows without BAF or ntot (male chrX, written by callChrXsubclones) are NA.
# ascat: from <sample>.ascat.segments_raw.txt (ascat.output$segments_raw): nMajor and nMinor are
#   the larger and smaller of nAraw and nBraw.

suppressPackageStartupMessages(library(optparse))
options(stringsAsFactors = FALSE, scipen = 999)

opt <- parse_args(OptionParser(option_list = list(
  make_option("--method", type = "character", help = "battenberg or ascat"),
  make_option("--sample", type = "character", help = "sample ID written to the sample column"),
  make_option("--segments", type = "character",
              help = "Battenberg _copynumber_extended.txt or ASCAT .segments_raw.txt"),
  make_option("--purity_ploidy", type = "character", default = NULL,
              help = "Battenberg _purity_ploidy.txt (purity, ploidy, psi = psit); battenberg only"),
  make_option("--gamma", type = "double", default = 1, help = "Battenberg platform gamma"),
  make_option("--out", type = "character", help = "output TSV")
)))
missing_args <- setdiff(c("method", "sample", "segments", "out"), names(opt))
if (length(missing_args)) stop("Missing required arguments: ", paste0("--", missing_args, collapse = ", "))

need_cols <- function(df, cols, what) {
  missing <- setdiff(cols, colnames(df))
  if (length(missing)) stop(what, " lacks columns: ", paste(missing, collapse = ", "))
}
num <- function(x) suppressWarnings(as.numeric(x))

seg <- read.delim(opt$segments, check.names = FALSE, na.strings = c("NA", ""))

if (opt$method == "battenberg") {
  if (is.null(opt$purity_ploidy)) stop("--purity_ploidy is required for battenberg")
  need_cols(seg, c("chr", "startpos", "endpos", "BAF", "LogR", "ntot"), opt$segments)
  pp <- read.delim(opt$purity_ploidy)
  need_cols(pp, c("purity", "psi"), opt$purity_ploidy)
  rho <- num(pp$purity[1])
  psit <- num(pp$psi[1])
  if (!is.finite(rho) || rho <= 0 || !is.finite(psit)) {
    stop("Invalid Battenberg purity/psi: ", pp$purity[1], " / ", pp$psi[1])
  }
  psi <- rho * psit + 2 * (1 - rho)
  baf <- pmax(num(seg$BAF), 1 - num(seg$BAF))
  ntot <- num(seg$ntot)
  n_minor <- (rho - 1 + (1 - baf) * psi * 2^(num(seg$LogR) / opt$gamma)) / rho
  n_minor <- ifelse(!is.na(n_minor) & n_minor < 0, 0.01, n_minor)
  n_minor[is.na(ntot)] <- NA
  out <- data.frame(chromosome = seg$chr, start = num(seg$startpos), end = num(seg$endpos),
                    segVal = ntot, sample = opt$sample, nMajor = ntot - n_minor, nMinor = n_minor)
  cat("[cn_segment_tables] battenberg rho", rho, "psit", psit, "psi", psi, "gamma", opt$gamma, "\n")
} else if (opt$method == "ascat") {
  need_cols(seg, c("chr", "startpos", "endpos", "nAraw", "nBraw"), opt$segments)
  a <- num(seg$nAraw)
  b <- num(seg$nBraw)
  out <- data.frame(chromosome = seg$chr, start = num(seg$startpos), end = num(seg$endpos),
                    segVal = a + b, sample = opt$sample, nMajor = pmax(a, b), nMinor = pmin(a, b))
} else {
  stop("--method must be battenberg or ascat, not '", opt$method, "'")
}

out$chromosome <- sub("^chr", "", as.character(out$chromosome))
# a failed ASCAT fit writes a single NA row
out <- out[!is.na(out$chromosome) & !is.na(out$start) & !is.na(out$end), , drop = FALSE]
if (nrow(out) == 0) stop("No segments in ", opt$segments)

write.table(out, opt$out, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
cat("[cn_segment_tables]", opt$method, opt$sample, ":", nrow(out), "segments,",
    sum(is.na(out$segVal)), "without unrounded copy number\n")
