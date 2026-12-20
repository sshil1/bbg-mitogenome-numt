#!/usr/bin/env Rscript
# popgen_final.R FASTA OUT.tsv  -- diversity / neutrality for the 22 final consensus sequences (same statistics as the manuscript's popgen script)
# Sites with any non-ACGT call in ANY animal are excluded for Hd, haplotype count, S and Tajima's D (complete-site set);
# pi uses pairwise deletion over ACGT only (as in the manuscript). Partitions: full genome, D-loop (15434-16643), non-D-loop (1-15433).
suppressMessages({library(ape); library(pegas)})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("usage: popgen_final.R FASTA OUT.tsv")
if (file.exists(args[2])) stop("refusing to overwrite ", args[2])
m <- toupper(as.character(read.dna(args[1], "fasta")))
m[!(m %in% c("A", "C", "G", "T"))] <- "N"
st <- function(m, label) {
  x <- as.DNAbin(m)
  keep <- apply(m, 2, function(c) all(c != "N"))
  mc <- as.DNAbin(m[, keep, drop = FALSE])
  td <- tajima.test(mc)
  data.frame(partition = label, sites = ncol(m), complete_sites = sum(keep), S = length(seg.sites(mc)),
             haplotypes = nrow(haplotype(mc)), Hd = round(hap.div(mc), 4),
             pi_pairwise_deletion = round(nuc.div(x, pairwise.deletion = TRUE), 6),
             TajimaD = round(td$D, 3), p_normal = round(td$Pval.normal, 3))
}
res <- rbind(st(m, "full_mt"), st(m[, 15434:ncol(m)], "D-loop"), st(m[, 1:15433], "non-D-loop"))
write.table(res, args[2], sep = "\t", quote = FALSE, row.names = FALSE)
print(res)
