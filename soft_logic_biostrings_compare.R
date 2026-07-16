#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(Biostrings))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: Rscript soft_logic_biostrings_compare.R <bed> <fasta> <out_freq>")
}

raw_bed <- args[1]
ref <- args[2]
out_freq <- args[3]

dictS2N <- c("A" = 0, "T" = 1, "C" = 2, "G" = 3)

revcomp_string <- function(seq) {
  # Full IUPAC complements (including ambiguous bases and lowercase)
  trantab <- c(
    "ACGTRYSWKMBDHVNacgtryswkmbdhvn",
    "TGCAYRSWMKVHDBNtgcayrswmkvhdbn"
  )
  complemented <- chartr(trantab[1], trantab[2], seq)
  chars <- strsplit(complemented, "", fixed = TRUE)[[1]]
  paste(rev(chars), collapse = "")
}

ATCG2NUM <- function(atcg) {
  chars <- strsplit(atcg, "")[[1]]
  return(64 * dictS2N[chars[1]] + 16 * dictS2N[chars[2]] + 4 * dictS2N[chars[3]] + dictS2N[chars[4]])
}

get_motif <- function(fa, chr, start, end, strand) {
  if (!(chr %in% names(fa))) {
    return("")
  }
  pos <- as.integer(start)
  end <- as.integer(end)
  if (is.na(pos) || is.na(end)) {
    return("")
  }
  motif <- toupper(substring(fa[[chr]], pos + 1, pos + 4))
  if (strand == "-") {
    if (end < 4) {
      return("")
    }
    motif <- substring(fa[[chr]], end - 3, end)
    if (length(motif) == 0 || is.na(motif) || nchar(motif) != 4) {
      return("")
    }
    motif <- tolower(revcomp_string(motif))
  }
  if (length(motif) == 0 || is.na(motif) || nchar(motif) != 4) {
    return("")
  }
  return(motif)
}

fa <- readDNAStringSet(ref)
names(fa) <- sub(" .*", "", names(fa))
fa <- setNames(as.character(fa), names(fa))
list_256 <- rep(0, 256)
r_bed <- file(raw_bed, "r")
on.exit(close(r_bed), add = TRUE)

while (length(line <- readLines(r_bed, n = 1)) > 0) {
  fields <- strsplit(line, "\t")[[1]]
  chr <- fields[1]
  start <- fields[2]
  end <- fields[3]
  strand <- fields[5]
  motif <- get_motif(fa, chr, start, end, strand)
  motif <- toupper(motif)
  if (grepl("^[ATCG]{4}$", motif)) {
    list_256[ATCG2NUM(motif) + 1] <- list_256[ATCG2NUM(motif) + 1] + 1
  }
}

list_256 <- list_256 / sum(list_256)

out <- file(out_freq, "w")
on.exit(close(out), add = TRUE)
writeLines("motif\tcount\tfreq", out)

counti <- 1
for (m0 in c("A", "T", "C", "G")) {
  for (m1 in c("A", "T", "C", "G")) {
    for (m2 in c("A", "T", "C", "G")) {
      for (m3 in c("A", "T", "C", "G")) {
        freq <- list_256[counti]
        writeLines(paste0(m0, m1, m2, m3, "\t", NA, "\t", freq), out)
        counti <- counti + 1
      }
    }
  }
}
