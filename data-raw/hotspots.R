# Writes the Cancer Hotspots v2 lookup keys (cancerhotspots.org, ODbL 1.0) as text, one key per line, from the
# character vectors JumbleCNV 0.6 shipped as data/hotspots_snvs.rda, hotspots_inframes.rda, hotspots_splice_hg19.rda
# and hotspots_splice_hg38.rda: inst/extdata/hotspots_snvs.txt ("GENE residue"), hotspots_inframes.txt ("GENE
# residue") and hotspots_splice_hg19.txt, hotspots_splice_hg38.txt ("chromosome:position").
# Usage (from the package root): Rscript data-raw/hotspots.R <folder holding the .rda files>
dir <- commandArgs(trailingOnly = TRUE)[1]
for (name in c("hotspots_snvs", "hotspots_inframes", "hotspots_splice_hg19", "hotspots_splice_hg38")) {
  e <- new.env()
  load(file.path(dir, paste0(name, ".rda")), envir = e)
  keys <- get(name, envir = e)
  writeLines(keys, file.path("inst", "extdata", paste0(name, ".txt")))
  cat(name, length(keys), "\n")
}
