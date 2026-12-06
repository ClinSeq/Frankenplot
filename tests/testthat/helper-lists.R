# JumbleCNV's panel fixture reference with its vignette chromosome 1-2 gene annotation added, and a made-up gene list:
# the genes of the events planted in test_sample_1, labelled by direction.

# JumbleCNV's fixtures: from the installed package, else from a JumbleCNV source checkout (JUMBLECNV_SOURCE, default
# ../Jumble beside this package)
jumblecnv_file <- function(...) {
  f <- system.file(..., package = "JumbleCNV")
  if (f != "" && file.exists(f)) return(f)
  src <- Sys.getenv("JUMBLECNV_SOURCE", testthat::test_path("..", "..", "..", "Jumble"))
  file.path(src, "inst", ...)
}

annotated_panel_reference <- function(dir) {
  td <- jumblecnv_file("testdata", "gene_panel")
  annot_file <- jumblecnv_file("extdata", "gene_annotation_hg19_chr1_chr2.rds")
  testthat::skip_if(!file.exists(file.path(td, "reference.RDS")) || !file.exists(annot_file), "Fixture not found")
  ref <- readRDS(file.path(td, "reference.RDS"))
  annot <- readRDS(annot_file)
  ref$allgenes <- annot$allgenes
  ref$allexons <- annot$allexons
  ref_file <- file.path(dir, "annotated.reference.RDS")
  saveRDS(ref, ref_file)
  list(ref_file = ref_file, td = td, allgenes = data.table::as.data.table(annot$allgenes))
}

planted_gene_list <- function(fx, file) {
  ev <- data.table::fread(file.path(fx$td, "truth", "planted_events.tsv"))[sample == "test_sample_1"]
  ag <- fx$allgenes
  genes <- data.table::rbindlist(lapply(seq_len(nrow(ev)), function(k) {
    hit <- ag[as.character(`Chromosome/scaffold name`) == as.character(ev$chromosome[k]) &
                `Gene end (bp)` >= ev$start[k] & `Gene start (bp)` <= ev$end[k]]
    data.table::data.table(symbol = hit$`Gene name`, label = if (ev$tumour_copies[k] > 2) "simulated_gain" else "simulated_loss")
  }))
  genes <- unique(genes, by = "symbol")
  data.table::fwrite(genes, file, sep = "\t")
  genes
}
