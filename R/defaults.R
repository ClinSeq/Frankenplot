# The report's default gene and hotspot lists, and their matcher

# TERT promoter positions (C228T, C250T) flagged with the default hotspots
fp_tert_promoter <- list(hg19 = c("5:1295228", "5:1295250"), hg38 = c("5:1295113", "5:1295135"))

#' Is a list argument the word "none"
#' @noRd
fp_is_none <- function(x) is.character(x) && length(x) == 1 && identical(tolower(x), "none")

#' A list argument's name for the report: the file name, or "table" for a data frame
#' @noRd
fp_list_name <- function(x) if (is.character(x) && length(x) == 1) basename(x) else "table"

#' The default gene list: the genes with an accepted CIViC evidence item or a Driverspec copy-number item, with the
#' genes named on the whole-genome plots marked in `genome_plot`
#' @noRd
fp_default_gene_list <- function() {
  data.table::fread(system.file("extdata", "default_genes.tsv", package = "Frankenplot"), colClasses = "character")
}

#' The genes of a gene list named on the whole-genome plots
#'
#' A list's `genome_plot` column marks them (TRUE, yes or 1); a list without the column names every gene.
#'
#' @param gene_list A data frame or the path to an existing file, as `read_gene_list()` takes it.
#' @return The symbols, or `NULL` for every gene of the list.
#' @noRd
fp_genome_plot_symbols <- function(gene_list) {
  if (is.null(gene_list)) return(NULL)
  tab <- if (is.data.frame(gene_list)) gene_list else data.table::fread(gene_list, colClasses = "character")
  if (!all(c("symbol", "genome_plot") %in% names(tab))) return(NULL)
  marked <- tolower(trimws(as.character(tab$genome_plot))) %in% c("true", "t", "yes", "y", "1")
  unique(trimws(as.character(tab$symbol[marked])))
}

#' Read a gene list and mark the genes named on the whole-genome plots
#' @return `read_gene_list()` output with a logical `genome_plot` column.
#' @noRd
fp_read_gene_list <- function(gene_list) {
  genes <- JumbleCNV::read_gene_list(gene_list)
  named <- fp_genome_plot_symbols(gene_list)
  genes[, genome_plot := if (is.null(named)) TRUE else symbol %in% named]
  genes
}

#' The default hotspots: Cancer Hotspots v2 keys and the TERT promoter positions of the genome
#'
#' @param genome "hg19" or "hg38".
#' @return A list of class `fp_default_hotspots` with `snvs` and `inframes` ("GENE residue") and `genomic`
#'   ("chromosome:position") keys.
#' @noRd
fp_default_hotspots <- function(genome) {
  read <- function(name) readLines(system.file("extdata", paste0(name, ".txt"), package = "Frankenplot"))
  build <- if (identical(genome, "hg38")) "hg38" else "hg19"
  structure(list(snvs = read("hotspots_snvs"), inframes = read("hotspots_inframes"),
                 genomic = c(read(paste0("hotspots_splice_", build)), fp_tert_promoter[[build]])),
            class = "fp_default_hotspots")
}

#' Resolve the gene and hotspot list arguments
#'
#' `NULL` gives the default list, "none" no list, anything else is read in JumbleCNV's list format.
#'
#' @param gene_list,hotspot_list The arguments of `frankenplot()`.
#' @param genome "hg19" or "hg38".
#' @return List with `genes` (`fp_read_gene_list()` output or `NULL`), `hotspots` (`read_hotspot_list()` output,
#'   `fp_default_hotspots()` output or `NULL`) and `note` (one line per list for the report).
#' @noRd
fp_resolve_lists <- function(gene_list, hotspot_list, genome) {
  if (fp_is_none(gene_list)) {
    genes <- NULL
    gene_note <- "Gene list: none (no gene is labelled; the germline track is empty)."
  } else if (is.null(gene_list)) {
    genes <- fp_read_gene_list(fp_default_gene_list())
    gene_note <- sprintf(paste("Gene list: genes with an accepted CIViC evidence item or a Driverspec copy-number item",
                               "(default, %d genes; %d named on the whole-genome plots)."),
                         nrow(genes), sum(genes$genome_plot))
  } else {
    genes <- fp_read_gene_list(gene_list)
    gene_note <- if (all(genes$genome_plot)) {
      sprintf("Gene list: %s (%d genes).", fp_list_name(gene_list), nrow(genes))
    } else {
      sprintf("Gene list: %s (%d genes; %d named on the whole-genome plots).", fp_list_name(gene_list),
              nrow(genes), sum(genes$genome_plot))
    }
  }
  if (fp_is_none(hotspot_list)) {
    hotspots <- NULL
    hotspot_note <- "Hotspot list: none (no variant is flagged as a hotspot)."
  } else if (is.null(hotspot_list)) {
    hotspots <- fp_default_hotspots(genome)
    hotspot_note <- "Hotspot list: Cancer Hotspots v2 and the TERT promoter (default)."
  } else {
    hotspots <- JumbleCNV::read_hotspot_list(hotspot_list)
    hotspot_note <- sprintf("Hotspot list: %s (%d rows).", fp_list_name(hotspot_list),
                            nrow(hotspots$protein) + nrow(hotspots$genomic))
  }
  list(genes = genes, hotspots = hotspots, note = c(gene_note, hotspot_note))
}

#' Which variants the default hotspots name
#'
#' A variant that changes its amino acid, other than a frameshift, is flagged when its gene and its single protein
#' residue form an SNV key; an
#' in-frame insertion or deletion when its gene and its first or last residue form an in-frame key; any variant when
#' its chromosome and start form a genomic key.
#'
#' @param dt Variants with `SYMBOL`, `Consequence`, `Protein_position` (VEP: "600/766", "746-750/1210", "245"),
#'   `chromosome` and `start`.
#' @param hs Output of `fp_default_hotspots()`.
#' @return A logical vector, one value per variant.
#' @noRd
fp_match_default_hotspots <- function(dt, hs) {
  n <- nrow(dt)
  col <- function(name) if (name %in% names(dt)) as.character(dt[[name]]) else rep(NA_character_, n)
  sym <- col("SYMBOL")
  cons <- col("Consequence")
  pp <- col("Protein_position")
  pp[is.na(pp)] <- ""
  m <- regmatches(pp, regexec("^([0-9]+)(-([0-9]+))?(/.*)?$", pp))
  first <- vapply(m, function(v) if (length(v)) v[2] else NA_character_, character(1))
  last <- vapply(m, function(v) if (length(v)) (if (nzchar(v[4])) v[4] else v[2]) else NA_character_, character(1))
  protein <- !is.na(sym) & nzchar(sym) & !is.na(first)
  same_aa <- grepl("synonymous_variant|stop_retained_variant|start_retained_variant", cons)
  snv <- protein & first == last & !grepl("frameshift", cons) & !same_aa & paste(sym, first) %in% hs$snvs
  inframe <- protein & grepl("inframe", cons) &
    (paste(sym, first) %in% hs$inframes | paste(sym, last) %in% hs$inframes)
  start <- if ("start" %in% names(dt)) format(as.numeric(dt$start), scientific = FALSE, trim = TRUE) else rep(NA, n)
  genomic <- paste(sub("^chr", "", col("chromosome")), start, sep = ":") %in% hs$genomic
  snv | inframe | genomic
}
