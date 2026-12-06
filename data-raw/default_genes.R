# Writes inst/extdata/default_genes.tsv, the report's default gene list.
# symbol: the genes of the variants in molecular profiles with at least one accepted CIViC evidence item, and the genes
#   of Driverspec's copy-number items.
# genome_plot: TRUE for the genes named on the whole-genome plots: a gene with at least five accepted CIViC evidence
#   items of somatic, rare germline, mixed, combined or unknown origin that IntOGen names a driver in at least two
#   cancer types or that CIViC records with an amplification, deletion, loss, loss-of-function, copy-number or fusion
#   variant; and every gene of a Driverspec copy-number item.
# Inputs: a folder holding CIViC's nightly ClinicalEvidenceSummaries, MolecularProfileSummaries and VariantSummaries
# files (civicdb.org/downloads, CC0 1.0); IntOGen's Compendium_Cancer_Genes.tsv (intogen.org, CC0 1.0); Driverspec's
# items.json (data/browse, ODbL 1.0).
# Usage (from the package root): Rscript data-raw/default_genes.R <CIViC folder> <Compendium_Cancer_Genes.tsv> <items.json>
library(data.table)
args <- commandArgs(trailingOnly = TRUE)
read <- function(name) fread(file.path(args[1], paste0("nightly-", name, ".tsv")), sep = "\t", quote = "", colClasses = "character")
ev <- read("ClinicalEvidenceSummaries")[evidence_status == "accepted"]
mp <- read("MolecularProfileSummaries")[molecular_profile_id %in% ev$molecular_profile_id]
mp_variants <- mp[, .(variant_id = trimws(unlist(strsplit(variant_ids, ",")))), by = molecular_profile_id]
va <- read("VariantSummaries")[feature_type == "Gene" & nzchar(feature_name), .(variant_id, gene = feature_name, variant)]
civic <- unique(merge(merge(ev[, .(evidence_id, molecular_profile_id, variant_origin)], mp_variants,
                            by = "molecular_profile_id", allow.cartesian = TRUE), va, by = "variant_id"))

counted <- civic[variant_origin %in% c("Somatic", "Rare Germline", "Mixed", "Combined", "Unknown")]
counted[, structural := grepl("^(amplification|deletion|loss|loss-of-function|copy number.*)$|fusion|::", variant,
                              ignore.case = TRUE)]
per_gene <- counted[, .(n_items = uniqueN(evidence_id), structural = any(structural)), by = gene]
intogen <- fread(args[2])[, .(cancer_types = uniqueN(CANCER_TYPE)), by = .(gene = SYMBOL)]
per_gene <- merge(per_gene, intogen, by = "gene", all.x = TRUE)
per_gene[is.na(cancer_types), cancer_types := 0L]

items <- jsonlite::fromJSON(args[3])
items <- data.table::setnames(data.table::as.data.table(items$rows), items$cols)
copy_number <- unique(items[table == "cnv" & nzchar(symbol)]$symbol)

genome <- union(per_gene[n_items >= 5 & (cancer_types >= 2 | structural)]$gene, copy_number)
genes <- data.table(symbol = sort(union(unique(civic$gene), copy_number)))
genes[, genome_plot := symbol %in% genome]
fwrite(genes, "inst/extdata/default_genes.tsv", sep = "\t")
cat(nrow(genes), "genes,", sum(genes$genome_plot), "on the whole-genome plots\n")
