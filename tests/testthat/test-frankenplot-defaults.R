# The default gene and hotspot lists

test_that("the default lists are the CIViC genes and the Cancer Hotspots keys, and 'none' turns them off", {
  d <- fp_resolve_lists(NULL, NULL, "hg19")
  expect_true(all(c("BRAF", "KRAS", "TP53") %in% d$genes$symbol))
  expect_true(all(c("BRAF", "MYC", "MDM2", "TP53") %in% d$genes[genome_plot == TRUE]$symbol))
  expect_true(any(!d$genes$genome_plot))
  expect_match(d$note[1], sprintf("(default, %d genes; %d named on the whole-genome plots)", nrow(d$genes),
                                  sum(d$genes$genome_plot)), fixed = TRUE)
  expect_s3_class(d$hotspots, "fp_default_hotspots")
  expect_match(d$note[1], "CIViC", fixed = TRUE)
  expect_match(d$note[2], "Cancer Hotspots v2", fixed = TRUE)
  off <- fp_resolve_lists("none", "NONE", "hg19")
  expect_null(off$genes)
  expect_null(off$hotspots)
  expect_match(off$note, ": none", all = TRUE)
})

test_that("the default hotspots flag residue, in-frame, splice-site and TERT promoter variants", {
  hs <- fp_default_hotspots("hg19")
  snv <- strsplit(hs$snvs[1], " ")[[1]]
  inf <- strsplit(setdiff(hs$inframes, hs$snvs)[1], " ")[[1]]
  spl <- strsplit(setdiff(hs$genomic, unlist(fp_tert_promoter))[1], ":")[[1]]
  dt <- data.table::data.table(
    SYMBOL = c(snv[1], snv[1], snv[1], inf[1], inf[1], inf[1], "", NA, NA, NA, snv[1], snv[1]),
    Consequence = c("missense_variant", "frameshift_variant", "missense_variant", "inframe_deletion",
                    "inframe_insertion", "missense_variant", "missense_variant", "splice_donor_variant",
                    "upstream_gene_variant", "upstream_gene_variant", "synonymous_variant",
                    "stop_gained&splice_region_variant"),
    Protein_position = c(paste0(snv[2], "/99999"), paste0(snv[2], "/99999"), paste0(snv[2], "-99999/99999"),
                         paste0(inf[2], "-99999/99999"), paste0("0-", inf[2], "/99999"), inf[2],
                         paste0(snv[2], "/99999"), NA, NA, NA, paste0(snv[2], "/99999"), paste0(snv[2], "/99999")),
    chromosome = c(rep("1", 7), spl[1], "5", "chr5", "1", "1"),
    start = c(rep(1, 7), as.numeric(spl[2]), 1295228, 1295250, 1, 1))
  expect_identical(fp_match_default_hotspots(dt, hs),
                   c(TRUE, FALSE, FALSE, TRUE, TRUE, FALSE, FALSE, TRUE, TRUE, TRUE, FALSE, TRUE))
  expect_identical(fp_match_default_hotspots(dt[9:10], fp_default_hotspots("hg38")), c(FALSE, FALSE))
  expect_identical(fp_annotate_hotspots(data.table::copy(dt), hs)$is_hotspot, fp_match_default_hotspots(dt, hs))
})

test_that("a gene list's genome_plot column picks the genes named on the whole-genome plots", {
  marked <- data.frame(symbol = c("BRAF", "KRAS", "TP53"), genome_plot = c("TRUE", "no", "1"))
  g <- fp_read_gene_list(marked)
  expect_identical(g[order(symbol)]$genome_plot, c(TRUE, FALSE, TRUE))
  expect_match(fp_resolve_lists(marked, "none", "hg19")$note[1], "(3 genes; 2 named on the whole-genome plots)",
               fixed = TRUE)
  plain <- fp_read_gene_list(data.frame(symbol = c("BRAF", "KRAS")))
  expect_true(all(plain$genome_plot))
  expect_match(fp_resolve_lists(data.frame(symbol = "BRAF"), "none", "hg19")$note[1], "(1 genes).", fixed = TRUE)
  labels <- fp_gene_label_table(g, c("BRAF", "KRAS,X", "-"))
  expect_identical(labels[order(gene)]$genome_plot, c(TRUE, FALSE, TRUE))
  expect_true(all(fp_gene_label_table(JumbleCNV::read_gene_list(marked), "BRAF")$genome_plot))
})
