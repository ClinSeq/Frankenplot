# Pipeline inputs: the earlier script's options, VEP fields, PureCN, DPYD of both samples, paired SNPs, CNVkit bins

test_that("the earlier script's option names become the wrapper's, and unused inputs are dropped", {
  args <- c("--tumor_cnr", "t.cnr", "--tumor_cns", "t.cns", "--normal_cnr", "n.cnr", "--normal_cns", "n.cns",
            "--frankenplot_Rmd", "x.Rmd", "--het_snps_vcf", "snps.vcf", "--purecn_csv", "p.csv",
            "--purecn_genes_csv", "g.csv", "--svcaller_T_DEL", "d.gtf", "--svcaller_N_TRA",
            "--germline_mut_vcf", "g.vcf", "--somatic_mut_vcf", "s.vcf", "--dpyd_json_T", "t.json",
            "--dpyd_csv_N=n.csv", "--output_figure", "o.png", "--output", "o.html", "--gene-list", "genes.tsv")
  expect_identical(fp_translate_legacy_args(args), c(
    "--jumble-csv", "t.cnr", "--cns", "t.cns", "--normal-jumble-csv", "n.cnr", "--normal-cns", "n.cns",
    "--tumor-snp-vcf", "snps.vcf", "--normal-snp-vcf", "snps.vcf", "--purecn-csv", "p.csv",
    "--germline-vcf", "g.vcf", "--somatic-vcf", "s.vcf", "--dpyd-json", "t.json", "--dpyd-csv-normal", "n.csv",
    "--output-png", "o.png", "--output", "o.html", "--gene-list", "genes.tsv"))
})

test_that("every VEP field is kept, and the germline track drops variants common in any gnomAD set", {
  vcf <- tempfile(fileext = ".vcf")
  on.exit(unlink(vcf), add = TRUE)
  # common in exomes only; in none; rare in both; common in one of two co-located records
  csq <- c("T|stop_gained|HIGH|GENEA|ENST01|YES|0.3|0.2||0.25|",
           "T|stop_gained|HIGH|GENEA|ENST01|YES|0.3||||",
           "T|stop_gained|HIGH|GENEA|ENST01|YES|0.3|0.0001|0.0002|0.0002|",
           "T|stop_gained|HIGH|GENEA|ENST01|YES|0.3|0.0001&0.05||0.05|")
  writeLines(c("##fileformat=VCFv4.2",
               "##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from Ensembl VEP. Format: Allele|Consequence|IMPACT|SYMBOL|Feature|CANONICAL|AF|gnomADe_AF|gnomADg_AF|MAX_AF|CLIN_SIG\">",
               "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
               "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">",
               "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">",
               "##contig=<ID=1>",
               "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNORMAL\tTUMOR",
               sprintf("1\t%d\t.\tC\tT\t50\tPASS\tCSQ=%s\tGT:AD:DP\t0/1:40,20:60\t0/1:30,30:60",
                       c(1000L, 2000L, 3000L, 4000L), csq)), vcf)
  germ <- fp_parse_germline_vcf(vcf, genome = "hg19", gene_names = "GENEA")
  expect_identical(germ$galf_n$start, c(2000, 3000))
  expect_true(all(c("MAX_AF", "gnomADe_AF", "Feature") %in% names(germ$galf_n)))
  expect_equal(germ$galf_n$AF, c(1, 1) / 3)
  expect_equal(germ$galf_t$allele_ratio, c(0.5, 0.5))
})

test_that("PureCN's purity and ploidy are read, and an empty file gives missing values", {
  f <- tempfile(fileext = ".csv")
  e <- tempfile(fileext = ".csv")
  on.exit(unlink(c(f, e)), add = TRUE)
  data.table::fwrite(data.table::data.table(Sampleid = "x", Purity = 0.43, Ploidy = 2.71, Sex = "F"), f)
  file.create(e)
  expect_equal(unlist(fp_read_purecn(f)), c(Purity = 0.43, Ploidy = 2.71))
  expect_true(is.na(fp_read_purecn(e)$Purity))
  expect_null(fp_read_purecn(NULL))
})

test_that("the normal's DPYD genotype is reported and the evidence of both samples is kept", {
  d <- tempfile("dpyd_")
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  writeLines('{"genotype": "*1/*1", "text": "tumor"}', file.path(d, "t.json"))
  writeLines('{"genotype": "*1/*2A", "text": "normal"}', file.path(d, "n.json"))
  data.table::fwrite(data.table::data.table(file = "/x/t.bam", pos = 1, alt_frac = 0.1), file.path(d, "t.csv"))
  data.table::fwrite(data.table::data.table(file = "/y/n.bam", pos = 1, alt_frac = 0.5), file.path(d, "n.csv"))
  both <- fp_parse_dpyd(file.path(d, "t.json"), file.path(d, "t.csv"), file.path(d, "n.json"), file.path(d, "n.csv"))
  expect_identical(unlist(both$dpyd_result$genotype), "*1/*2A")
  expect_identical(both$dpyd_table$file, c("t.bam", "n.bam"))
  tumor_only <- fp_parse_dpyd(file.path(d, "t.json"), file.path(d, "t.csv"))
  expect_identical(unlist(tumor_only$dpyd_result$genotype), "*1/*1")
  expect_identical(tumor_only$dpyd_table$file, "t.bam")
})

test_that("with a normal, both allele-ratio tracks keep the SNPs present in both", {
  alf <- data.table::data.table(chromosome = c("1", "1", "2"), start = c(10, 20, 10), allele_ratio = c(0.5, 0.4, 0.6))
  alf_n <- data.table::data.table(chromosome = c("1", "2", "2"), start = c(10, 10, 30), allele_ratio = c(0.5, 0.5, 0.5))
  p <- fp_pair_snps(alf, alf_n)
  expect_identical(paste(p$alf$chromosome, p$alf$start), c("1 10", "2 10"))
  expect_identical(paste(p$alf_n$chromosome, p$alf_n$start), c("1 10", "2 10"))
  expect_identical(fp_pair_snps(alf, NULL)$alf, alf)
})

test_that("a VCF column named in the bin file's name is taken for that sample", {
  m <- matrix(0, 1, 2, dimnames = list(NULL, c("A1", "B2")))
  expect_identical(fp_select_snp_sample(m, NULL, "tumor"), 2L)
  expect_identical(fp_select_snp_sample(m, NULL, "tumor", "/d/A1.cnr"), 1L)
  expect_identical(fp_select_snp_sample(m, NULL, "normal", "/d/B2.cnr"), 2L)
})

test_that("a CNVkit .cnr gets the GC content of its target bins and renders under its sample name", {
  # also: a DPYD evidence table without the plot's columns is shown as a table only
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg19")
  skip_if_not_installed("rmarkdown")
  skip_if_not_installed("kableExtra")
  skip_if(!rmarkdown::pandoc_available(), "pandoc not available")
  out <- tempfile("fp_cnr_")
  dir.create(out)
  on.exit(unlink(out, recursive = TRUE), add = TRUE)
  fx <- annotated_panel_reference(out)
  suppressMessages(JumbleCNV::run_jumble(file.path(fx$td, "samples", "test_sample_1.counts.RDS"), fx$ref_file,
                                         output_dir = out))
  bins <- data.table::fread(file.path(out, "test_sample_1.jumble.csv"))
  cnr <- bins[, .(chromosome, start, end, gene = data.table::fifelse(is_target, "-", "Antitarget"), depth = count,
                  log2, weight = 1)]
  cnr_file <- file.path(out, "test_sample_1.cnr")
  data.table::fwrite(cnr, cnr_file, sep = "\t")

  with_gc <- fp_add_gc(fp_read_jumble_csv(cnr_file), "hg19")
  expect_true(all(is.na(with_gc[gene == "Background"]$gc)))
  expect_true(all(with_gc[gene != "Background"]$gc > 0.1 & with_gc[gene != "Background"]$gc < 0.9, na.rm = TRUE))
  expect_gt(mean(!is.na(with_gc[gene != "Background"]$gc)), 0.9)

  pc <- file.path(out, "purecn.csv")
  data.table::fwrite(data.table::data.table(Sampleid = "x", Purity = 0.43, Ploidy = 2.71), pc)
  dj <- file.path(out, "dpyd.json")
  dc <- file.path(out, "dpyd.csv")
  writeLines('{"genotype": "*1/*1", "text": "tumor"}', dj)
  data.table::fwrite(data.table::data.table(file = "/x/t.bam", pos = 1, alt_frac = 0.1), dc)
  html <- file.path(out, "report.html")
  suppressMessages(suppressWarnings(frankenplot(cnr_file, file.path(out, "test_sample_1.cns"), html, output_png = NA,
                                                genome = "hg19", purecn_csv = pc, dpyd_json = dj, dpyd_csv = dc)))
  txt <- paste(readLines(html, warn = FALSE), collapse = "\n")
  expect_match(txt, "<title>test_sample_1</title>", fixed = TRUE)
  expect_match(txt, "purecn_csv: ", fixed = TRUE)
  expect_match(txt, "DPYD genotyping result: *1/*1", fixed = TRUE)
  expect_match(txt, "alt_frac", fixed = TRUE)
  expect_match(txt, "Gene list: genes with an accepted CIViC evidence item or a Driverspec copy-number item (default", fixed = TRUE)
  expect_match(txt, "Hotspot list: Cancer Hotspots v2 and the TERT promoter (default)", fixed = TRUE)
})
