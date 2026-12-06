# Option names of the Snakemake pipeline's earlier report script, and the wrapper options each becomes
fp_legacy_options <- list(
  tumor_cnr = "--jumble-csv", tumor_cns = "--cns", normal_cnr = "--normal-jumble-csv", normal_cns = "--normal-cns",
  het_snps_vcf = c("--tumor-snp-vcf", "--normal-snp-vcf"), germline_mut_vcf = "--germline-vcf",
  somatic_mut_vcf = "--somatic-vcf", dpyd_json_T = "--dpyd-json", dpyd_csv_T = "--dpyd-csv",
  dpyd_json_N = "--dpyd-json-normal", dpyd_csv_N = "--dpyd-csv-normal", purecn_csv = "--purecn-csv",
  output_figure = "--output-png", output = "--output"
)

# Options of the earlier script for inputs the report does not use
fp_ignored_legacy_options <- c(
  "frankenplot_Rmd", "output_hrd", "purity_model_file", "purecn_genes_csv", "purecn_loh_csv", "purecn_variants_csv",
  paste0("svcaller_", rep(c("T", "N"), each = 4), "_", c("DEL", "DUP", "INV", "TRA"))
)

#' Translate the earlier report script's options
#'
#' The Snakemake pipeline calls the report with underscore option names (`--tumor_cnr FILE`). Each is replaced by the
#' wrapper's option; `--het_snps_vcf` gives both SNP VCFs. Options for inputs the report does not use (SV calls,
#' PureCN's gene, LOH and variant tables) are dropped with their values. Other arguments are kept as they are.
#'
#' @param args Command-line arguments.
#' @return The arguments with the wrapper's option names.
#' @noRd
fp_translate_legacy_args <- function(args) {
  out <- character(0)
  i <- 1L
  while (i <= length(args)) {
    a <- args[i]
    name <- sub("^--", "", sub("=.*$", "", a))
    if (!startsWith(a, "--") || !name %in% c(names(fp_legacy_options), fp_ignored_legacy_options)) {
      out <- c(out, a)
      i <- i + 1L
      next
    }
    value <- NULL
    if (grepl("=", a, fixed = TRUE)) {
      value <- sub("^[^=]*=", "", a)
      i <- i + 1L
    } else if (i < length(args) && !startsWith(args[i + 1L], "--")) {
      value <- args[i + 1L]
      i <- i + 2L
    } else {
      i <- i + 1L
    }
    if (is.null(value) || name %in% fp_ignored_legacy_options) next
    for (opt in fp_legacy_options[[name]]) out <- c(out, opt, value)
  }
  out
}
