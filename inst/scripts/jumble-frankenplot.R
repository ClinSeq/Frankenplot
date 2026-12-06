#!/usr/bin/env Rscript
# Frankenplot - Command-line wrapper for frankenplot()
# Usage: Rscript jumble-frankenplot.R -j <tumor.jumble.csv> -c <tumor.cns> -o <output.html>
# The earlier report script's option names (--tumor_cnr, --het_snps_vcf, ...) are also accepted.

suppressPackageStartupMessages(library(optparse))

# Prefer the installed package, but allow source-checkout validation before
# installation. This keeps wrapper tests active during local development.
if (requireNamespace("Frankenplot", quietly = TRUE)) {
    suppressPackageStartupMessages(library(Frankenplot))
}

# When this wrapper is run directly from an uninstalled source checkout, the
# installed Frankenplot package may lag behind the source tree. Fall back to loading
# the source checkout if the installed package does not yet export frankenplot().
if (!exists("frankenplot", mode = "function")) {
    file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(file_arg) > 0) {
        script_path <- normalizePath(sub("^--file=", "", file_arg[1]), mustWork = FALSE)
        package_root <- normalizePath(file.path(dirname(script_path), "..", ".."), mustWork = FALSE)
        description_file <- file.path(package_root, "DESCRIPTION")
        if (file.exists(description_file) && requireNamespace("devtools", quietly = TRUE)) {
            suppressPackageStartupMessages(devtools::load_all(package_root, quiet = TRUE))
        }
    }
}

if (!exists("frankenplot", mode = "function")) {
    stop("frankenplot() is not available. Install the current Frankenplot package or run the wrapper from a source checkout with devtools available.")
}

# Define command-line options
option_list <- list(
    make_option(c("-j", "--jumble-csv"),
        type = "character", default = NULL,
        help = "Tumor bin file, .jumble.csv or CNVkit .cnr (required)", metavar = "FILE"
    ),
    make_option(c("-c", "--cns"),
        type = "character", default = NULL,
        help = "Tumor .cns segment file (required)", metavar = "FILE"
    ),
    make_option(c("-o", "--output"),
        type = "character", default = NULL,
        help = "Output HTML report file (required)", metavar = "FILE"
    ),
    make_option("--output-png",
        type = "character", default = NULL,
        help = "Static tumor overview PNG file (optional; defaults to output HTML path with .png extension)", metavar = "FILE"
    ),
    make_option("--normal-jumble-csv",
        type = "character", default = NULL,
        help = "Normal bin file, .jumble.csv or CNVkit .cnr (optional)", metavar = "FILE"
    ),
    make_option("--normal-cns",
        type = "character", default = NULL,
        help = "Normal .cns segment file (optional)", metavar = "FILE"
    ),
    make_option("--tumor-snp-vcf",
        type = "character", default = NULL,
        help = "Tumor SNP VCF for allele-ratio plotting (optional)", metavar = "FILE"
    ),
    make_option("--normal-snp-vcf",
        type = "character", default = NULL,
        help = "Normal SNP VCF for allele-ratio plotting (optional; may be the tumor's two-sample VCF)", metavar = "FILE"
    ),
    make_option(c("-s", "--somatic-vcf"),
        type = "character", default = NULL,
        help = "Somatic mutation VCF for variant overlay (optional)", metavar = "FILE"
    ),
    make_option("--germline-vcf",
        type = "character", default = NULL,
        help = "Germline mutation VCF for variant overlay (optional)", metavar = "FILE"
    ),
    make_option("--tumor-sample-name",
        type = "character", default = NULL,
        help = "Tumor sample name hint for VCF sample-column selection (optional)", metavar = "NAME"
    ),
    make_option("--normal-sample-name",
        type = "character", default = NULL,
        help = "Normal sample name hint for VCF sample-column selection (optional)", metavar = "NAME"
    ),
    make_option(c("-g", "--genome"),
        type = "character", default = NULL,
        help = "Genome build: 'hg19' or 'hg38' [default: auto-detect]", metavar = "GENOME"
    ),
    make_option("--hrdtable",
        type = "character", default = NULL,
        help = "Precomputed JumbleHRD score table (<sample>.jumble_hrd.csv) (optional)", metavar = "FILE"
    ),
    make_option("--qc-file",
        type = "character", default = NULL,
        help = "QC metrics CSV file (optional; auto-detected from tumor .jumble.csv when omitted)", metavar = "FILE"
    ),
    make_option("--dpyd-json",
        type = "character", default = NULL,
        help = "Tumor DPYD JSON result file (optional)", metavar = "FILE"
    ),
    make_option("--dpyd-csv",
        type = "character", default = NULL,
        help = "Tumor DPYD CSV evidence file (optional)", metavar = "FILE"
    ),
    make_option("--dpyd-json-normal",
        type = "character", default = NULL,
        help = "Normal DPYD JSON result file (optional; its genotype is the one reported)", metavar = "FILE"
    ),
    make_option("--dpyd-csv-normal",
        type = "character", default = NULL,
        help = "Normal DPYD CSV evidence file (optional)", metavar = "FILE"
    ),
    make_option("--purecn-csv",
        type = "character", default = NULL,
        help = "PureCN <sample>.csv, whose ploidy and purity go in the plot title (optional)", metavar = "FILE"
    ),
    make_option("--gene-list",
        type = "character", default = NULL,
        help = "Gene list (tab- or comma-separated; see ?run_jumble) whose genes are labelled; an optional genome_plot column (TRUE/FALSE) picks the genes named on the whole-genome plots [default: the genes with an accepted CIViC evidence item or a Driverspec copy-number item; 'none' for no list]", metavar = "FILE"
    ),
    make_option("--hotspot-list",
        type = "character", default = NULL,
        help = "Hotspot list (tab- or comma-separated; see ?run_jumble) whose variants are flagged [default: Cancer Hotspots v2 and the TERT promoter; 'none' for no list]", metavar = "FILE"
    )
)

opt_parser <- OptionParser(
    usage = "Usage: %prog [options]",
    option_list = option_list,
    description = "\nGenerate a Frankenplot HTML genome report from a sequencing pipeline's outputs.\n\nExamples:\n  Rscript jumble-frankenplot.R -j sample.jumble.csv -c sample.cns -o sample.frankenplot.html\n  Rscript jumble-frankenplot.R -j tumor.jumble.csv -c tumor.cns -o report.html --tumor-snp-vcf sample.vcf.gz --somatic-vcf sample.somatic.vep.vcf.gz\n  Rscript jumble-frankenplot.R -j tumor.jumble.csv -c tumor.cns -o report.html --normal-jumble-csv normal.jumble.csv --normal-cns normal.cns --tumor-snp-vcf paired.vcf.gz --normal-snp-vcf paired.vcf.gz"
)

opt <- parse_args(opt_parser, args = Frankenplot:::fp_translate_legacy_args(commandArgs(trailingOnly = TRUE)))

# Validate required inputs
if (is.null(opt$`jumble-csv`)) {
    stop("Tumor bin file (--jumble-csv) is required")
}

if (is.null(opt$cns)) {
    stop("Tumor .cns segment file (--cns) is required")
}

if (is.null(opt$output)) {
    stop("Output HTML report file (--output) is required")
}

# Validate required file existence
if (!file.exists(opt$`jumble-csv`)) {
    stop("Tumor bin file not found: ", opt$`jumble-csv`)
}

if (!file.exists(opt$cns)) {
    stop("Tumor .cns segment file not found: ", opt$cns)
}

# Validate optional file existence
optional_files <- list(
    `--normal-jumble-csv` = opt$`normal-jumble-csv`,
    `--normal-cns` = opt$`normal-cns`,
    `--tumor-snp-vcf` = opt$`tumor-snp-vcf`,
    `--normal-snp-vcf` = opt$`normal-snp-vcf`,
    `--somatic-vcf` = opt$`somatic-vcf`,
    `--germline-vcf` = opt$`germline-vcf`,
    `--hrdtable` = opt$hrdtable,
    `--qc-file` = opt$`qc-file`,
    `--dpyd-json` = opt$`dpyd-json`,
    `--dpyd-csv` = opt$`dpyd-csv`,
    `--dpyd-json-normal` = opt$`dpyd-json-normal`,
    `--dpyd-csv-normal` = opt$`dpyd-csv-normal`,
    `--purecn-csv` = opt$`purecn-csv`
)

for (nm in names(optional_files)) {
    path <- optional_files[[nm]]
    if (!is.null(path) && !file.exists(path)) {
        stop(nm, " file not found: ", path)
    }
}

# Require paired normal copy-number inputs when normal data are supplied.
has_normal_csv <- !is.null(opt$`normal-jumble-csv`)
has_normal_cns <- !is.null(opt$`normal-cns`)
if (xor(has_normal_csv, has_normal_cns)) {
    stop("Normal copy-number input requires both --normal-jumble-csv and --normal-cns")
}

# Validate genome if supplied.
if (!is.null(opt$genome) && !(opt$genome %in% c("hg19", "hg38"))) {
    stop("Genome must be 'hg19' or 'hg38' when supplied")
}

# Create output directories when needed.
output_dir <- dirname(opt$output)
if (!identical(output_dir, ".") && !dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
}
if (!is.null(opt$`output-png`)) {
    output_png_dir <- dirname(opt$`output-png`)
    if (!identical(output_png_dir, ".") && !dir.exists(output_png_dir)) {
        dir.create(output_png_dir, recursive = TRUE)
    }
}

# Read an externally supplied copy-number feature table if supplied.
hrdtable <- NULL
if (!is.null(opt$hrdtable)) {
    hrdtable <- data.table::fread(opt$hrdtable)
}

cat("Frankenplot Report\n")
cat("==================\n\n")
cat("Tumor bins:", opt$`jumble-csv`, "\n")
cat("Tumor CNS:", opt$cns, "\n")
if (has_normal_csv) {
    cat("Normal bins:", opt$`normal-jumble-csv`, "\n")
    cat("Normal CNS:", opt$`normal-cns`, "\n")
}
if (!is.null(opt$`tumor-snp-vcf`)) {
    cat("Tumor SNP VCF:", opt$`tumor-snp-vcf`, "\n")
}
if (!is.null(opt$`normal-snp-vcf`)) {
    cat("Normal SNP VCF:", opt$`normal-snp-vcf`, "\n")
}
if (!is.null(opt$`somatic-vcf`)) {
    cat("Somatic VCF:", opt$`somatic-vcf`, "\n")
}
if (!is.null(opt$`germline-vcf`)) {
    cat("Germline VCF:", opt$`germline-vcf`, "\n")
}
if (!is.null(opt$hrdtable)) {
    cat("JumbleHRD score table:", opt$hrdtable, "\n")
}
if (!is.null(opt$`qc-file`)) {
    cat("QC file:", opt$`qc-file`, "\n")
}
if (!is.null(opt$`dpyd-json`)) {
    cat("DPYD JSON:", opt$`dpyd-json`, "\n")
}
if (!is.null(opt$`dpyd-csv`)) {
    cat("DPYD CSV:", opt$`dpyd-csv`, "\n")
}
if (!is.null(opt$`dpyd-json-normal`)) {
    cat("Normal DPYD JSON:", opt$`dpyd-json-normal`, "\n")
}
if (!is.null(opt$`dpyd-csv-normal`)) {
    cat("Normal DPYD CSV:", opt$`dpyd-csv-normal`, "\n")
}
if (!is.null(opt$`purecn-csv`)) {
    cat("PureCN:", opt$`purecn-csv`, "\n")
}
if (!is.null(opt$`gene-list`)) {
    cat("Gene list:", opt$`gene-list`, "\n")
}
if (!is.null(opt$`hotspot-list`)) {
    cat("Hotspot list:", opt$`hotspot-list`, "\n")
}
cat("Genome:", if (is.null(opt$genome)) "auto" else opt$genome, "\n")
cat("Output:", opt$output, "\n")
cat("Static PNG:", if (is.null(opt$`output-png`)) "auto" else opt$`output-png`, "\n\n")

# Generate report.
frankenplot(
    tumor_jumble_csv = opt$`jumble-csv`,
    tumor_cns = opt$cns,
    output_file = opt$output,
    normal_jumble_csv = opt$`normal-jumble-csv`,
    normal_cns = opt$`normal-cns`,
    tumor_snp_vcf = opt$`tumor-snp-vcf`,
    normal_snp_vcf = opt$`normal-snp-vcf`,
    somatic_vcf = opt$`somatic-vcf`,
    germline_vcf = opt$`germline-vcf`,
    tumor_sample_name = opt$`tumor-sample-name`,
    normal_sample_name = opt$`normal-sample-name`,
    genome = opt$genome,
    hrdtable = hrdtable,
    qc_file = opt$`qc-file`,
    dpyd_json = opt$`dpyd-json`,
    dpyd_csv = opt$`dpyd-csv`,
    output_png = opt$`output-png`,
    gene_list = opt$`gene-list`,
    hotspot_list = opt$`hotspot-list`,
    purecn_csv = opt$`purecn-csv`,
    dpyd_json_normal = opt$`dpyd-json-normal`,
    dpyd_csv_normal = opt$`dpyd-csv-normal`
)

cat("\n✓ Frankenplot report generated\n")
cat("  - File:", opt$output, "\n")
cat("  - Static PNG:", if (is.null(opt$`output-png`)) sub("\\.html?$", ".png", opt$output, ignore.case = TRUE) else opt$`output-png`, "\n")
cat("\nDone.\n")
