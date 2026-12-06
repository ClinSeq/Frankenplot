# Frankenplot

Frankenplot renders an interactive HTML report of a tumor sample, with its normal when there is one, from a sequencing pipeline's outputs: copy number and segments, SNP allele ratios, somatic and germline variants (VEP-annotated VCFs), the HRD score table, the DPYD genotype and PureCN's purity and ploidy. Copy number is read from JumbleCNV's bin and segment files or from CNVkit's `.cnr` and `.cns`; for bins without GC content it is computed from the genome (BSgenome). The main tumor overview is also written as a static PNG.

```r
hrd_table <- data.table::fread("jumble_results/tumor_sample.jumble_hrd.csv")

frankenplot(
  tumor_jumble_csv = "jumble_results/tumor_sample.jumble.csv",
  tumor_cns = "jumble_results/tumor_sample.cns",
  output_file = "tumor_sample_frankenplot.html",
  tumor_snp_vcf = "germline_snps.vcf.gz",       # Optional: SNP allele ratios
  somatic_vcf = "somatic_mutations.vcf.gz",      # Optional: somatic overlay
  germline_vcf = "germline_mutations.vcf.gz",    # Optional: germline overlay
  hrdtable = hrd_table,                         # Optional: the JumbleHRD score table
  gene_list = "genes.tsv",                      # Optional: genes to label; germline track
  hotspot_list = "hotspots.tsv",                # Optional: somatic variants to flag
  output_png = "tumor_sample_frankenplot.png"    # Optional: static tumor plot
)
```

The gene list sets which genes are labelled and shown in the Frankenplot germline track; the hotspot list sets which variants are flagged. Each listed gene has one colour in every plot. A gene list may carry a `genome_plot` column (TRUE or FALSE): the whole-genome plots then name only the genes marked TRUE, and the chromosome plots name them all. Without lists the report uses its defaults: the genes with an accepted CIViC evidence item or a Driverspec copy-number item, of which the whole-genome plots name a subset (`data-raw/default_genes.R` states the rule), and the Cancer Hotspots v2 hotspots with the TERT promoter positions C228 and C250. `"none"` turns a list off.

## Command line

The wrapper also writes the main tumor overview figure as a static PNG. Find it with `system.file("scripts", "jumble-frankenplot.R", package = "Frankenplot")`.

**Basic usage:**
```bash
Rscript jumble-frankenplot.R -j sample.jumble.csv -c sample.cns -o sample.frankenplot.html
```

**With explicit static PNG path:**
```bash
Rscript jumble-frankenplot.R -j sample.jumble.csv -c sample.cns -o sample.frankenplot.html --output-png sample.frankenplot.png
```

**Options:**
- `-j, --jumble-csv FILE`: Tumor bin file, `.jumble.csv` or CNVkit `.cnr` (required)
- `-c, --cns FILE`: Tumor .cns segment file (required)
- `-o, --output FILE`: Output HTML report file (required)
- `--output-png FILE`: Static tumor overview PNG [default: output HTML path with .png extension]
- `--normal-jumble-csv FILE`: Normal bin file, `.jumble.csv` or CNVkit `.cnr` (optional)
- `--normal-cns FILE`: Normal .cns segment file (optional)
- `--tumor-snp-vcf FILE`: Tumor SNP VCF for allele-ratio plotting (optional)
- `--normal-snp-vcf FILE`: Normal SNP VCF for allele-ratio plotting (optional; may be the tumor's two-sample VCF). With a normal, both tracks show the SNPs that pass the depth and heterozygosity filter in both samples.
- `-s, --somatic-vcf FILE`: Somatic mutation VCF for variant overlay (optional)
- `--germline-vcf FILE`: Germline mutation VCF for variant overlay (optional)
- `--tumor-sample-name NAME`, `--normal-sample-name NAME`: Sample-name hints for choosing the VCF columns (optional; without them, a column whose name occurs in the bin file's name is taken, then name patterns such as `-T-` and `-N-`)
- `-g, --genome GENOME`: `hg19` or `hg38` [default: detected]
- `--hrdtable FILE`: JumbleHRD score table `<sample>.jumble_hrd.csv` (optional)
- `--qc-file FILE`: QC metrics CSV file (optional; auto-detected when omitted)
- `--dpyd-json FILE`, `--dpyd-csv FILE`: The tumor's DPYD genotyping result and evidence for the report's DPYD tab (optional)
- `--dpyd-json-normal FILE`, `--dpyd-csv-normal FILE`: The normal's; its genotype is the one reported, and the evidence of both samples is shown (optional)
- `--purecn-csv FILE`: PureCN's `<sample>.csv`, whose ploidy and purity go in the plot title (optional)
- `--gene-list FILE`: Gene list whose genes are labelled and whose rare germline variants are shown; an optional `genome_plot` column picks the genes named on the whole-genome plots [default: the genes with an accepted CIViC evidence item or a Driverspec copy-number item; `none` for no list]
- `--hotspot-list FILE`: Hotspot list whose somatic variants are flagged [default: Cancer Hotspots v2 and the TERT promoter; `none` for no list]

The Snakemake pipeline's option names are also accepted: `--tumor_cnr`, `--tumor_cns`, `--normal_cnr`, `--normal_cns`, `--het_snps_vcf` (both SNP VCFs), `--germline_mut_vcf`, `--somatic_mut_vcf`, `--dpyd_json_T`, `--dpyd_csv_T`, `--dpyd_json_N`, `--dpyd_csv_N`, `--purecn_csv`, `--output_figure` and `--output`. `--frankenplot_Rmd`, `--output_hrd`, `--purity_model_file`, the `--svcaller_*` options and PureCN's gene, LOH and variant tables are accepted and not used.

The report's Session Info lists the arguments it was made with.

**Output files:**
- `<sample>.frankenplot.html` - Interactive Frankenplot report
- `<sample>.frankenplot.png` - Static main tumor overview plot

## Bundled data

The default lists are third-party data under their own terms; see `inst/COPYRIGHTS`. The hotspot keys contain information from Cancer Hotspots (cancerhotspots.org), made available under the Open Database License (ODbL) 1.0. The gene list is from CIViC (civicdb.org) and IntOGen (intogen.org), both CC0 1.0, and Driverspec, made available under the ODbL 1.0.

## Installation

```r
remotes::install_github("ClinSeq/Frankenplot")
```

This installs JumbleCNV and the Bioconductor packages Frankenplot imports. Rendering needs pandoc, which RStudio includes.
