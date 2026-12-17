#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  suppressWarnings({
    library(argparse)
    library(dplyr)
    library(data.table)
    library(purrr)
  })
})
# Parse command-line arguments
parser <- ArgumentParser(description = "Generate a 1-based BED-like file of genomic regions with >=10X coverage in >=90% of samples.")

parser$add_argument(
  "-i", "--input",
  required = TRUE,
  help = "File containing paths to mosdepth thresholds BED files (one per line)."
)

parser$add_argument(
  "-o", "--output",
  required = TRUE,
  default = "coverage.tsv",
  help = "Output BED-like file."
)

debug_args <- c(
  "-i", "testing_env/mosdepth_list.txt",
  "-o", "testing_env/coverage.tsv"
)

if (interactive()) {
  args <- parser$parse_args(debug_args)
} else {
  args <- parser$parse_args()
}

# Read input file list
mosdepth_list <- readLines(args$input)
mosdepth_list <- mosdepth_list[nzchar(mosdepth_list)]

n_samples <- length(mosdepth_list)

if (n_samples == 0) {
  stop("No input files provided.")
}

cov_df <- mosdepth_list |>
  map(~ {
    sample_name <- gsub(
      ".thresholds.bed.gz", "",
      basename(.x)
    )
    
    fread(.x) |>
      mutate(!!sample_name := as.integer(`10X` > 0)) |>
      select(`#chrom`:end, all_of(sample_name))
  }) |>
  reduce(full_join, by = c("#chrom", "start", "end")) |>
  mutate(
    coverage_fraction = rowMeans(
      pick(-`#chrom`, -start, -end),
      na.rm = TRUE
    ),
    coverage_sum = rowSums(
      pick(-`#chrom`, -start, -end,-coverage_fraction),
      na.rm = TRUE
    ),
    `#chrom` = gsub("^chr", "", `#chrom`)
  ) |>
  filter(coverage_fraction >= 0.9) |>
  select(`#chrom`:end,
         coverage_sum)

if (nrow(cov_df) == 0) {
  stop("No variants in the file. Check chromosome prefix.")
}

if (cov_df$coverage_sum %% 1 != 0) {
  stop("Coverage sum should be integer")
}

# Write output
fwrite(
  cov_df,
  args$output,
  sep = "\t",
  col.names = FALSE
)
