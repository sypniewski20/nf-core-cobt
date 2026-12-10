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

args <- parser$parse_args()

# Read input file list
mosdepth_list <- readLines(args$input)
mosdepth_list <- mosdepth_list[nzchar(mosdepth_list)]

n_samples <- length(mosdepth_list)

if (n_samples == 0) {
  stop("No input files provided.")
}

# Read and merge coverage files
cov_df <- mosdepth_list |>
  map(~ {
    sample_name <- gsub(
      ".thresholds.bed.gz", "",
      basename(.x)
    )

    fread(.x) |>
      transmute(
        chromosome = `#chrom`,
        start = start,
        end = end,
        !!sample_name := as.integer(
          `10X` / (`end` - `start`) >= 0.9
        )
      )
  }) |>
  reduce(full_join, by = c("chromosome", "start", "end"))

if (nrow(cov_df) == 0) {
  stop("No variants in the file. Check chromosome prefix.")
}

# Calculate number of samples meeting coverage criterion
cov_file <- cov_df |>
  mutate(
    cov_sum = rowSums(
      across(-c(chromosome, start, end)),
      na.rm = TRUE
    )
  ) |>
  filter(cov_sum >= ceiling(0.9 * n_samples)) |>
  mutate(
    start = as.integer(start) + 1,
    end = as.integer(end)
  ) |>
  mutate(
    chromosome = factor(
      chromosome,
      levels = c(as.character(1:22), "X", "Y")
    )
  ) |>
  arrange(chromosome, start) |>
  select(chromosome, start, end, cov_sum) |>
  mutate(chromosome = as.character(chromosome))

# Write output
fwrite(
  cov_file,
  args$output,
  sep = "\t",
  col.names = FALSE
)
