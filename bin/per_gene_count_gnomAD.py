#!/usr/bin/env python3
"""
Calculate one summary row per gene by aggregating
region lengths and observed synonymous, missense,
and PTV variants.
"""

import pandas as pd
import numpy as np

# Input and output files
predictfile = "gnomad_all_chr_predicted.tsv"
pergenefile = "gnomAD_count_table.tsv"

# Read input data
data = pd.read_csv(predictfile, sep="\t")

# Extract chromosome from MappedGencodeGenomicRegions
data["chromosome"] = (
    data["MappedGencodeGenomicRegions"]
    .str.extract(r"^\[(?:chr)?([^:]+):", expand=False)
)

# Columns to aggregate
sum_columns = [
    "Region_Length",
    "Region_syn_obs",
    "Region_mis_obs",
    "Region_ptv_obs"
]

# Convert numerical columns, handling missing values
for col in sum_columns:
    data[col] = pd.to_numeric(data[col], errors="coerce")

# Group by gene and aggregate
gene_summary = (
    data.groupby("geneID", sort=False)
    .agg(
        chromosome=("chromosome", "first"),
        transcript=("transcript", "first"),
        geneSymbol=("geneSymbol", "first"),
        length=("Region_Length", "sum"),
        obs_syn=("Region_syn_obs", lambda x: x.sum()),
        obs_mis=("Region_mis_obs", lambda x: x.sum()),
        obs_ptv=("Region_ptv_obs", lambda x: x.sum())
    )
    .reset_index()
)

# Same column order as original COBT (column 2 = transcript, used by FILTER_TABLES)
gene_summary = gene_summary[["chromosome", "transcript", "geneID", "length", "obs_syn", "obs_mis", "obs_ptv", "geneSymbol"]]

# Write output
gene_summary.to_csv(
    pergenefile,
    sep="\t",
    index=False,
    na_rep="NA"
)

print(f"Finished! Results written to {pergenefile}")
print(f"Number of genes: {len(gene_summary)}")