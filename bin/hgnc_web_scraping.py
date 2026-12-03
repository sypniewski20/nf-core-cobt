#!/usr/bin/env python3
# Script to download HGNC gene symbols & other info

from urllib.request import urlopen
import pandas as pd

url = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/locus_groups/protein-coding_gene.txt"
with urlopen(url) as data:
    tab = pd.read_csv(data, sep="\t", header=0, low_memory=False)

tab.to_csv(path_or_buf="hgnc_protein_coding.txt", sep="\t", na_rep="NA", index=False)