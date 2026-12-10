#!/usr/bin/env Rscript

library(ggplot2)
library(tidyr)
library(readr)
library(dplyr)
library(gridExtra)
library(grid)
library(ggrepel)
library(purrr)
library(argparse)

parser <- ArgumentParser(
  description = "Test if some genes are over-mutated for a specific individual."
)

# Required assembly argument
parser$add_argument(
  "-a", "--assembly",
  type = "character",
  required = TRUE,
  choices = c("hg19", "hg38"),
  help = "Genome assembly version: 'hg19' (GRCh37) or 'hg38' (GRCh38)"
)

# Input file arguments
parser$add_argument(
  "--blacklist",
  type = "character",
  default = "data/Table_S7_gene_exclusion_list_final.txt",
  help = "Path to gene exclusion list [default: %(default)s]"
)

parser$add_argument(
  "--gnomad",
  type = "character",
  default = "data/gnomAD_count_table.tsv",
  help = "Path to gnomAD theoretical mutation count table [default: %(default)s]"
)

parser$add_argument(
  "--hgnc",
  type = "character",
  default = "data/hgnc_protein_coding.txt",
  help = "Path to HGNC protein-coding gene table [default: %(default)s]"
)

parser$add_argument(
  "--biomart",
  type = "character",
  default = NULL,
  help = "Path to BioMart gene table (defaults to hg19 or hg38 file based on --assembly)"
)

parser$add_argument(
  "--variant-number",
  type = "character",
  default = "data/variant_number.tsv",
  help = "Path to per-gene variant summary table [default: %(default)s]"
)

parser$add_argument(
  "--homo-syn",
  type = "character",
  default = "data/Homo_syn_var.tsv",
  help = "Path to homozygous synonymous variants matrix [default: %(default)s]"
)

parser$add_argument(
  "--hetero-syn",
  type = "character",
  default = "data/Hetero_syn_var.tsv",
  help = "Path to heterozygous synonymous variants matrix [default: %(default)s]"
)

parser$add_argument(
  "--homo-mis",
  type = "character",
  default = "data/Homo_mis_var.tsv",
  help = "Path to homozygous missense variants matrix [default: %(default)s]"
)

parser$add_argument(
  "--hetero-mis",
  type = "character",
  default = "data/Hetero_mis_var.tsv",
  help = "Path to heterozygous missense variants matrix [default: %(default)s]"
)

parser$add_argument(
  "--homo-ptv",
  type = "character",
  default = "data/Homo_ptv_var.tsv",
  help = "Path to homozygous PTV matrix [default: %(default)s]"
)

parser$add_argument(
  "--hetero-ptv",
  type = "character",
  default = "data/Hetero_ptv_var.tsv",
  help = "Path to heterozygous PTV matrix [default: %(default)s]"
)

# Output file/prefix arguments
parser$add_argument(
  "--mut-table-prefix",
  type = "character",
  default = "data/",
  help = "Prefix/directory for per-mutation tables (<prefix><mut>_table.txt) [default: %(default)s]"
)

parser$add_argument(
  "--hist-pdf",
  type = "character",
  default = "plots/Histograms_case_only_burden_test.pdf",
  help = "Output PDF path for burden test histograms [default: %(default)s]"
)

parser$add_argument(
  "--manhattan-pdf",
  type = "character",
  default = "plots/Manhattan_plots_whole_cohort.pdf",
  help = "Output PDF path for whole-cohort Manhattan plots [default: %(default)s]"
)

parser$add_argument(
  "--syn-hits",
  type = "character",
  default = "results/synonymous_hits.tsv",
  help = "Output TSV path for synonymous hits [default: %(default)s]"
)

parser$add_argument(
  "--mis-hits",
  type = "character",
  default = "results/missense_hits.tsv",
  help = "Output TSV path for missense hits [default: %(default)s]"
)

parser$add_argument(
  "--ptv-hits",
  type = "character",
  default = "results/ptv_hits.tsv",
  help = "Output TSV path for PTV hits [default: %(default)s]"
)

parser$add_argument(
  "--alt-hits",
  type = "character",
  default = "results/protein_altering_hits.tsv",
  help = "Output TSV path for protein-altering hits [default: %(default)s]"
)

debug_args <- c(
  "-a", "hg38",
  "--blacklist", "Table_S7_gene_exclusion_list_final.txt",
  "--hgnc", "hgnc_protein_coding.txt",
  "--gnomad", "gnomad_all_chr_predicted.tsv",
  "--biomart", "proteincodinggene_db_biomart_hg19_grch37.tsv",
  "--variant-number", "variant_number.tsv",
  "--homo-syn", "Homo_syn_var.tsv",
  "--hetero-syn", "Hetero_syn_var.tsv",
  "--homo-mis", "Homo_mis_var.tsv",
  "--hetero-mis", "Hetero_mis_var.tsv",
  "--homo-ptv", "Homo_ptv_var.tsv",
  "--hetero-ptv", "Hetero_ptv_var.tsv",
  "--mut-table-prefix", "mut_tables/",
  "--hist-pdf", "Histograms_case_only_burden_test.pdf",
  "--manhattan-pdf", "Manhattan_plots_whole_cohort.png",
  "--syn-hits", "synonymous_hits.tsv",
  "--mis-hits", "missense_hits.tsv",
  "--ptv-hits", "ptv_hits.tsv",
  "--alt-hits", "protein_altering_hits.tsv"
)

if (interactive()) {
  args <- parser$parse_args(debug_args)
} else {
  args <- parser$parse_args()
}

# Ensure output directories exist
for (out_path in c(
  args$hist_pdf,
  args$manhattan_pdf,
  args$syn_hits,
  args$mis_hits,
  args$ptv_hits,
  args$alt_hits
)) {
  dir.create(
    dirname(out_path),
    recursive = TRUE,
    showWarnings = FALSE
  )
}

dir.create(
  dirname(paste0(args$mut_table_prefix, "dummy.txt")),
  recursive = TRUE,
  showWarnings = FALSE
)

theme_hist <- theme(
  panel.background = element_rect(fill = "white"),
  panel.grid = element_line(colour = "gray"),
  plot.title = element_text(hjust = 0.5, size = 18),
  panel.grid.minor = element_blank(),
  axis.text = element_text(size = 12),
  axis.title = element_text(size = 14)
)

# Load blacklist of overmutated genes
blacklist_gene_symb <- as.character(
  scan(file = args$blacklist, what = "", sep = "\n")
)

# Theoretical probabilities of mutation: one row per gene (per_gene_count_gnomAD.py output)
prob_theor <- read_tsv(args$gnomad) %>%
  dplyr::mutate(
    chromosome = as.character(chromosome),
    transcript = as.character(transcript),
    geneID = as.character(geneID)
  ) %>%
  dplyr::rename(
    Region_Length  = length,
    Region_syn_obs = obs_syn,
    Region_mis_obs = obs_mis,
    Region_ptv_obs = obs_ptv
  ) %>%
  dplyr::mutate(Region_alt_obs = Region_mis_obs + Region_ptv_obs)

usedtrans_df <- prob_theor %>%
  dplyr::group_by(geneID, transcript) %>%
  dplyr::summarise(
    usedtrans = sum(Region_Length, na.rm = TRUE),
    .groups = "drop"
  )

# HGNC protein-coding table
hgnc <- read_delim(
  args$hgnc,
  col_names = T,
  delim = "\t"
) %>%
  dplyr::select(symbol, ensembl_gene_id) %>%
  dplyr::rename(
    geneSymbol = symbol,
    ensg = ensembl_gene_id
  )

# Table with ENSG and gene symbols correspondence and other stuff
genedb <- read_tsv(args$biomart) %>%
  dplyr::select(-c("Gene start (bp)", "Gene end (bp)")) %>%
  dplyr::rename(
    ENSG = "Gene stable ID",
    transcript = "Transcript stable ID",
    chrom = "Chromosome/scaffold name",
    TransStart = "Transcript start (bp)",
    TransEnd = "Transcript end (bp)",
    TSS = "Transcription start site (TSS)",
    TranscriptLength = "Transcript length (including UTRs and CDS)",
    geneSymbol = "Gene name",
    GC_perc = "Gene % GC content"
  ) %>%
  filter(chrom %in% prob_theor$chromosome) %>%
  filter(transcript %in% prob_theor$transcript) %>%
  left_join(usedtrans_df) %>%
  left_join(prob_theor) %>%
  dplyr::mutate(ratiotrans = (usedtrans / TranscriptLength) * 100)

# Poorly covered genes (collected BEFORE they are removed from genedb)
poorlyCovGenes <- genedb %>%
  dplyr::filter(ratiotrans <= 25) %>%
  dplyr::pull(ENSG)

# Remove too poorly genes
genedb <- genedb %>%
  dplyr::filter(ratiotrans > 25)

glimpse(genedb)

# Remove blacklisted and poorly covered genes from theoretical probabilities
blacklist <- hgnc %>%
  dplyr::filter(geneSymbol %in% blacklist_gene_symb) %>%
  dplyr::select(ensg) %>%
  pull()

prob_theor <- prob_theor %>%
  dplyr::filter(!(geneID %in% blacklist)) %>%
  dplyr::filter(!(geneID %in% poorlyCovGenes))

# MAIN TABLES -------------------------------------------------------------

# Summary of the variant numbers of the datasets
# Number of variants per gene
genes_patients <- read_tsv(args$variant_number) %>%
  dplyr::mutate(
    Gene_ID = as.character(Gene_ID)
  ) %>%
  dplyr::mutate(
    Chromosome = as.character(Chromosome)
  ) %>%
  dplyr::mutate(
    Protein_altering_variants = Missense_variants + PTV
  )

genes_patients <- subset(
  genes_patients,
  !(Gene_ID %in% poorlyCovGenes)
)

no_proba <- subset(genes_patients, !Gene_ID %in% prob_theor$geneID)$Gene_ID
# Add genes for which a probability was computed with 0 variants to the genes_patients table
zero_mut <- subset(prob_theor, !geneID %in% genes_patients$Gene_ID)$geneID
zero_mutTab <- data.frame(matrix(data = 0, nrow = length(zero_mut), ncol = length(colnames(genes_patients))))
colnames(zero_mutTab) <- colnames(genes_patients)
zero_mutTab$Gene_ID <- zero_mut
zero_mutTab$Chromosome <- prob_theor$chromosome[which(prob_theor$geneID %in% zero_mut)]
genedbTMP <- genedb[match(unique(genedb$ENSG), genedb$ENSG), ]
zero_mutTab$Gene_symbol <- as.character(sapply(zero_mut, function(x) {
  ifelse(x %in% genedbTMP$ENSG,
    as.character(genedbTMP$geneSymbol[which(genedbTMP$ENSG == x)]),
    NA
  )
}))
rm(genedbTMP)
genes_patients <- rbind(genes_patients, zero_mutTab)

genedb_patients <- genedb %>%
  full_join(genes_patients, by = c("geneSymbol" = "Gene_symbol")) %>%
  dplyr::select(
    chrom, 
    geneSymbol, 
    ENSG, 
    transcript, 
    TranscriptLength,
    TransStart,
    ratiotrans, 
    usedtrans,
    Synonymous_variants, 
    Missense_variants, 
    PTV, 
    Protein_altering_variants
  ) %>%
  rename(
    "transcriptLength" = "TranscriptLength", 
    "TSS" = "TransStart", 
    "ratioTrans" = "ratiotrans",
    "usedTrans" = "usedtrans", 
    "syn_var" = "Synonymous_variants", 
    "mis_var" = "Missense_variants",
    "prot_alt_var" = "Protein_altering_variants"
  )

# Synonymous
tot_syn <- 2 * as.matrix(read.table(args$homo_syn, header = T, sep = "\t", check.names = F, row.names = 1)) +
  as.matrix(read.table(args$hetero_syn, header = T, sep = "\t", check.names = F, row.names = 1))
tot_syn <- subset(tot_syn, !(rownames(tot_syn) %in% no_proba)) # remove genes with no probability computed
tot_syn <- subset(tot_syn, !(rownames(tot_syn) %in% blacklist)) # remove blacklisted genes
tot_syn <- subset(tot_syn, !(rownames(tot_syn) %in% poorlyCovGenes)) # remove poorly covered genes
ENSG_non_mut <- subset(prob_theor, !geneID %in% rownames(tot_syn))$geneID
mat_non_mut <- matrix(data = 0, nrow = length(ENSG_non_mut), ncol = length(colnames(tot_syn)))
rownames(mat_non_mut) <- ENSG_non_mut
tot_syn <- rbind(tot_syn, mat_non_mut)
# Missense
tot_mis <- 2 * as.matrix(read.table(args$homo_mis, header = T, sep = "\t", check.names = F, row.names = 1)) +
  as.matrix(read.table(args$hetero_mis, header = T, sep = "\t", check.names = F, row.names = 1))
tot_mis <- subset(tot_mis, !(rownames(tot_mis) %in% no_proba)) # remove genes with no probability computed
tot_mis <- subset(tot_mis, !(rownames(tot_mis) %in% blacklist)) # remove blacklisted genes
tot_mis <- subset(tot_mis, !(rownames(tot_mis) %in% poorlyCovGenes)) # remove poorly covered genes
ENSG_non_mut <- subset(prob_theor, !geneID %in% rownames(tot_mis))$geneID
mat_non_mut <- matrix(data = 0, nrow = length(ENSG_non_mut), ncol = length(colnames(tot_mis)))
rownames(mat_non_mut) <- ENSG_non_mut
tot_mis <- rbind(tot_mis, mat_non_mut)
# Protein Truncating Variants
tot_ptv <- 2 * as.matrix(read.table(args$homo_ptv, header = T, sep = "\t", check.names = F, row.names = 1)) +
  as.matrix(read.table(args$hetero_ptv, header = T, sep = "\t", check.names = F, row.names = 1))
tot_ptv <- subset(tot_ptv, !(rownames(tot_ptv) %in% no_proba)) # remove genes with no probability computed
tot_ptv <- subset(tot_ptv, !(rownames(tot_ptv) %in% blacklist)) # remove blacklisted genes
tot_ptv <- subset(tot_ptv, !(rownames(tot_ptv) %in% poorlyCovGenes)) # remove poorly covered genes
ENSG_non_mut <- subset(prob_theor, !geneID %in% rownames(tot_ptv))$geneID
mat_non_mut <- matrix(data = 0, nrow = length(ENSG_non_mut), ncol = length(colnames(tot_ptv)))
rownames(mat_non_mut) <- ENSG_non_mut
tot_ptv <- rbind(tot_ptv, mat_non_mut)
# Protein Truncating Variants added to Missense (Protein Altering)
tot_alt <- tot_ptv + tot_mis[rownames(tot_ptv), ]

all_mut <- list("tot_syn" = tot_syn, 
                "tot_mis" = tot_mis, 
                "tot_ptv" = tot_ptv, 
                "tot_alt" = tot_alt, 
                "genedb_patients" = genedb_patients)


# CASE-ONLY BURDEN TEST ---------------------------------------------------


case_only_mut <- function(tot_mut, mut, out_prefix, prob_theor) {
  
  raw  <- as.matrix(tot_mut)
  nind <- ncol(raw)
  
  # per-individual normalisation to the median mutation burden
  ind_tot <- colSums(raw)
  med_mut <- median(ind_tot)
  sf      <- ifelse(ind_tot > 0, med_mut / ind_tot, 0)  # non-mutated patients contribute 0
  tot_mut_sum <- round(drop(raw %*% sf))                # named by gene (rownames)
  
  # expected counts from gnomAD, one match() instead of which() per gene
  obs      <- prob_theor[[paste0("Region_", mut, "_obs")]]
  obs_gene <- obs[match(names(tot_mut_sum), prob_theor$geneID)]
  expected <- nind * med_mut * obs_gene / sum(obs)
  
  pval <- ppois(tot_mut_sum, expected, lower.tail = FALSE)
  pval[obs_gene == 0 & tot_mut_sum == 0] <- NA
  
  # genomic-control (lambda) correction
  chisq       <- qchisq(pval, 1, lower.tail = FALSE)
  lambda      <- median(chisq, na.rm = TRUE) / qchisq(0.5, 1)
  pval_lambda <- pchisq(chisq / lambda, 1, lower.tail = FALSE)
  
  write.table(raw, paste0(out_prefix, mut, "_table.txt"), quote = FALSE, sep = "\t")
  
  gene_symbols <- prob_theor %>%
    select(geneSymbol, geneID) %>%
    rename(ensg = geneID) %>%
    distinct()
  
  tibble(
    ensg                = names(tot_mut_sum),
    pval                = pval,
    pval_adj            = p.adjust(pval, "bonferroni"),
    pval_lambda_cor     = pval_lambda,
    pval_lambda_cor_adj = p.adjust(pval_lambda, "bonferroni")
  ) %>%
    left_join(gene_symbols) %>%
    relocate(geneSymbol, .after = ensg) %>%
    arrange(pval_lambda_cor_adj) %>%
    distinct()
}

# Synonymous
synT <- case_only_mut(all_mut$tot_syn, 
                      "syn", 
                      args$mut_table_prefix,
                      prob_theor) 

# Missense
misT <- case_only_mut(all_mut$tot_mis, 
                      "mis", 
                      args$mut_table_prefix,
                      prob_theor)

# PTVs
ptvT <- case_only_mut(all_mut$tot_ptv, 
                      "ptv", 
                      args$mut_table_prefix,
                      prob_theor)

# Protein Altering
altT <- case_only_mut(all_mut$tot_alt, 
                      "alt", 
                      args$mut_table_prefix,
                      prob_theor)

# mutT <- synT %>%
#   inner_join(misT, by = "ensg") %>%
#   inner_join(ptvT, by = "ensg") %>%
#   inner_join(altT, by = "ensg")

case_only <- list(syn = synT, 
                  mis = misT, 
                  ptv = ptvT, 
                  alt = altT)
titles <- c(syn = "Synonymous", 
            mis = "Missense",
            ptv = "Protein truncating variants", 
            alt = "Protein altering variants")

data <- list(
  tot_syn = all_mut$tot_syn,
  tot_mis = all_mut$tot_mis,
  tot_ptv = all_mut$tot_ptv,
  tot_alt = all_mut$tot_alt,
  genedb_patients = all_mut$genedb_patients,
  case_only = case_only
)

# PLOT CASE-ONLY BURDEN TEST DISTRIBUTIONS --------------------------------
hists <- lapply(names(case_only), \(m)
                ggplot(case_only[[m]], aes(x = pval_lambda_cor)) +
                  geom_histogram(color = "black", fill = "white", binwidth = 0.05, boundary = 0) +
                  theme_hist +
                  ggtitle(paste(titles[[m]], "case-only burden test")) +
                  xlab("p-values")
)

pdf(args$hist_pdf, width = 14, height = 8)
grid.arrange(grobs = hists, ncol = 2)
dev.off()

res_names <- names(case_only)

for (i in seq_along(res_names)) {
  
  output <- args[[paste0(res_names[i], "_hits")]]
  
  write.table(case_only[[res_names[i]]] %>% distinct(), 
              file = output, 
              sep = "\t", 
              row.names = F, 
              quote = F)
  
}