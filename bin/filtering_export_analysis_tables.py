#!/usr/bin/env python3
# Keep only 1 transcript (APPRIS PRINCIPAL) per variant and only synonymous and missense
# Keep only variants at low frequency both in the patients cohort and in gnomAD
# And export all the needed tables for analysis

import argparse
import os
import sys
import hail as hl
import pandas as pd

sys.stdout.reconfigure(line_buffering=True)

descr = "filtering_export_analysis_tables.py \n"
descr += "usage: python src/filtering_export_analysis_tables.py -d 100g -e 64g -c 50 -t /data-tmp/antoine_data/hailTMP \n"
parser = argparse.ArgumentParser(description=descr)
parser.add_argument('-d', '--driver_memory', required=True, help='memory for Spark driver (e.g. 100g)')
parser.add_argument('-e', '--executor_memory', required=False, default="64g", help='memory for Spark executors (e.g. 64g)')
parser.add_argument('-c', '--cores', required=True, help='number of cores to use (e.g. 12)')
parser.add_argument('-t', '--tmp_hail', required=True, help='path to your hail temporary folder')
parser.add_argument('-ts', '--transcript_list', required=False, default='transcript_list.tsv', help='path to the list of APPRIS PRINCIPAL transcripts')
parser.add_argument('--vcf', required=False, default='patients_annotated.vcf.bgz', help='path to the annotated vcf file')
parser.add_argument('-gh', '--gnomad_hail', required=False, default='gnomad.exomes.v4.1.1.sites.ht', help='path to the gnomAD hail table')
parser.add_argument('-a', '--assembly', required=True, choices=['hg19', 'hg38'], help='Genome assembly: hg19 or hg38')

args = parser.parse_args()

hl.init(
    master=f"local[{args.cores}]",
    tmp_dir=args.tmp_hail,  # CHANGED: Hail's own temp files also go to your tmp folder (default is /tmp)
    spark_conf={
        "spark.local.dir": args.tmp_hail,
        "spark.driver.extraJavaOptions": f"-Djava.io.tmpdir={args.tmp_hail}",
        "spark.driver.memory": args.driver_memory,
        "spark.executor.memory": args.executor_memory
    }
)

# import the list of APPRIS PRINCIPAL transcripts
transcriptlist = args.transcript_list

# Create a list of all APPRIS principal transcripts
appris = []
with open(transcriptlist) as tab:
    for t in tab:
        appris.append(t.lstrip().split()[1])
appris = hl.literal(appris)

# Create a dictionary to change the chromosome name while importing the vcf

refgen = {
    'hg19': 'GRCh37',
    'hg38': 'GRCh38'
}

chrs = [str(i) for i in range(1, 23)] + ['X', 'Y']
if args.assembly == 'hg19':
    dict_chr = {f'chr{c}': c for c in chrs}
    dict_chr['chrM'] = 'MT'
else:
    dict_chr = {c: f'chr{c}' for c in chrs}
    dict_chr['MT'] = 'chrM'

# CHANGED: min_partitions. A VCF with ~20k variants is small enough to be read as a single
# partition, which means the whole pipeline (including the gnomAD join) runs on 1 core.
print(f'Loading VCF file from {args.vcf}')
patients = hl.import_vcf(args.vcf,
                         contig_recoding=dict_chr,
                         reference_genome=refgen[args.assembly],
                         force_bgz=True,
                         array_elements_required=False,
                         min_partitions=4 * int(args.cores))

# Add a column with the consequences of the transcripts kept
patients_prun = patients.annotate_rows(info = patients.info.annotate(conseq = hl.map(
    lambda x: x.split('\\|')[1], patients.info.CSQ)))

# Function to prioritize coding consequences (PTV > missense > synonymous)
prot_truncating = ["stop_gained",
                   "splice_acceptor_variant",
                   "splice_donor_variant",
                   "frameshift_variant"]
prot_truncating = hl.literal(prot_truncating)
def Prioritize_CSQ(x):
    terms = x.split('&')
    return (hl.case()
            .when(terms.any(lambda t: prot_truncating.contains(t)), 3)
            .when(terms.contains('missense_variant'), 2)
            .when(terms.contains('synonymous_variant'), 1)
            .or_missing())

# Create a new column with the score of prioritization of the consequences
# CHANGED: non-coding consequences get 0 instead of missing. When the array contains missing
# values, prio.index(...) returns missing if any missing value comes AFTER the best transcript,
# e.g. [2, NA, 1].index(2) gives NA instead of 0. The old filter then dropped those variants.
patients_prun = patients_prun.annotate_rows(info = patients_prun.info.annotate(prio = hl.map(
    lambda x: hl.coalesce(Prioritize_CSQ(x), 0), patients_prun.info.conseq)))
# Create a new column with index of the highest prioritization score
patients_prun = patients_prun.annotate_rows(info = patients_prun.info.annotate(
    prio_idx = patients_prun.info.prio.index(hl.max(patients_prun.info.prio))))
# Remove variants without any synonymous, missense or PTV coding consequence
patients_prun = patients_prun.filter_rows(hl.max(patients_prun.info.prio) > 0)
# Keep only the transcript with the highest prioritization score
# CHANGED: also store the category (syn/mis/ptv) from the prioritization score. The consequence
# string can be compound (e.g. 'missense_variant&splice_region_variant'), so exact comparisons
# like conseq == 'missense_variant' missed those variants in the exported counts.
patients_prun = patients_prun.annotate_rows(info = patients_prun.info.annotate(
    CSQ = patients_prun.info.CSQ[patients_prun.info.prio_idx],
    category = hl.literal({1: 'syn', 2: 'mis', 3: 'ptv'})[
        patients_prun.info.prio[patients_prun.info.prio_idx]]))
patients_prun = patients_prun.annotate_rows(info = patients_prun.info.drop('prio', 'prio_idx'))
# Replace conseq with the only remaining conseq
patients_prun = patients_prun.annotate_rows(info = patients_prun.info.annotate(
    conseq = patients_prun.info.CSQ.split('\\|')[1]))

print(f'Loading gnomAD Hail table from {args.gnomad_hail}')
gnomad_file = args.gnomad_hail
if not os.path.exists(gnomad_file):
    sys.exit(f"Error: File '{gnomad_file}' does not exist.")
gnomad = hl.read_table(gnomad_file)
# CHANGED: hl.eval reads the global field directly

if args.assembly == 'hg38':
    gnomad_index = hl.eval(gnomad.freq_index_dict['adj'])
elif args.assembly == 'hg19':
    gnomad_index = hl.eval(gnomad.freq_index_dict['gnomad'])


# CHANGED: join on locus AND alleles (the table's own key). Keyed by locus only, Hail takes the
# first gnomAD allele at that position, so at multi-allelic sites you got another allele's AF.
# This assumes your VCF has one ALT allele per record (e.g. split with bcftools norm -m-any).
patients_gnomad = patients_prun.annotate_rows(freq = gnomad[patients_prun.row_key].freq)
# Only keep variants with gnomAD AF <= 0.1% (keep also missing data from gnomAD)
patients_gnomad = patients_gnomad.annotate_rows(info = patients_gnomad.info.annotate(
    AF_gnomAD = patients_gnomad.freq.AF[gnomad_index]))
patients_gnomad = patients_gnomad.filter_rows((patients_gnomad.info.AF_gnomAD <= 0.001) |
                                              (hl.is_missing(patients_gnomad.info.AF_gnomAD)), keep = True)

# Extract ENSG and gene symbol
print('Extracting ENSG and gene symbol from the CSQ field')
patients_gnomad = patients_gnomad.annotate_rows(info = patients_gnomad.info.annotate(
    ensg = patients_gnomad.info.CSQ.split('\\|')[4]))
patients_gnomad = patients_gnomad.annotate_rows(info = patients_gnomad.info.annotate(
    genesymbol = patients_gnomad.info.CSQ.split('\\|')[3]))

# Export the matrix table
# CHANGED: checkpoint instead of write. write() saved the file but the variable still pointed to
# the unexecuted pipeline, so every action below redid the VCF import and the gnomAD join.
# checkpoint() writes the same file and returns a matrix table that reads from it.
print(f'Checkpointing the filtered matrix table to {os.path.join(args.tmp_hail, "hail_matrix_patients.mt")}')
patients_gnomad = patients_gnomad.checkpoint('hail_matrix_patients.mt', overwrite=True)

# CHANGED: warn if multi-allelic records are present (their gnomAD lookup can't match)
n_multi = patients_gnomad.aggregate_rows(hl.agg.count_where(hl.len(patients_gnomad.alleles) > 2))
if n_multi > 0:
    print(f'WARNING: {n_multi} multi-allelic records found. They cannot be matched to gnomAD '
          'and were kept as if absent from gnomAD. Split the VCF to biallelic records first.')

##### EXPORT THE TABLES #####

# Create a dictionary with the number of variants for each gene
# CHANGED: count categories from info.category instead of exact conseq strings
var_nbr = patients_gnomad.aggregate_rows(
    hl.agg.group_by(hl.struct(chrom = patients_gnomad.locus.contig,
                              ensg=patients_gnomad.info.ensg,
                              genesymbol=patients_gnomad.info.genesymbol),
                    hl.struct(
                        total = hl.agg.count(),
                        num_syn = hl.agg.count_where(patients_gnomad.info.category == 'syn'),
                        num_mis = hl.agg.count_where(patients_gnomad.info.category == 'mis'),
                        num_PTV = hl.agg.count_where(patients_gnomad.info.category == 'ptv'))))
# Export the dictionary in a table
with open('variant_number.tsv', 'w') as out:
    print('Writing Variant number data table')
    out.write('Chromosome\tGene_ID\tGene_symbol\tVariant_number\tSynonymous_variants\tMissense_variants\tPTV\n')
    out.writelines('%s\n' % '\t'.join(map(str, [
            key.chrom,
            key.ensg,
            key.genesymbol,
            value.total,
            value.num_syn,
            value.num_mis,
            value.num_PTV])) for key, value in var_nbr.items())

# CHANGED: one grouping by gene for all six gene x sample count tables (instead of six separate
# group_rows_by, each with its own shuffle). The row fields n_syn/n_mis/n_ptv record whether a
# gene has any variant of that category, so each exported table keeps the same gene list as before.
cat = patients_gnomad.info.category
gt = patients_gnomad.GT
gene_counts = (patients_gnomad
    .group_rows_by(ensg = patients_gnomad.info.ensg)
    .aggregate_rows(
        n_syn = hl.agg.count_where(cat == 'syn'),
        n_mis = hl.agg.count_where(cat == 'mis'),
        n_ptv = hl.agg.count_where(cat == 'ptv'))
    .aggregate_entries(
        Hetero_syn_var = hl.agg.count_where((cat == 'syn') & gt.is_het()),
        Homo_syn_var = hl.agg.count_where((cat == 'syn') & gt.is_hom_var()),
        Hetero_mis_var = hl.agg.count_where((cat == 'mis') & gt.is_het()),
        Homo_mis_var = hl.agg.count_where((cat == 'mis') & gt.is_hom_var()),
        Hetero_ptv_var = hl.agg.count_where((cat == 'ptv') & gt.is_het()),
        Homo_ptv_var = hl.agg.count_where((cat == 'ptv') & gt.is_hom_var()))
    .result())
gene_counts = gene_counts.checkpoint(os.path.join(args.tmp_hail, 'gene_sample_counts.mt'), overwrite=True)
samples = gene_counts.s.collect()

# Function to export one gene x sample table (one Hail action per table instead of three)
def tableExport(field, n_field):
    mt = gene_counts.filter_rows(gene_counts[n_field] > 0)
    t = mt.localize_entries('entry_structs', 'columns')
    t = t.select(entries = t.entry_structs.map(lambda entry: entry[field]))
    rows = t.collect()
    df = pd.DataFrame(data=[r.entries for r in rows], index=[r.ensg for r in rows], columns=samples)
    df.to_csv(field + '.tsv', sep='\t', header=True, index=True)
# Export the tables
tableExport('Hetero_syn_var', 'n_syn')
tableExport('Homo_syn_var', 'n_syn')
tableExport('Hetero_mis_var', 'n_mis')
tableExport('Homo_mis_var', 'n_mis')
tableExport('Hetero_ptv_var', 'n_ptv')
tableExport('Homo_ptv_var', 'n_ptv')

# Create a dictionary with counts for each sample the number of synonymous/missense/PTV hetero/homozygote variants
# CHANGED: count categories from info.category instead of exact conseq strings
samp_var_nbr = patients_gnomad.aggregate_entries(
    hl.agg.group_by(hl.struct(samples = patients_gnomad.s),
    hl.struct(
        syn_hom = hl.agg.count_where((cat == 'syn') & gt.is_hom_var()),
        syn_het = hl.agg.count_where((cat == 'syn') & gt.is_het()),
        mis_hom = hl.agg.count_where((cat == 'mis') & gt.is_hom_var()),
        mis_het = hl.agg.count_where((cat == 'mis') & gt.is_het()),
        ptv_hom = hl.agg.count_where((cat == 'ptv') & gt.is_hom_var()),
        ptv_het = hl.agg.count_where((cat == 'ptv') & gt.is_het()))))
# Export the dictionary in a table
with open('variant_per_individual.tsv', 'w') as out:
    print('Writing Variant number per sample data table')
    out.write('\tsyn_homo\tsyn_hetero\tmis_homo\tmis_hetero\tptv_homo\tptv_hetero\n')
    out.writelines('%s\n' % '\t'.join(map(str, [
            key.samples,
            value.syn_hom,
            value.syn_het,
            value.mis_hom,
            value.mis_het,
            value.ptv_hom,
            value.ptv_het])) for key, value in samp_var_nbr.items())