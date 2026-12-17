#!/usr/bin/env python3

import hail as hl
import argparse
import os
import sys

descr = """
Compute synonymous, missense and PTV counts in gnomAD
for predefined genomic regions and transcripts.
"""

parser = argparse.ArgumentParser(description=descr)

parser.add_argument('-d', '--driver_memory', required=True)
parser.add_argument('-e', '--executor_memory', default="64g")
parser.add_argument('-c', '--cores', required=True)
parser.add_argument('-t', '--tmp_hail', required=True)
parser.add_argument('-i', '--subRegionF', required=True)
parser.add_argument('-o', '--output', required=True)
parser.add_argument(
    '-gh', '--gnomad_hail',
    default="gnomad.exomes.r2.1.1.sites.ht"
)
parser.add_argument(
    '-a', '--assembly',
    required=True,
    choices=['hg19', 'hg38']
)

args = parser.parse_args()

if not os.path.exists(args.gnomad_hail):
    sys.exit(f"ERROR: gnomAD table not found: {args.gnomad_hail}")

if not os.path.exists(args.subRegionF):
    sys.exit(f"ERROR: BED file not found: {args.subRegionF}")

os.makedirs(args.tmp_hail, exist_ok=True)

refgen = {
    'hg19': 'GRCh37',
    'hg38': 'GRCh38'
}

# ---------------------------------------------------------
# Initialize Hail
# ---------------------------------------------------------

hl.init(
    master=f"local[{args.cores}]",
    tmp_dir=args.tmp_hail,
    spark_conf={
        "spark.local.dir": args.tmp_hail,
        "spark.driver.memory": args.driver_memory,
        "spark.executor.memory": args.executor_memory,
        "spark.driver.extraJavaOptions":
            f"-Djava.io.tmpdir={args.tmp_hail}"
    }
)

# ---------------------------------------------------------
# Load gnomAD
# ---------------------------------------------------------

print("Reading gnomAD...")

gnomad = hl.read_table(args.gnomad_hail).select(
    'vep',
    'freq'
)

gnomad = gnomad.key_by('locus')

if args.assembly == 'hg19':
    freq_key = 'gnomad'
elif args.assembly == 'hg38':
    freq_key = 'adj'
else:
    raise ValueError(f"Unsupported assembly: {args.assembly}")

gnomad_index = hl.eval(
    gnomad.freq_index_dict[freq_key]
)

max_AN = (
    hl.eval(gnomad.freq_meta_sample_count[gnomad_index]) * 2
)

print("Maximum allele number:", max_AN)

# Filter poorly sequenced variants before matching regions.

gnomad = gnomad.filter(
    (gnomad.freq.AC[gnomad_index] > 0) &
    (gnomad.freq.AN[gnomad_index] > (0.8 * max_AN))
)

# ---------------------------------------------------------
# Load BED regions
# ---------------------------------------------------------

print("Reading genomic regions...")

reg = hl.import_table(
    args.subRegionF,
    no_header=True,
    impute=False
)

reg = reg.annotate(
    transcript=reg.f3.split(':')[0],
    exon=hl.int(reg.f3.split(':')[1]),
    subRegionID=reg.f5,
    subRegionReg=reg.f5 + '|' + reg.f6 + '|' + reg.f7,
    regionLength=hl.int(reg.f2) - hl.int(reg.f1),
    geneID=reg.f8.split(':')[0],
    geneSymb=reg.f8.split(':')[1]
)

# Unique identifier for each input BED row.

reg = reg.add_index('region_id')

# BED is 0-based and end-exclusive.
# Convert to Hail's 1-based coordinates:
#
# BED [100, 200)
# becomes Hail [101, 201)

reg = reg.annotate(
    chrom=reg.f0,
    start=hl.int(reg.f1) + 1,
    end=hl.int(reg.f2) + 1
)

reg = reg.annotate(
    interval=hl.interval(
        hl.locus(
            reg.chrom,
            reg.start,
            reference_genome=refgen[args.assembly]
        ),
        hl.locus(
            reg.chrom,
            reg.end,
            reference_genome=refgen[args.assembly]
        ),
        includes_start=True,
        includes_end=False
    )
)

# Keep interval as a key for interval indexing.
# All original region annotations remain available.

reg = reg.annotate(region_interval=reg.interval)
reg_by_interval = reg.key_by('interval')

print("Number of input regions:", reg.count())

# ---------------------------------------------------------
# Match gnomAD variants to genomic intervals
# ---------------------------------------------------------

print("Matching gnomAD variants to intervals...")

gnomad = gnomad.annotate(
    matching_regions=reg_by_interval.index(
        gnomad.locus,
        all_matches=True
    )
)

# One row per variant-region match.
# Overlapping regions are preserved.

gnomad = gnomad.explode('matching_regions')

# Transfer region annotations to the matched variant.

gnomad = gnomad.annotate(
    region_id=gnomad.matching_regions.region_id,
    transcript=gnomad.matching_regions.transcript,
    exon=gnomad.matching_regions.exon,
    interval=gnomad.matching_regions.region_interval,
    subRegionID=gnomad.matching_regions.subRegionID,
    subRegionReg=gnomad.matching_regions.subRegionReg,
    regionLength=gnomad.matching_regions.regionLength,
    geneID=gnomad.matching_regions.geneID,
    geneSymb=gnomad.matching_regions.geneSymb
)

# ---------------------------------------------------------
# Extract transcript-specific VEP consequences
# ---------------------------------------------------------

print("Extracting transcript consequences...")

tc = gnomad.vep.transcript_consequences.filter(
    lambda x: x.transcript_id == gnomad.transcript
)

# Handle missing transcript matches and empty arrays.

terms = hl.or_missing(
    hl.len(tc) > 0,
    tc[0].consequence_terms
)

gnomad = gnomad.annotate(
    consequence_terms=terms
)

# ---------------------------------------------------------
# Define variant classes
# ---------------------------------------------------------

ptv_terms = hl.literal([
    "stop_gained",
    "splice_acceptor_variant",
    "splice_donor_variant",
    "frameshift_variant"
])

has_terms = hl.is_defined(gnomad.consequence_terms)

is_syn = hl.or_else(
    has_terms & hl.any(
        lambda x: x == "synonymous_variant",
        gnomad.consequence_terms
    ),
    False
)

is_mis = hl.or_else(
    has_terms & hl.any(
        lambda x: x == "missense_variant",
        gnomad.consequence_terms
    ),
    False
)

is_ptv = hl.or_else(
    has_terms & hl.any(
        lambda x: ptv_terms.contains(x),
        gnomad.consequence_terms
    ),
    False
)

gnomad = gnomad.annotate(
    is_syn=is_syn,
    is_mis=is_mis,
    is_ptv=is_ptv
)

# ---------------------------------------------------------
# Aggregate counts by original BED region
# ---------------------------------------------------------

print("Aggregating variant counts...")

counts = gnomad.group_by(
    region_id=gnomad.region_id
).aggregate(
    n_syn=hl.agg.count_where(gnomad.is_syn),
    n_mis=hl.agg.count_where(gnomad.is_mis),
    n_ptv=hl.agg.count_where(gnomad.is_ptv)
)

# ---------------------------------------------------------
# Join counts back to ALL input regions
# ---------------------------------------------------------

print("Joining counts to original regions...")

reg = reg.annotate(
    counts=counts[reg.region_id]
)

reg = reg.annotate(
    n_syn=hl.or_else(reg.counts.n_syn, 0),
    n_mis=hl.or_else(reg.counts.n_mis, 0),
    n_ptv=hl.or_else(reg.counts.n_ptv, 0)
)

reg = reg.drop('counts')

# ---------------------------------------------------------
# Aggregate BED rows belonging to the same subregion
# ---------------------------------------------------------

print("Aggregating subregions...")

out_ht = reg.group_by(
    transcript=reg.transcript,
    subRegionReg=reg.subRegionReg,
    geneID=reg.geneID,
    geneSymb=reg.geneSymb
).aggregate(
    mapped_regions=hl.delimit(
        hl.sorted(hl.agg.collect(hl.str(reg.interval))),
        '|'
    ),
    mapped_exons=hl.delimit(
        hl.sorted(hl.agg.collect(hl.str(reg.exon))),
        '|'
    ),
    regionLength=hl.agg.sum(
        hl.int64(reg.regionLength)
    ),
    n_syn=hl.agg.sum(reg.n_syn),
    n_mis=hl.agg.sum(reg.n_mis),
    n_ptv=hl.agg.sum(reg.n_ptv)
)

# Extract original region ID and coordinates.

parts = out_ht.subRegionReg.split('\\|')

out_ht = out_ht.annotate(
    RegionID=parts[0],
    InputOrgRegions=parts[1] + '-' + parts[2]
)

# ---------------------------------------------------------
# Export
# ---------------------------------------------------------

print("Exporting results...")

out_ht = out_ht.key_by()

out_ht = out_ht.select(
    transcript=out_ht.transcript,
    geneID=out_ht.geneID,
    geneSymbol=out_ht.geneSymb,
    RegionID=out_ht.RegionID,
    InputOrgRegions=out_ht.InputOrgRegions,
    MappedGencodeGenomicRegions=out_ht.mapped_regions,
    Region_Length=out_ht.regionLength,
    Region_MappedExons=out_ht.mapped_exons,
    Region_syn_obs=out_ht.n_syn,
    Region_mis_obs=out_ht.n_mis,
    Region_ptv_obs=out_ht.n_ptv
)

out_ht.export(args.output)

print("Finished successfully!")
print("Output:", args.output)

hl.stop()