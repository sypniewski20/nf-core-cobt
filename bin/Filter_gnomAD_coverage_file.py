#!/usr/bin/env python3
# Only keep regions covered in at least a coverage of 10X in gnomAD.
#
# Consecutive covered positions are merged into intervals inside Hail/Spark,
# so the per-base table is never collected into the Python process
# (to_pandas() on the full table hits the ~2 GB JVM -> Python response limit).

import argparse, os, sys
import hail as hl

descr = "Filter_gnomAD_coverage_file.py \n"
descr += "usage: python src/Filter_gnomAD_coverage_file.py -d 100g -e 64g -c 50 -t /data-tmp/antoine_data/hailTMP -a hg19"
parser = argparse.ArgumentParser(description=descr)
parser.add_argument('-d', '--driver_memory', required=True, help='memory for Spark driver (e.g. 100g)')
parser.add_argument('-e', '--executor_memory', required=False, default="64g", help='memory for Spark executors (e.g. 64g)')
parser.add_argument('-c', '--cores', required=True, help='number of cores to use (e.g. 12)')
parser.add_argument('-t', '--tmp_hail', required=True, help='path to your hail temporary folder')
parser.add_argument('-a', '--assembly', required=True, choices=['hg19', 'hg38'], help='Genome assembly: hg19 or hg38')
parser.add_argument('--gnomad_cov_file', help='Path to the gnomAD coverage file', default='gnomad.exomes.v4.0.coverage.summary.tsv.bgz')
parser.add_argument('--output_file', help='Path to the output file', default='filtered_gnomad_coverage.tsv')

args = parser.parse_args()

hl.init(
    master=f"local[{args.cores}]",
    spark_conf={
        "spark.local.dir": args.tmp_hail,
        "spark.driver.extraJavaOptions": f"-Djava.io.tmpdir={args.tmp_hail}",
        "spark.driver.memory": args.driver_memory,
        "spark.executor.memory": args.executor_memory
    }
)

gnomad_file = args.gnomad_cov_file
if not os.path.exists(gnomad_file):
    sys.exit(f"Error: File '{gnomad_file}' does not exist.")

# Only the two columns we need; over_10 is parsed as a float directly
gnomad = hl.import_table(gnomad_file, types={'over_10': hl.tfloat64})
gnomad = gnomad.select('locus', 'over_10')

# >= 90% of samples at 10X, autosomes only
gnomad = gnomad.filter(
    (gnomad.over_10 >= 0.9) &
    ~(
        gnomad.locus.startswith('chrX') |
        gnomad.locus.startswith('chrY') |
        gnomad.locus.startswith('chrM')
    )
)

gnomad = gnomad.select(
    chrom=hl.int(gnomad.locus.split(':')[0].replace('chr', '')),
    pos=hl.int(gnomad.locus.split(':')[1]),
)

# Merge consecutive positions into intervals ("gaps and islands").
# The coverage file is sorted by locus, so after filtering, the row number
# (idx) goes up by 1 for every kept row. Within a run of consecutive positions
# pos - idx is constant; every gap in coverage changes it.
# Grouping on (chrom, pos - idx) therefore gives one group per interval.
gnomad = gnomad.add_index('idx')
gnomad = gnomad.annotate(run=hl.int64(gnomad.pos) - gnomad.idx)

pseudoBed = gnomad.group_by(gnomad.chrom, gnomad.run).aggregate(
    start=hl.agg.min(gnomad.pos),
    end=hl.agg.max(gnomad.pos),
)

pseudoBed = pseudoBed.key_by().select('chrom', 'start', 'end')
pseudoBed = pseudoBed.order_by('chrom', 'start')

# Written by Hail as a single tab-separated file with a header
pseudoBed.export(args.output_file)