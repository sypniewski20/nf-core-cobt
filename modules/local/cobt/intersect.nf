process INTERSECT_COVERAGE {
    label 'cobt'
    label 'small'

    input:
        path(gnomad)
        path(patients_coverage)

    output:
        path("gnomAD_patients_1_based.tsv")

    script:
        """
        intersectBed -a ${gnomad} \\
                     -b ${patients_coverage} > gnomAD_patients_1_based.tsv
        """

    stub:
        """
        printf "chr1\\t901\\t1100\\n" > gnomAD_patients_1_based.tsv
        """
}

process INTERSECT_APPRIS {
    label 'cobt'
    label 'small'

    input:
        path(gnomad)
        path(appris)

    output:
        path("filtered_coverage_gnomad_patients_0_based_gencode_unduplicated.bed")

    script:
        """
        # Intersect gnomAD well-covered regions with patients well-covered regions
        intersectBed -a ${gnomad} \\
                     -b ${appris} -wb | \\
                     awk '{print \$1"\\t"\$2"\\t"\$3"\\t"\$11"\\t"\$13"\\t"\$4"\\t"\$6"\\t"\$7"\\t"\$12}' | \\
                     sort -V -k 1 -k 2 > filtered_coverage_gnomad_patients_1_based_gencode.tsv

        # Create a 0-based bedfile with the same regions
        awk -v n=1 '{print \$1, \$2-n, \$3, \$4, \$5, \$6, \$7, \$8, \$9}' OFS='\\t' filtered_coverage_gnomad_patients_1_based_gencode.tsv > filtered_coverage_gnomad_patients_0_based_gencode.bed

        awk '!a[\$1\$2\$3]++' filtered_coverage_gnomad_patients_0_based_gencode.bed > filtered_coverage_gnomad_patients_0_based_gencode_unduplicated.bed
        """

    stub:
        """
        printf "1\\t900\\t1100\\tTESTGENE\\tENST00000123456\\t35\\t+\\tCDS\\tPRINCIPAL:1\\n" > filtered_coverage_gnomad_patients_0_based_gencode_unduplicated.bed
        """
}

process INTERSECT_BLACKLIST {
    label 'cobt'
    label 'small'

    input:
        path(bed)
        path(blacklist)

    output:
        path("gnomad_patients_all_chr.bed")

    script:
        """
        # Remove segmental duplications and create the bed file to extract regions from VCFs
        subtractBed -a ${bed} -b ${blacklist} | sed 's/chr//' > gnomad_patients_all_chr.bed

        """

    stub:
        """
        printf "1\\t900\\t1100\\n" > gnomad_patients_all_chr.bed
        """
}