process MOSDEPTH_COVERAGE {
    label 'mosdepth'
    label 'tiny'
    tag "${sample}"
    publishDir "${params.outdir}/mosdepth_coverage", mode: 'copy', overwrite: true

    input:
        tuple val(sample), path(bam), path(bai)
        path(bed)

    output:
        path("${sample}.thresholds.bed.gz")

    script:
        """

        mosdepth --by ${bed} \
                 --thresholds 1,10,20,30 ${sample} \
        ${bam}

        """
}

process COVERAGE_10X {
    label 'renv'
    label 'tiny'
    publishDir "${params.outdir}/mosdepth_coverage", mode: 'copy', overwrite: true

    input:
        path(mosdepth_coverage)

    output:
        path("coverage_check.txt")

    script:
        """

        ls *.thresholds.bed.gz > mosdepth_list.txt

        coverage_file.R \
            -i mosdepth_list.txt \
            -o coverage_check.txt
        """
}