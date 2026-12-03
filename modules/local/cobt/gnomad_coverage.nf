process FILTER_COVERAGE_GNOMAD {
    label 'cobt'
    label 'xlarge'

    input:
        path(gnomad)
        path(cov_samples)
        val(assembly)

    output:
        path("filtered_gnomad_coverage.tsv")

    script:
        def mem_gb = (task.memory.toGiga() * 0.85) as int

        """
        mkdir -p tmp

        Filter_gnomAD_coverage_file.py \\
            -d "${mem_gb}g" \\
            -e "${mem_gb}g" \\
            -c ${task.cpus} \\
            -t tmp \\
            -a ${assembly} \\
            --gnomad_cov_file ${gnomad} \\
            --output_file filtered_gnomad_coverage.tsv
        """

    stub:
        """
        printf "chrom\\tstart\\tend\\tmean_cov\\nchr1\\t900\\t1100\\t35\\n" > filtered_gnomad_coverage.tsv
        """
}