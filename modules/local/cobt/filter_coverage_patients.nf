process FILTER_COVERAGE_PATIENTS {
    label 'cobt'
    label 'tiny'

    input:
        tuple path(vcf), path(tbi)

        path(cov_samples)

    output:
        path("filtered_coverage_patients.tsv")

    script:
        """
        nbr_samples=\$( bcftools query -l ${vcf} | wc -l )

        echo "Filtering patient coverage (10X in at least 90% of patients)..."
        Filter_patients_coverage_file.py ${cov_samples} \${nbr_samples}
        """

    stub:
        """
        printf "chrom\\tstart\\tend\\n1\\t65564\\t65573\\n" > filtered_coverage_patients.tsv
        """
}