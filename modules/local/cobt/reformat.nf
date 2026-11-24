process REFORMAT_GNOMAD_COVERAGE {
    label 'cobt'
    label 'medium'

    input:
        path(gnomad_patients)

    output:
        path("gnomAD_patients_1_based_reg_more_cols.tsv")

    script:

        """

        reformat.py ${gnomad_patients} gnomAD_patients_1_based_reg.tsv
        awk '{print \$0"\\t"\$2"\\t"\$3}' gnomAD_patients_1_based_reg.tsv > gnomAD_patients_1_based_reg_more_cols.tsv


        """
}
