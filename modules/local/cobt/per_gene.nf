process COUNT_PER_GENE {
    label 'cobt'
    label 'tiny'

    input:
        path(count_proba)

    output:
        path("gnomAD_count_table.tsv")

    script:
        """

        per_gene_count_gnomAD.py 

        """

}