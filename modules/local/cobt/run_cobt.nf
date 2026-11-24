process RUN_COBT {
    label 'renv'
    label 'medium'

    input:
        val(assembly)
        path(blacklist_table)
        path(hgnc)
        path(gnomad_count)
        path(table_exclusion)

    output:
        path("synonymous_hits.tsv")
        path("missense_hits.tsv")
        path("ptv_hits.tsv")
        path("protein_altering_hits.tsv")

    script:

        def biomart = assembly == "hg38" ? "${projectDir}/data/proteincodinggene_db_biomart_hg38_grch38.tsv" : "${projectDir}/data/proteincodinggene_db_biomart_hg19_grch37.tsv"
        """

        Rscript case_only_burden_test.R -a ${assembly} \
                                        -b ${blacklist_table} \
                                        --hgnc ${hgnc} \
                                        --gnomad_count ${gnomad_count} \
                                        --biomart ${biomart}
        
        """
}