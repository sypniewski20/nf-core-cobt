process RUN_COBT {
    publishDir "${params.outdir}/cobt_results", mode: 'copy', overwrite: true

    label 'renv'
    label 'medium'

    input:
        val(assembly)
        path(blacklist_table)
        path(hgnc)
        path(gnomad_count)
        path(variant_number)
        path(homo_syn)
        path(hetero_syn)
        path(homo_mis)
        path(hetero_mis)
        path(homo_ptv)
        path(hetero_ptv)
        path(biomart)

    output:
        path("synonymous_hits.tsv"),                emit: syn_hits
        path("missense_hits.tsv"),                  emit: mis_hits
        path("ptv_hits.tsv"),                       emit: ptv_hits
        path("protein_altering_hits.tsv"),          emit: alt_hits
        path("Histograms_case_only_burden_test.pdf"), emit: hist_pdf
        path("mut_tables/*_table.txt"),             emit: mut_tables

    script:
        def biomart_path = biomart ?: (
            assembly == 'hg38' ?
                'https://github.com/RausellLab/COBT/raw/refs/heads/main/data/proteincodinggene_db_biomart_hg38_grch38.tsv' :
            assembly == 'hg19' ?
                'https://github.com/RausellLab/COBT/raw/refs/heads/main/data/proteincodinggene_db_biomart_hg19_grch37.tsv' :
                biomart
        )

        def blacklist_path = blacklist_table ?: 'https://github.com/RausellLab/COBT/raw/refs/heads/main/data/Table_S7_gene_exclusion_list_final.txt'
        """
        case_only_burden_test.R \
            --assembly ${assembly} \
            --blacklist ${blacklist_path} \
            --hgnc ${hgnc} \
            --gnomad ${gnomad_count} \
            --biomart ${biomart_path} \
            --variant-number ${variant_number} \
            --homo-syn ${homo_syn} \
            --hetero-syn ${hetero_syn} \
            --homo-mis ${homo_mis} \
            --hetero-mis ${hetero_mis} \
            --homo-ptv ${homo_ptv} \
            --hetero-ptv ${hetero_ptv} \
            --mut-table-prefix "mut_tables/" \
            --hist-pdf "Histograms_case_only_burden_test.pdf" \
            --manhattan-pdf "Manhattan_plots_whole_cohort.pdf" \
            --syn-hits "synonymous_hits.tsv" \
            --mis-hits "missense_hits.tsv" \
            --ptv-hits "ptv_hits.tsv" \
            --alt-hits "protein_altering_hits.tsv"
        """ 
}