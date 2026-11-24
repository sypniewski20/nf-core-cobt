process FILTER_TABLES {
    label 'cobt'
    label 'xlarge'

    input:
        path(count_table)
        val(assembly)
        path(transcript_list)
        path(vcf)
        path(gnomad_hail)
        path(bed)
    output:
        path("hail_matrix_patients.mt")
        path("variant_number.tsv")
        path("variant_per_individual.tsv")

    script:
    
        """

        # Create a list of the transcripts to keep
        cut -f2 ${count_table} | sort | uniq -c | grep -v "transcript" > transcript_list.tsv
        # Keep only one APPRIS PRINCIPAL transcript per variant, filter by allele frequencies of the cohort and gnomAD and export all needed tables

        mkdir -p tmp

        python filtering_export_analysis_tables.py -c $cores \
                                                   -d $driver_memory \
                                                   -e $executor_memory \
                                                   -t tmp \
                                                   -a ${assembly} \
                                                   -ts ${transcript_list} \
                                                   --vcf ${vcf} \
                                                   -gh ${gnomad_hail} \
                                                   -b ${bed}


        """
}