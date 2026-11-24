process GNOMAD_COUNT_PROBA {
    label 'cobt'
    label 'xlarge'

    input:
        val(assembly)
        path(bed)
        path(gnomad_hail)

    output:
        path("gnomad_all_chr_predicted.tsv")

    script:
    
        """

        python gnomAD_count_proba.py -c $cores \
                                         -d $driver_memory \
                                         -e $executor_memory \
                                         -t "$tmp_hail" \
                                         -a $assembly \
                                         -i ${bed} \
                                         -gh ${gnomad_hail} \
                                         -o gnomad_all_chr_predicted.tsv

        """
}