process COUNT_PER_GENE {
    label 'cobt'
    label 'xlarge'

    input:
        path(bed)

    output:
        path("gnomAD_count_table.tsv")

    script:
    
        """

        gnomAD_count_proba.py -c ${task.cpus} \
                                         -d $driver_memory \
                                         -e $executor_memory \
                                         -t "$tmp_hail" \
                                         -a $assembly \
                                         -i ${bed} \
                                         -o gnomAD_count_table.tsv

        """
}