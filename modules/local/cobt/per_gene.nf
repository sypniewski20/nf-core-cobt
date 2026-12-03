process COUNT_PER_GENE {
    label 'cobt'
    label 'xlarge'

    input:
        val(assembly)
        path(bed)

    output:
        path("gnomAD_count_table.tsv")

    script:
        def mem_gb = Math.max(1, (task.memory.toGiga() * 0.85) as int)

        """
        mkdir -p tmp_hail

        gnomAD_count_proba.py -c ${task.cpus} \\
                                     -d "${mem_gb}g" \\
                                     -e "${mem_gb}g" \\
                                     -t "tmp_hail" \\
                                     -a ${assembly} \\
                                     -i ${bed} \\
                                     -o gnomAD_count_table.tsv
        """

    stub:
        """
        printf "gene\\tcount\\nTESTGENE\\t10\\n" > gnomAD_count_table.tsv
        """
}