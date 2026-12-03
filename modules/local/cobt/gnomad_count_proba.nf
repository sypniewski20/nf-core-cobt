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
        def mem_gb = Math.max(1, (task.memory.toGiga() * 0.85) as int)

        """
        mkdir -p tmp_hail

        awk 'BEGIN{FS=OFS="\t"} \$1 !~ /^chr/ {\$1="chr"\$1} {print}' ${bed} > chr_${bed}

        gnomAD_count_proba.py -c ${task.cpus} \\
                                     -d "${mem_gb}g" \\
                                     -e "${mem_gb}g" \\
                                     -t "tmp_hail" \\
                                     -a "${assembly}" \\
                                     -i chr_${bed} \\
                                     -gh ${gnomad_hail} \\
                                     -o gnomad_all_chr_predicted.tsv
        """

    stub:
        """
        printf "gene\\tpredicted_count\\nTESTGENE\\t12\\n" > gnomad_all_chr_predicted.tsv
        """
}