process FILTER_TABLES {
    label 'cobt'
    label 'xlarge'
    publishDir "${params.outdir}/filter_tables", mode: 'copy', overwrite: true

    input:
        path(count_table)
        val(assembly)
        path(transcript_list)
        tuple path(vcf), path(tbi)
        path(gnomad_hail)
        path(bed)

    output:
        path("hail_matrix_patients.mt"),  emit: hail_matrix
        path("variant_number.tsv"),         emit: variant_number
        path("variant_per_individual.tsv"), emit: variant_per_individual
        path("Hetero_syn_var.tsv"),         emit: hetero_syn
        path("Homo_syn_var.tsv"),           emit: homo_syn
        path("Hetero_mis_var.tsv"),         emit: hetero_mis
        path("Homo_mis_var.tsv"),           emit: homo_mis
        path("Hetero_ptv_var.tsv"),         emit: hetero_ptv
        path("Homo_ptv_var.tsv"),           emit: homo_ptv

    script:
        def mem_gb = Math.max(1, (task.memory.toGiga() * 0.85) as int)
        """

        # Create a list of the transcripts to keep
        cut -f2 ${count_table} | sort | uniq -c | grep -v "transcript" > transcript_list.tsv

        mkdir -p tmp

        for i in {1..22} X Y MT; do echo -e "chr\${i}\\t\${i}"; done > chr_map.txt

        bcftools +fill-tags ${vcf} -Ou -- -t AN,AC,AF | \
        bcftools annotate --rename-chrs chr_map.txt -Ou | \
        bcftools view -T ${bed} -Ou | \
        bcftools filter -i 'AF<=${params.af_threshold} & AC>0 & FORMAT/GQ > 20 & FORMAT/DP > 10' -Oz -o af_filtered_bed_${vcf}
        tabix -fp vcf af_filtered_bed_${vcf}

        filtering_export_analysis_tables.py -c ${task.cpus} \
                                            -d "${mem_gb}g" \
                                            -e "${mem_gb}g" \
                                            -t tmp \
                                            -a ${assembly} \
                                            -ts transcript_list.tsv \
                                            --vcf af_filtered_bed_${vcf} \
                                            -gh ${gnomad_hail} 
        """

    stub:
        """
        mkdir -p hail_matrix_patients.mt
        printf "stub\\n" > hail_matrix_patients.mt/_SUCCESS
        printf "Chromosome\\tGene_ID\\tGene_symbol\\tVariant_number\\tSynonymous_variants\\tMissense_variants\\tPTV\\n" > variant_number.tsv
        printf "\\tsyn_homo\\tsyn_hetero\\tmis_homo\\tmis_hetero\\tptv_homo\\tptv_hetero\\n" > variant_per_individual.tsv
        for tbl in Hetero_syn_var Homo_syn_var Hetero_mis_var Homo_mis_var Hetero_ptv_var Homo_ptv_var; do
            printf "\\tSAMPLE1\\nENSG00000000001\\t0\\n" > "\${tbl}.tsv"
        done
        """
}