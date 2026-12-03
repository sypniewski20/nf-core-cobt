process VEP_ANNOTATE {
    label 'vep'
    label 'medium'
    publishDir "${params.outdir}/vep", mode: 'copy', overwrite: true
    input:
        tuple path(vcf), path(tbi)
        path(vep_cache_dir)
        val(assembly)
        path(appris_list)
    output:
        tuple path("patients_annotated.vcf.gz"), path("patients_annotated.vcf.gz.tbi"), emit: vep_appris
        tuple path("patients_vep_full.vcf.gz"), path("patients_vep_full.vcf.gz.tbi"), emit: vep_full

    script:
        def ref = assembly == 'hg38' ? 'GRCh38' : 'GRCh37'
        """

        vep -i ${vcf} \
            -o patients_vep_full.vcf.gz \
            -e \
            --species homo_sapiens \
            -a ${ref} \
            --use_given_ref \
            --format vcf \
            --no_stats \
            --fork ${task.cpus} \
            --cache \
            --vcf \
            --dir_cache ${vep_cache_dir} \
            --offline \
            --compress_output bgzip

        tabix -p vcf patients_vep_full.vcf.gz

        awk -F'\t' '{split(\$4,a,":"); print a[1]}' "${appris_list}" | \
        sort -u > appris_transcripts.txt

        filter_vep \
            -i patients_vep_full.vcf.gz \
            --gz \
            --format vcf \
            --filter "Feature in appris_transcripts.txt" \
            --only_matched | bgzip -c > patients_annotated.vcf.gz

        tabix -p vcf patients_annotated.vcf.gz

        n_variants=\$(bgzip -dc patients_annotated.vcf.gz | awk '!/^#/ { n++ } END { print n+0 }')

        if [ "\$n_variants" -eq 0 ]; then
            echo "ERROR: no variants in VEP_ANNOTATE output." >&2
            echo "Check that ${vcf} has variants and that IDs in appris_transcripts.txt match the CSQ Feature field." >&2
            exit 42
        fi

        """
}