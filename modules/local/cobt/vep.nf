process VEP_ANNOTATE {
    label 'vep'
    label 'medium'

    input:
        path(vcf)
        path(vep_cache_dir)
        val(assembly)

    output:
        path("patients_annotated.vcf.gz")

    script:
        def ref = assembly == 'hg38' ? 'GRCh38' : 'GRCh37'
        """

        vep -i ${vcf} \
            -o patients_annotated.vcf.gz \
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

        """
}