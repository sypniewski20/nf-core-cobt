include { NORMALIZE_VCF } from '../../modules/local/cobt/norm_vcf'
include { VEP_ANNOTATE }    from '../../modules/local/cobt/vep'

workflow ANNOTATE_VCF {

    take:
    ch_vcf           // channel: [ path(vcf) ]
    ch_vep_cache_dir // channel: [ path(vep_cache_dir) ]
    ch_assembly      // val: assembly string ('hg38' or 'hg19')
    ch_appris        // channel: [ path(appris) ]

    main:

    NORMALIZE_VCF(
        ch_vcf
    )

    VEP_ANNOTATE(
        NORMALIZE_VCF.out,
        ch_vep_cache_dir,
        ch_assembly,
        ch_appris
    )

    emit:
    vcf = VEP_ANNOTATE.out.vep_appris
}