#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    nf-core/cobt
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Nextflow implementation of Case-only Burden Test (COBT) by Antoine Favier
----------------------------------------------------------------------------------------
*/

nextflow.enable.dsl = 2

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { PREPARE_REGIONS } from './subworkflows/local/prepare_regions'
include { ANNOTATE_VCF }    from './subworkflows/local/annotate_vcf'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow {

    main:

    if (!(params.assembly in ['hg38', 'hg19'])) {
        error "Invalid --assembly '${params.assembly}'. Expected 'hg38' or 'hg19'."
    }

    ch_vcf           = Channel.fromPath(params.vcf, checkIfExists: true)
    ch_cov_samples   = Channel.fromPath(params.cov_samples, checkIfExists: true)
    ch_gnomad        = Channel.fromPath(params.gnomad, checkIfExists: true)
    ch_appris        = Channel.fromPath(params.appris, checkIfExists: true)
    ch_gencode       = Channel.fromPath(params.gencode, checkIfExists: true)
    ch_blacklist     = Channel.fromPath(params.blacklist, checkIfExists: true)
    ch_vep_cache_dir = Channel.fromPath(params.vep_cache_dir, type: 'dir', checkIfExists: true)
    ch_assembly      = Channel.value(params.assembly)

    PREPARE_REGIONS(
        ch_vcf,
        ch_cov_samples,
        ch_gnomad,
        ch_appris,
        ch_gencode,
        ch_blacklist,
        ch_assembly
    )

    ANNOTATE_VCF(
        ch_vcf,
        ch_vep_cache_dir,
        ch_assembly
    )

    emit:
    regions       = PREPARE_REGIONS.out.regions
    annotated_vcf = ANNOTATE_VCF.out.vcf
}