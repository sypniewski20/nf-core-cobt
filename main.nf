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
include { COBT_ANALYSIS }   from './subworkflows/local/cobt_analysis'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

def requireParam(String name) {
    def val = params[name]
    if (val == null || val.toString().trim().isEmpty()) {
        error "Missing required parameter '--${name}'. Please specify it via CLI or nextflow.config."
    }
    return val
}

workflow {

    if (!(params.assembly in ['hg38', 'hg19'])) {
        error "Invalid --assembly '${params.assembly}'. Expected 'hg38' or 'hg19'."
    }

    ch_vcf = Channel.of(
        tuple(
            file(params.vcf),
            file("${params.vcf}.tbi")
        )
    )
    ch_cov_samples     = Channel.fromPath(requireParam('cov_samples'), checkIfExists: true)
    ch_gnomad_table    = Channel.fromPath(requireParam('gnomad_table'), checkIfExists: true)
    ch_gnomad_hail     = Channel.fromPath(requireParam('gnomad_hail'), checkIfExists: true)
    ch_appris          = Channel.fromPath(requireParam('appris'), checkIfExists: true)
    ch_gencode         = Channel.fromPath(requireParam('gencode'), checkIfExists: true)
    ch_blacklist_bed   = Channel.fromPath(requireParam('blacklist_bed'), checkIfExists: true)
    ch_blacklist_table = Channel.fromPath(requireParam('blacklist_table'), checkIfExists: true)
    ch_vep_cache_dir   = Channel.fromPath(requireParam('vep_cache_dir'), type: 'dir', checkIfExists: true)
    ch_assembly        = Channel.value(params.assembly)

    PREPARE_REGIONS(
        ch_vcf,
        ch_cov_samples,
        ch_gnomad_table,
        ch_appris,
        ch_gencode,
        ch_blacklist_bed,
        ch_assembly
    )

    ANNOTATE_VCF(
        ch_vcf,
        ch_vep_cache_dir,
        ch_assembly,
        PREPARE_REGIONS.out.transcripts
    )

    COBT_ANALYSIS(
        ANNOTATE_VCF.out.vcf,
        PREPARE_REGIONS.out.regions,
        ch_gnomad_hail,
        PREPARE_REGIONS.out.transcripts,
        ch_blacklist_table,
        ch_assembly
    )
}