include { MOSDEPTH_COVERAGE; COVERAGE_10X } from '../../modules/local/cobt/coverage_check'
include { FILTER_COVERAGE_PATIENTS } from '../../modules/local/cobt/filter_coverage_patients'
include { FILTER_COVERAGE_GNOMAD }   from '../../modules/local/cobt/gnomad_coverage'
include {
    INTERSECT_COVERAGE;
    INTERSECT_APPRIS;
    INTERSECT_BLACKLIST
} from '../../modules/local/cobt/intersect'
include { REFORMAT_GNOMAD_COVERAGE } from '../../modules/local/cobt/reformat'
include { APPRIS_PRINCIPAL }         from '../../modules/local/cobt/appris_principal'
include { PRINCIPAL_RESTRICTION }      from '../../modules/local/cobt/restriction'

workflow PREPARE_REGIONS {

    take:
    ch_vcf          // channel: [ path(vcf) ]
    ch_gnomad       // channel: [ path(gnomad) ]
    ch_appris       // channel: [ path(appris) ]
    ch_gencode      // channel: [ path(gencode_gtf) ]
    ch_blacklist    // channel: [ path(blacklist) ]
    ch_assembly     // val: assembly string (e.g. 'hg38' or 'hg19')

    main:

    if (params.coverage) {
        // Skip MOSDEPTH_COVERAGE and COVERAGE_10X entirely
        ch_cov_samples = channel.value(file(params.coverage, checkIfExists: true))
    }
    else if (params.bams) {
        ch_bam = channel
            .fromPath(params.bams)
            .splitCsv(header: true)
            .map { row -> tuple(row.sample, file(row.bam), file(row.bai)) }

        MOSDEPTH_COVERAGE(ch_bam, file(params.bed_intervals))
        ch_cov_samples = COVERAGE_10X(MOSDEPTH_COVERAGE.out.collect())
    }
    else {
        error "Provide either --bams <samplesheet.csv> or --coverage <coverage_10x_output>"
    }

    FILTER_COVERAGE_PATIENTS(
        ch_vcf,
        ch_cov_samples
    )

    FILTER_COVERAGE_GNOMAD(
        ch_gnomad,
        ch_cov_samples,
        ch_assembly
    )

    INTERSECT_COVERAGE(
        FILTER_COVERAGE_GNOMAD.out,
        FILTER_COVERAGE_PATIENTS.out
    )

    REFORMAT_GNOMAD_COVERAGE(
        INTERSECT_COVERAGE.out
    )

    APPRIS_PRINCIPAL(
        ch_appris
    )

    PRINCIPAL_RESTRICTION(
        APPRIS_PRINCIPAL.out,
        ch_gencode
    )

    INTERSECT_APPRIS(
        REFORMAT_GNOMAD_COVERAGE.out,
        PRINCIPAL_RESTRICTION.out
    )

    INTERSECT_BLACKLIST(
        INTERSECT_APPRIS.out,
        ch_blacklist
    )

    emit:
    regions     = INTERSECT_BLACKLIST.out
    transcripts = PRINCIPAL_RESTRICTION.out
}