include { GNOMAD_COUNT_PROBA } from '../../modules/local/cobt/gnomad_count_proba.nf'
include { COUNT_PER_GENE } from '../../modules/local/cobt/per_gene.nf'
include { FILTER_TABLES } from '../../modules/local/cobt/filter_tables.nf'
include { HGNC_WEB_SCRAPING } from '../../modules/local/cobt/hgnc_scraping.nf'
include { RUN_COBT } from '../../modules/local/cobt/run_cobt.nf'

workflow COBT_ANALYSIS {
    take:
    ch_vcf             // channel: path(vcf)
    ch_regions         // channel: path(bed)
    ch_gnomad_hail     // channel: path(gnomad_hail)
    ch_transcripts     // channel: path(transcript_list)
    ch_blacklist       // channel: path(blacklist_table)
    val_assembly       // val: assembly (e.g., hg19 or hg38)

    main:
    
    def biomart_path = val_assembly == 'hg38'
            ? params.biomart_hg38
            : params.biomart_hg19


    GNOMAD_COUNT_PROBA(
        val_assembly,
        ch_regions,
        ch_gnomad_hail
    )

    // COUNT_PER_GENE(
    //     val_assembly,
    //     ch_regions
    // )

    FILTER_TABLES(
        GNOMAD_COUNT_PROBA.out,
        val_assembly,
        ch_transcripts,
        ch_vcf,
        ch_gnomad_hail,
        ch_regions
    )

    HGNC_WEB_SCRAPING()

    RUN_COBT(
        val_assembly,
        ch_blacklist,
        HGNC_WEB_SCRAPING.out,
        GNOMAD_COUNT_PROBA.out,
        FILTER_TABLES.out.variant_number,
        FILTER_TABLES.out.homo_syn,
        FILTER_TABLES.out.hetero_syn,
        FILTER_TABLES.out.homo_mis,
        FILTER_TABLES.out.hetero_mis,
        FILTER_TABLES.out.homo_ptv,
        FILTER_TABLES.out.hetero_ptv,
        biomart_path
    )

    emit:
    hail_matrix   = FILTER_TABLES.out.hail_matrix
    syn_hits      = RUN_COBT.out.syn_hits
    mis_hits      = RUN_COBT.out.mis_hits
    ptv_hits      = RUN_COBT.out.ptv_hits
    alt_hits      = RUN_COBT.out.alt_hits
    hist_pdf      = RUN_COBT.out.hist_pdf
}