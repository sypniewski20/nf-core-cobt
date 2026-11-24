process BLACKLIST_FILTER {
    label 'cobt'
    label 'small'

    input:
        path(coverage_dedup)
        path(blacklist)

    output:
        path("gnomad_patients_all_chr.bed")

    script:
    
        """

        subtractBed -a ${coverage_dedup} -b ${blacklist} | cut -f1,2,3 | sed 's/chr//') > gnomad_patients_all_chr.bed
        awk '{print \$1"\t"\$2"\t"\$3"\t"\$4":"\$5":"\$6":"\$7"-"\$8":"\$9}' gnomad_patients_all_chr.bed > gnomad_patients_all_chr.bed

        """
}