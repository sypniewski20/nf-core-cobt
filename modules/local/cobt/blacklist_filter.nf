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
        subtractBed -a ${coverage_dedup} -b ${blacklist} | cut -f1,2,3 | sed 's/chr//' > gnomad_patients_all_chr.tmp.bed
        mv gnomad_patients_all_chr.tmp.bed gnomad_patients_all_chr.bed
        """

    stub:
        """
        printf "1\\t925921\\t926013\\n" > gnomad_patients_all_chr.bed
        """
}