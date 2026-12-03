process PRINCIPAL_RESTRICTION {
    label 'cobt'
    label 'tiny'

    input:
        path(appris_principal)
        path(gencode_gtf)

    output:
        path("gencode.CDS.appris.sort.tsv")

    script:

        """

        restriction.py ${appris_principal} ${gencode_gtf} gencode.CDS.appris.tsv one
        sort -V -k 1 -k 2 gencode.CDS.appris.tsv > gencode.CDS.appris.sort.tsv


        """
    stub:
        """
        printf "1\\t65565\\t65573\\tENST00000641515:2\\tENSG00000186092:OR4F5\\t+\\n" > gencode.CDS.appris.sort.tsv
        """
}