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
}