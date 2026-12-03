process APPRIS_PRINCIPAL {
    label 'cobt'
    label 'tiny'

    input:
        path(appris)

    output:
        path("appris_principal.txt")

    script:
        """
        grep 'PRINCIPAL' ${appris} > appris_principal.txt
        """

    stub:
        """
        printf "CLCNKA\\tENSG00000186510\\tENST00000331433\\tCCDS167.1\\tPRINCIPAL:4\\tMANE_Select\\n" > appris_principal.txt
        """
}