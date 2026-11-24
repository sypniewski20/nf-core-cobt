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
}