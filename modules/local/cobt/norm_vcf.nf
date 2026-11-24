process NORMALIZE_VCF {
    label 'cobt'
    label 'small'

    input:
        path(vcf)

    output:
        path("patients_biallelic.vcf.gz")

    script:
    
        """

        bcftools norm -Oz -m -any ${vcf} -o patients_biallelic.vcf.gz

        """
}