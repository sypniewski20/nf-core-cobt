process NORMALIZE_VCF {
    label 'cobt'
    label 'small'

    input:
        path(vcf)

    output:
        tuple path("patients_biallelic.vcf.gz"), path("patients_biallelic.vcf.gz.tbi")

    script:
    
        """

        bcftools norm -Oz -m -any ${vcf} -o patients_biallelic.vcf.gz
        tabix -p vcf patients_biallelic.vcf.gz

        """
}