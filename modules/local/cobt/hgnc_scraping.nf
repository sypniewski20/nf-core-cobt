process HGNC_WEB_SCRAPING {
    label 'cobt'
    label 'xlarge'

    output:
        path("hgnc_protein_coding.txt")

    script:
        """
        # Download HGNC table and other info
        hgnc_web_scraping.py
        """

    stub:
        """
        printf "hgnc_id\\tsymbol\\tlocus_group\\nHGNC:5\\tA1BG\\tprotein-coding gene\\n" > hgnc_protein_coding.txt
        """
}