# nf-core/cobt

## Introduction

**nf-core/cobt** is a Nextflow DSL2 implementation of the [Case-Only Burden Test (COBT)](https://github.com/RausellLab/COBT), a bioinformatics workflow for identifying genes enriched in rare variants in a cohort of patients.

The pipeline automates the preparation of genomic regions, patient coverage assessment, variant annotation, gnomAD-based background variant characterization and downstream statistical analysis. It integrates multiple tools and scripts into a reproducible, modular workflow managed by Nextflow.

Compared with the original COBT implementation, this version introduces an integrated BAM-based coverage calculation, improved handling of smaller cohorts, configurable variant filtering and a modular workflow architecture.

### Main features

- **Integrated coverage calculation:** Patient coverage is calculated directly from BAM files using mosdepth, removing the need to prepare patient coverage files externally.
- **Automated genomic region preparation:** Preparation and filtering of genomic regions using coverage information, APPRIS principal transcripts, Gencode annotations and genomic blacklists.
- **VCF normalization and annotation:** Normalization of input variants using bcftools and annotation with Ensembl VEP.
- **gnomAD integration:** Processing of gnomAD data to characterize background variant distributions across genomic regions.
- **COBT statistical analysis:** Integration of the original R-based statistical analysis into the Nextflow workflow.
- **Configurable filtering:** Adjustable allele-frequency thresholds to accommodate cohorts of different sizes, including smaller patient cohorts.
- **Reproducible execution:** Containerized software environments and explicit workflow dependencies managed by Nextflow.

## Workflow overview

The pipeline consists of three main subworkflows:

1. **PREPARE_REGIONS**
   - Calculate patient coverage from BAM files using mosdepth.
   - Combine and process patient coverage information.
   - Process gnomAD coverage data.
   - Extract APPRIS principal transcripts.
   - Restrict genomic annotations to relevant transcripts and regions.
   - Apply genomic blacklist filtering and intersections.
   - Generate genomic regions for downstream analysis.

2. **ANNOTATE_VCF**
   - Normalize input VCF files using bcftools.
   - Split multiallelic variants into biallelic records.
   - Annotate variants using Ensembl VEP.
   - Process annotations according to APPRIS principal transcripts.

3. **COBT_ANALYSIS**
   - Calculate gnomAD variant probabilities.
   - Aggregate variant counts per gene.
   - Filter and export analysis tables.
   - Retrieve additional gene information using HGNC.
   - Execute the COBT statistical analysis.

## Usage

> [!NOTE]
> If you are new to Nextflow and nf-core, please refer to [this page](https://nf-co.re/docs/get_started/environment_setup/overview) on how to set up Nextflow. Make sure to test your setup before running the workflow on actual data.

### Input preparation

The pipeline requires a samplesheet describing the patient samples and their corresponding BAM files.

The samplesheet should contain one row per patient, with the sample identifier and BAM file information.

A typical samplesheet has the following structure:

```csv
sample,bam,bai
PATIENT_001,/path/to/PATIENT_001.bam,/path/to/PATIENT_001.bam.bai
PATIENT_002,/path/to/PATIENT_002.bam,/path/to/PATIENT_002.bam.bai
```

BAM files should be aligned against the reference genome assembly selected for the analysis. The corresponding BAM indexes must also be provided.

Additional reference resources are required for genomic region preparation and variant annotation. These include the appropriate reference assembly, gnomAD resources, APPRIS and Gencode annotations, genomic blacklist regions and VEP cache data.

Refer to the pipeline usage documentation for the complete list of required parameters and reference files.

### Running the pipeline

The pipeline can be executed using:

```bash
nextflow run sypniewski20/nf-core-cobt \
    -r dev \
    -profile docker \
    --input samplesheet.csv \
    --outdir results
```

Replace `docker` with an appropriate execution profile, such as `singularity` or `conda`, depending on your environment.

### Important filtering parameter

The allele-frequency threshold used during variant filtering can be adjusted using `--af_threshold`.

The original COBT implementation used a hardcoded allele-frequency threshold of 1%. This could be too restrictive for smaller cohorts and potentially remove all candidate variants before downstream analysis.

The nf-core implementation makes this threshold configurable, allowing it to be adapted to the cohort size and study requirements.

For example:

```bash
nextflow run sypniewski20/nf-core-cobt \
    -r dev \
    -profile docker \
    --input samplesheet.csv \
    --outdir results \
    --af_threshold 0.05
```

The example threshold is illustrative; the appropriate value should be selected according to the study design and cohort characteristics.

> [!WARNING]
> Changes to allele-frequency filtering can affect the variants included in downstream statistical analysis. The threshold should be selected carefully and documented for reproducibility.

For more details about all available parameters, refer to the pipeline usage documentation and `nextflow_schema.json`.

## Pipeline output

The pipeline produces intermediate files and final analysis results from the three main workflow stages.

The main outputs include:

- Prepared genomic regions.
- Patient coverage summaries.
- Normalized and annotated VCF files.
- Processed gnomAD variant information.
- Per-gene variant count tables.
- Filtered analysis tables.
- Final COBT statistical analysis results.

For a detailed description of the output files, refer to [`docs/output.md`](docs/output.md).

## Implementation and changes from the original COBT

This pipeline is based on the original [COBT implementation by RausellLab](https://github.com/RausellLab/COBT).

The original collection of scripts has been reorganized into a modular Nextflow DSL2 workflow, with explicit process dependencies, input/output management and reproducible software environments.

Major changes include:

- Integration of patient BAM coverage calculation using mosdepth.
- Migration of workflow orchestration from standalone shell scripts to Nextflow.
- Integration of preprocessing, annotation and statistical analysis into dedicated subworkflows.
- Improved handling of variant consequences and multiallelic variants in Hail processing.
- Improved matching of gnomAD variants using complete variant keys.
- Configurable allele-frequency filtering to accommodate smaller cohorts.
- Additional input validation and error handling.
- Refactoring of genomic region preparation and gnomAD processing.

For a complete description of changes, see [`CHANGELOG.md`](CHANGELOG.md).

## Credits

nf-core/cobt was originally written by Mateusz Sypniewski.

This pipeline is based on the original [COBT software](https://github.com/RausellLab/COBT) developed by RausellLab.

We acknowledge the original COBT authors for developing the methodology and software on which this implementation is based.

## Contributions and Support

If you would like to contribute to this pipeline, please see the [contributing guidelines](docs/CONTRIBUTING.md).

For further information or help, please use the GitHub Issues section of this repository.

## Citations

If you use this pipeline, please cite the original COBT publication and the tools used in your analysis.

An extensive list of references for the tools used by the pipeline can be found in [`CITATIONS.md`](CITATIONS.md).

You can cite the nf-core framework as follows:

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> *Nat Biotechnol.* 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).