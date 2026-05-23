# Pupil Bio Bioinformatics Challenge

## Task 1: PMP Analysis

### Steps to Run:
1. Install dependencies:
   pip3 install pandas numpy matplotlib seaborn scipy

2. Run script:
   python3 scripts/task1_analysis.py

### Output:
- Plots → results/plots/
- Tables → results/tables/

### Methods:
- Coverage calculation from PMP counts
- Dominant PMP identification
- Tissue specificity analysis
- Fisher exact test for significance
- VRF calculation


# Epigenetic and Variant Analysis of cfDNA and Islet Samples

## Project Overview
This project investigates methylation pattern distributions and genomic variant profiles across cfDNA and Islet tissue samples using high-throughput sequencing data and bioinformatics pipelines.

The objective was to identify tissue-specific methylation signatures, evaluate partially methylated patterns (PMPs), and characterize variant distributions using NGS-based analysis workflows.

---

## Biological Objective

- Compare methylation coverage between cfDNA and Islet tissues
- Identify dominant partially methylated patterns (PMPs)
- Quantify tissue-specific methylation signatures
- Perform variant calling using aligned sequencing reads
- Evaluate genomic regions enriched for variants

---

## Dataset

Samples analyzed:
- cfDNA
- Islet tissue

Data types:
- FASTQ sequencing files
- Methylation count matrices
- Variant call format (VCF) files

---

## Bioinformatics Pipeline

### Task 1 — Methylation Pattern Analysis
- Coverage analysis
- PMP frequency analysis
- Tissue specificity estimation
- Fisher exact statistical testing
- Visualization generation

### Task 2 — Variant Analysis Pipeline
- FASTQ quality processing
- Read alignment using BWA
- BAM conversion and sorting
- Variant calling using BCFtools
- Variant quality analysis
- Chromosome-level variant distribution analysis

---

## Tools Used

- Python
- Pandas
- NumPy
- Matplotlib
- Seaborn
- BWA
- SAMtools
- BCFtools
- Linux/WSL

---

## Repository Structure

```text
pupilbio_project/
│
├── data/
├── scripts/
├── results/
│   ├── plots/
│   ├── tables/
│   └── vcf/
├── report/
└── README.md
```

---

## Major Findings

### Methylation Analysis
- cfDNA demonstrated significantly higher sequencing coverage variability than Islet samples
- PMP pattern `000` dominated both tissues, indicating conserved unmethylated states
- PMP pattern `111` showed notable tissue specificity
- Several PMPs demonstrated statistically significant enrichment patterns

### Variant Analysis
- ~99.8% read mapping efficiency achieved
- 769 variants identified from tumor sequencing data
- Variant distributions varied across chromosomes
- Multiple high-quality variant clusters detected

---

## Visualizations

### Coverage Distribution
![Coverage](results/plots/coverage_boxplot.png)

### PMP Frequency
![PMP](results/plots/pmp_frequency.png)

### PMP Specificity
![Specificity](results/plots/pmp_specificity.png)

### Variant Chromosome Distribution
![Variants](results/plots/variant_chromosomes.png)

### Variant Quality Distribution
![Quality](results/plots/variant_quality.png)

---

## Scientific Interpretation

The results demonstrate clear epigenetic and genomic distinctions between cfDNA and Islet tissues. Elevated cfDNA variability likely reflects heterogeneous cellular origins and fragmentation dynamics. Dominant methylation states suggest conserved epigenetic architectures, while enriched PMP patterns may represent biologically relevant tissue-specific methylation signatures.

Variant analysis revealed highly successful read alignment and robust variant discovery, supporting the reproducibility and effectiveness of the computational pipeline.

---

## Future Work

- Differential methylation region (DMR) analysis
- Machine learning classification of tissue origin
- Integrative methylation-variant modeling
- Multi-sample comparative genomics
- Functional annotation of detected variants

---

## Author

Deotima Chakraborty

Bioinformatics | Computational Biology | Epigenomics | NGS Analysis
