# SPARK oral microbiome and ASD

Research scripts for oral microbiome profiling, SNP associations and manuscript figures in the SPARK autism spectrum disorder study.

## 01. SPARK SNP calling

`01_snp_calling/call_spark_snps.sh` takes quality-filtered paired-end FASTQs, a concatenated reference FASTA, its Bowtie2 index and an inStrain scaffold-to-bin (`.stb`) mapping. It uses Bowtie2 2.5.4 (`--very-sensitive-local`) and inStrain 1.9.0. Activate the environment before submission. The script produces per-sample inStrain profiles; it does not define the major allele across samples, apply cohort-level filters or run association tests.

Create your own manifest as a tab-delimited file with these columns. The two rows below are fictitious examples; paths must be absolute on the compute nodes.

```tsv
dataset	sample_id	read1	read2
discovery	DEMO01	/project/reads/DEMO01.qc3.R1.fastq.gz	/project/reads/DEMO01.qc3.R2.fastq.gz
validation	DEMO02	/project/reads/DEMO02.qc3.R1.fastq.gz	/project/reads/DEMO02.qc3.R2.fastq.gz
```

```bash
bash 01_snp_calling/call_spark_snps.sh submit \
  --manifest /project/spark_samples.tsv \
  --reference-fasta /project/reference/reference460.fna \
  --bowtie-index /project/reference/reference460 \
  --scaffold-to-bin /project/reference/reference460.stb \
  --output-dir /project/spark_snp_calls \
  --threads 5 --max-parallel 40
```

Use `run` instead of `submit` and add `--task 1` to test the first data row without Slurm. The same script works with either dataset alone or both datasets in one manifest. Profiles are written beneath `discovery/` or `validation/`, and Slurm logs are written under `logs/`. Existing profiles are not overwritten. Work files are retained when an alignment or profile fails.

## 02. Main figures

- `02_main_figures/01_Fig1/`: species profiling and abundance associations; composition, phylogeny and volcano plots. The taxonomy table and phylogenetic tree are species-level plotting resources.
- `02_main_figures/02_Fig2/`: SNP and species summary panels and figure layout.
- `02_main_figures/03_Fig3/`: structure-panel assembly.
- `02_main_figures/04_Fig4/`: SNP–phenotype association and figure scripts.

## 03. Extended Data

- `03_extended_data/05_Extended_Data_Fig_5/` through `07_Extended_Data_Fig_7/`: SNP-related plots and random-set analysis.
- `03_extended_data/08-18_structure_atlas/`: VMD render wrappers, grouped by Extended Data figure number. They require their corresponding VMD states under `inputs/vmd/` and an `outputs/structures/` directory.

The figure and analysis scripts are retained from the local study code collection. Some are exploratory or require locally generated analysis inputs; this is not a complete one-command reproduction of the manuscript. Run legacy scripts from the repository root and provide their `inputs/` files and any output directories, or use their command-line options where available. No participant-level WGS, phenotype files, sample lists, association outputs or access credentials are included. Obtain study data through the applicable SFARI Base access process.
