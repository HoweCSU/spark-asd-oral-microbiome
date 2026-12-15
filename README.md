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

Use the S1-S8 workbook, not a legacy workbook, for the species overlap and effect panels. Run from the repository root. The MaAsLin2 script accepts `MAASLIN2_METADATA_FILE`, `MAASLIN2_ABUNDANCE_FILE` and `MAASLIN2_OUTPUT_DIR`. The default input names are for validation. The high-precision TSV is exported directly from the fitted object. The additional top-feature graphics are descriptive displays, not filters for the MWAS.

```bash
Rscript 02_main_figures/01_Fig1/plot_Fig1b_and_Fig2d.R "inputs/Additional file 2.xlsx"
Rscript 02_main_figures/04_Fig4/snp_asd_phenotype_associations.R discovery
Rscript 02_main_figures/04_Fig4/snp_asd_phenotype_associations.R validation
```

The phenotype models use an explicit MAF column and adjust for sex, not the case-control covariate set. Provide one row per participant, with `asd` available in the SNP or phenotype table. Pass `--asd-only` only for datasets already restricted to cases when neither table has diagnosis. The script requires at least ten complete observations per test and at least three observations in each class for binary outcomes. It reports both within-phenotype and pooled BH corrections. Fig. 4 separates adjusted estimates from descriptive unadjusted scatterplots.

## 03. Extended Data

- `03_extended_data/05_Extended_Data_Fig_5/` through `07_Extended_Data_Fig_7/`: SNP-related plots and the distribution of precomputed random-set counts.
- `03_extended_data/08-18_structure_atlas/`: VMD render wrappers, grouped by Extended Data figure number. They require their corresponding VMD states under `inputs/vmd/` and an `outputs/structures/` directory.

### Full-site Manhattan and Q-Q panels

```bash
python 03_extended_data/05_Extended_Data_Fig_5/plot_Extended_Data_Fig_5.py \
  --input inputs/discovery_snp_mwas.tsv --genes inputs/snp-gene.txt \
  --expected-count 9416462 --outdir outputs/Fig2
python 03_extended_data/06_Extended_Data_Fig_6/plot_Extended_Data_Fig_6.py --input "inputs/Additional file 2.xlsx"
python 03_extended_data/07_Extended_Data_Fig_7/plot_Extended_Data_Fig_7.py \
  --input inputs/random_counts.tsv --expected-sets 1000 --observed 66
```

The full MWAS TSV must contain unique `scaffold` and `position` pairs, `pvalue`, and `Class`, `Order`, `Family`, `Genus`, `Species`. An unannotated export must first be joined to its taxonomy. The annotation TSV lists validated sites as `SNP` (scaffold-position) and `gene`. Do not use a significant-only table or the supplementary workbook as the full MWAS input.

Both plots retain every row, including tied values and reported zeros. Missing or invalid P values stop rendering. A dedicated top tick represents zeros as stored, not a claim about their true magnitude. Resolve numerical underflow or estimation problems before interpretation. The upper axes use monotone compression. Rank i uses i/N for the expected quantile; the Bonferroni line uses 0.05/N. Dense markers are rasterized in chunks; physical overlap is expected. Labels and axes remain vector graphics in PDF.

For Fig. 2 assembly, supply `outputs` as the figure root so the typesetting scripts can read `Fig2/manhattan.pdf` and its matching `manhattan.json`. They check the PDF digest, marker counts and S4 validation IDs before assembly. The submitted-layout checks stop on unexpected totals, rather than changing the data to match. The other panels require the pre-existing layout inputs and licensed fonts. The random-set TSV is separate from site-level results and contains one integer `significant_count` per set.

## 04. SNP association and clumping

These are revised analysis scripts, not a frozen copy of previous production jobs. Rerun and reconcile outputs before using them as evidence of how a historical result was generated. Dependencies: Python 3.11, pandas, NumPy, SciPy, statsmodels, Patsy, Matplotlib and openpyxl. PDF assembly also uses PyMuPDF and Pillow.

```bash
python 04_snp_association/run_remaining_logistic.py \
  --scaffold CONTIG --snp-dir inputs/discovery_sites --species-map inputs/scaffold_species.tsv \
  --abundance inputs/discovery_log10_abundance.tsv --metadata inputs/discovery_metadata.tsv \
  --output-dir outputs/discovery
python 04_snp_association/snp_clumping.py \
  --discovery-dir outputs/discovery --test-count 9416462 --snp-dir inputs/discovery_sites \
  --species-map inputs/scaffold_species.tsv --output outputs/leads.tsv
python 04_snp_association/validation477_logistic.py \
  --snp-dir inputs/validation_leads --alleles outputs/leads.tsv --output-dir outputs/validation
python tests/test_snp_workflow.py
```

- Run discovery once per scaffold, replacing `CONTIG`. The species map has `scaffold` and `species` columns. Discovery uses `<scaffold>/<scaffold>-<position>.txt`; validation uses a flat directory of matching lead files. Per-site TSVs contain `spid` and A, C, T, G counts. Discovery can join missing metadata columns by sample ID and a missing lgRA column from a species-by-sample log10 abundance matrix. Validation requires the covariates, including lgRA, in each file.
- Discovery determines the major base from pooled counts (tie order A, C, T, G). Validation uses that same base from a leads TSV (`snp`, `global_major`) or the S4 sheet of the S1-S8 workbook. Both compute the sample-level fraction from counts, exclude zero coverage rather than assigning zero MAF, and require at least five complete observations with variation in MAF and diagnosis.
- Both use the same family-stratified conditional logistic fit with MAF, sex, age at registration, lgRA, WGS depth and batch. Batch uses reference coding. The conditional design has no intercept; within-family invariant predictors cancel. Conditional fits use discordant families only. On a conditional fit failure, the common fallback uses unstratified L1 logistic regression (alpha 0.1) on complete observations, not an intermediate ordinary logistic model. Check `model_type`, `conditional_error`, `n` (complete observations) and `n_model` (fitted observations). Penalized estimates and their software-reported P values are not equivalent to conditional inference. Review failed fits and missing or zero P values; do not substitute arbitrary small values.
- Clumping expects precomputed discovery-coded `MAF` and `spid` columns. Use all discovery outputs and the full test count, or provide prefiltered `--pvalues` with `snp`, `p_value` and optionally `global_major`. Within each species, process sites by ascending P, retain the lead and remove sites with absolute Spearman correlation at least 0.3. There is no correlation P-value cutoff. As in the source algorithm, each site needs five observations; pairwise overlaps can be smaller and undefined correlations do not remove a site.
- Discovery Bonferroni screening and nominal same-direction validation are distinct selection steps. The optional interpretation of validation BH values must not replace the specified validation rule. The scripts do not certify any historical counts.

## Data access

The figure and analysis scripts are adapted from the local study code collection. Some are exploratory or require locally generated analysis inputs; this is not a complete one-command reproduction of the manuscript. Run legacy scripts from the repository root and provide their `inputs/` files and any output directories, or use their command-line options where available. No participant-level WGS, phenotype files, sample lists, association outputs or access credentials are included. Obtain study data through the applicable SFARI Base access process.
