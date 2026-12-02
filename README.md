# POEM: Prediction of Operons from Metagenomes

POEM is a computational pipeline for predicting operons and identifying conserved core operons from metagenomic sequencing data. It supports paired-end sequencing reads, assembled contigs, and existing gene predictions.

## Table of Contents

- [1. Installation](#1-installation)
- [2. Running POEM](#2-running-poem)
  - [2.1 Testing POEM](#21-testing-poem-with-the-example-dataset)
  - [2.2 Running from paired-end reads](#22-option-1-run-complete-pipeline-from-paired-end-reads)
  - [2.3 Running from assembled contigs](#23-option-2-run-pipeline-from-assembled-contigs)
  - [2.4 Running from existing gene predictions](#24-option-3-run-pipeline-from-existing-gene-predictions)
  - [2.5 Running individual pipeline stages](#25-running-individual-pipeline-stages)
  - [2.6 Command-line help](#26-command-line-help)
- [3. Pipeline Steps](#3-pipeline-steps)
- [4. Output Files](#4-output-files)
- [5. Visualization](#5-visualization)

## 1. Installation

POEM is designed to run on Linux and Windows through Windows Subsystem for Linux (WSL2).

### 1.1 Requirements

- Linux or Windows Subsystem for Linux (WSL2)
- Conda (version 23.10 or later recommended)
- Git
- Internet access for installation and database download

Python 3.12 and all required software dependencies are installed automatically by the installation script.

### 1.2 Additional instructions for Windows users

Windows users must install [Windows Subsystem for Linux (WSL2)](https://learn.microsoft.com/en-us/windows/wsl/install) and configure Conda within the WSL environment.

All installation and execution commands must be run from the WSL terminal. We recommend cloning and running POEM directly within the WSL Linux filesystem (e.g., the home directory `~`) rather than the mounted Windows filesystem (e.g., `/mnt/c/`) for better performance and filesystem compatibility.

Linux users can skip this step.

### 1.3 Install POEM

Clone the POEM repository:

```bash
git clone <repository-url>
cd MetagenomicOperons
```

POEM provides two installation scripts depending on the package manager available on your system. Users can install POEM using either Conda or Micromamba.

#### Option 1: Installation using Conda

```bash
bash install.sh
```

#### Option 2: Installation using Micromamba

```bash
bash install_using_micromamba.sh
```

Both installation scripts:

- Create an environment named `poem_env`.
- Install Python 3.12 and the required bioinformatics tools and Python packages.
- Download and extract the COG2020 reference database into `data/cog/`.

#### Activate the environment

After installation, activate the environment using the corresponding package manager.

For Conda users:

```bash
conda activate poem_env
```

For Micromamba users:

```bash
micromamba activate poem_env
```

**Note:** The `poem_env` environment must be activated before running POEM, including full pipeline execution and individual pipeline stages.

POEM is now ready to use. To test the installation and pipeline functionality, follow the instructions in [Section 2.1: Testing POEM with the example dataset](#21-testing-poem-with-the-example-dataset).

## 2. Running POEM

POEM supports three input options depending on the type of data available and the preprocessing already performed. Users can start with raw paired-end sequencing reads, previously assembled contigs, or existing gene predictions. All three options require an output directory (-o) where the pipeline results will be stored.

### 2.1 Testing POEM with the example dataset

Before running POEM on custom datasets, users can test the installation
and pipeline functionality using the provided example dataset.

```bash
./poem --test
```

This command runs the complete POEM pipeline using the predefined
input files and output directory specified in `example_config`.

The test run uses the default metagenomic assembler (`spades`) the default functional annotation tool (`diamond`), and
the default pooled operon prediction classifier (`all_species`).

Upon successful completion, users can explore
the generated output files and visualize the predicted core operons.

---

### 2.2 Option 1: Run complete pipeline from paired-end reads

This option runs the complete POEM pipeline starting from raw paired-end metagenomic sequencing reads. POEM performs metagenomic assembly, gene prediction, functional annotation, protein clustering, operon prediction, and core-operon identification.

```bash
./poem -1 reads_R1.fastq.gz -2 reads_R2.fastq.gz -o results/
```

**Required parameters:**

| Parameter | Description |
|---|---|
| `-1 <file>` | Forward paired-end FASTQ file |
| `-2 <file>` | Reverse paired-end FASTQ file |
| `-o <directory>` | Output directory for POEM results |

**Optional parameters:**

| Parameter | Description | Supported options | Default |
|---|---|---|---|
| `-a <assembler>` | Metagenomic assembly tool | `spades`, `megahit`, `idba` | `spades` |
| `--model <name>` | Operon prediction classifier | `all_species`, `ecoli`, `bsub`, `glutamicum`, `pylori`, `pneumophila`, `monocytogenes`, `profundum`, `aeruginosa`, `pneumoniae` | `all_species` |
| `--annotator <name>` | Functional annotation tool | `diamond`, `mmseqs2` | `diamond` |

- **Metagenomic assembler (`-a`):** POEM supports metaSPAdes, MEGAHIT,
  and IDBA-UD for assembling paired-end sequencing reads. metaSPAdes
  is used by default.

- **Operon prediction classifier (`--model`):** POEM provides nine
  species-specific Random Forest classifiers and one pooled classifier
  trained on operon data from all nine bacterial species. The pooled
  classifier (`all_species`) is the default and is intended for general
  metagenomic applications.

- **Functional annotation tool (`--annotator`):** POEM supports DIAMOND
  BLASTP and MMseqs2 for functional annotation against the COG2020
  reference database. DIAMOND is used by default. Search sensitivity
  parameters can be modified in `pipeline/config_pipeline`.

#### Example with optional parameters

For example, to run POEM using MEGAHIT for metagenomic assembly,
MMseqs2 for functional annotation, and the *Listeria monocytogenes*
operon prediction classifier:

```bash
./poem \
    -1 reads_R1.fastq.gz \
    -2 reads_R2.fastq.gz \
    -a megahit \
    --annotator mmseqs2 \
    --model monocytogenes \
    -o results/
```

---

### 2.3 Option 2: Run pipeline from assembled contigs

This option is intended for users who have already performed metagenomic assembly using an external assembly tool. POEM skips the assembly stage and begins with gene prediction on the supplied contigs, followed by all subsequent pipeline stages.

```bash
./poem -af contigs.fa -o results/
```

**Required parameters:**

| Parameter | Description |
|---|---|
| `-af <file>` | Assembled contigs in FASTA format |
| `-o <directory>` | Output directory for POEM results |

**Optional parameters:**

| Parameter | Description | Supported options | Default |
|---|---|---|---|
| `--model <name>` | Operon prediction classifier | `all_species`, `ecoli`, `bsub`, `glutamicum`, `pylori`, `pneumophila`, `monocytogenes`, `profundum`, `aeruginosa`, `pneumoniae` | `all_species` |
| `--annotator <name>` | Functional annotation tool | `diamond`, `mmseqs2` | `diamond` |


---

### 2.4 Option 3: Run pipeline from existing gene predictions

This option is intended for users who have already performed metagenomic assembly and gene prediction using external tools. POEM skips both assembly and gene prediction, allowing users to retain their existing gene annotations and protein translations.

```bash
./poem \
    -af contigs.fa \
    -gff genes.gff \
    -pf proteins.faa \
    -o results/
```

**Required parameters:**

| Parameter | Description |
|---|---|
| `-af <file>` | Assembled contigs in FASTA format |
| `-gff <file>` | Existing CDS annotations in GFF3 format |
| `-pf <file>` | Protein translations in FASTA format |
| `-o <directory>` | Output directory for POEM results |

**Optional parameters:**

| Parameter | Description | Supported options | Default |
|---|---|---|---|
| `--model <name>` | Operon prediction classifier | `all_species`, `ecoli`, `bsub`, `glutamicum`, `pylori`, `pneumophila`, `monocytogenes`, `profundum`, `aeruginosa`, `pneumoniae` | `all_species` |
| `--annotator <name>` | Functional annotation tool | `diamond`, `mmseqs2` | `diamond` |


The GFF and protein FASTA files must correspond to the same assembled contigs. Both annotation and protein translation files must be provided. POEM standardizes identifiers for downstream processing.

---

### 2.5 Running individual pipeline stages

POEM supports independent execution of individual pipeline stages,
allowing users to run specific analyses, resume an existing analysis,
or troubleshoot individual steps without rerunning the complete pipeline.

The general syntax for stage-wise execution is:

```bash
./poem -s <stage> -o <results_directory> [options]
```

The following stages are available:

| Stage | Description |
|---|---|
| `assembly` | Assemble paired-end sequencing reads |
| `gene-prediction` | Predict protein-coding genes |
| `function-prediction` | Assign COG annotations |
| `cdhit` | Cluster protein sequences |
| `predict-operons` | Predict and process operons |
| `core-function` | Identify core operons |
| `visualize-core-operon` | Visualize Leiden communities and predicted core operons |

For example, to run operon prediction and processing using an
existing POEM results directory:

```bash
./poem -s predict-operons -o results/
```

To select an alternative operon prediction classifier:

```bash
./poem -s predict-operons -o results/ --model monocytogenes
```

To perform functional annotation using MMseqs2 instead of DIAMOND:

```bash
./poem -s function-prediction -o results/ --annotator mmseqs2
```

Stage-wise execution requires the corresponding upstream input files
to be available.

--- 

### 2.6 Command-line help

POEM provides command-line help for both full pipeline execution and
individual pipeline stages.

**Full pipeline help**

Display the supported input options, required and optional parameters,
default settings, and usage examples:

```bash
./poem --help
```

**Stage-wise execution help**

Display the available pipeline stages and general stage-wise usage:

```bash
./poem -s --help
```

**Stage-specific help**

Display the required and optional parameters for a particular stage:

```bash
./poem -s assembly --help
./poem -s predict-operons --help
./poem -s core-function --help
```

Both `-h` and `--help` can be used to display help messages.

## 3. Pipeline Steps

Depending on the input option, POEM runs the following stages:

1. **Assembly:** Assemble paired-end reads using SPAdes, MEGAHIT, or IDBA-UD.
2. **Gene prediction:** Predict protein-coding genes using Prodigal.
3. **Function prediction:** Assign COG annotations using DIAMOND BLASTP or MMseqs2.
4. **Protein clustering:** Cluster predicted proteins using CD-HIT.
5. **Operon prediction:** Predict operons and process their COG associations.
6. **Core-operon identification:** Identify conserved core operons using network-based analysis.
7. **Visualization:** Explore predicted core operons using an interactive Dash interface.

### Configurable pipeline parameters

Users can modify the following parameters in `pipeline/config_pipeline`:

| Parameter | Description | Default |
|---|---|---|
| `diamond_sensitivity` | DIAMOND search sensitivity | `--very-sensitive` |
| `mmseqs_sensitivity` | MMseqs2 search sensitivity | `5.7` |
| `cdhit_threshold` | CD-HIT sequence identity threshold | `0.98` |

## 4. Output Files

POEM organizes results into the following directories:

```text
results/
├── assembly_output/
│   ├── poem_contigs.fa
│   └── contig_id_mapping.tsv
├── gene_prediction_output/
│   ├── gene.coords.gff
│   ├── gene_coordinates.csv
│   ├── protein.translations.faa
│   └── dna.translations.faa
├── function_prediction_output/
│   └── cog_reference.tsv
├── cdhit_output/
│   ├── clustered_proteins.fasta
│   ├── clustered_proteins.fasta.clstr
│   ├── cluster_to_genes
│   └── gene_to_clusters
├── operon_prediction_output/
│   ├── gene_pair_names_to_operon.csv
│   ├── gene_to_cogId.pkl
│   ├── cogId_to_gene.pkl
│   └── cog_pairs_df
└── core_operon_output/
    ├── leiden_communities.pkl
    ├── core_operons.csv
    ├── community_edges.csv
    └── core_operon_edges.csv
```

### Assembly output (`assembly_output/`)

| File | Description |
|---|---|
| `poem_contigs.fa` | Assembled contig sequences in FASTA format with standardized identifiers. |
| `contig_id_mapping.tsv` | Mapping between original and standardized contig identifiers. |

### Gene prediction output (`gene_prediction_output/`)

| File | Description |
|---|---|
| `gene.coords.gff` | Predicted or imported gene annotations in GFF format. |
| `gene_coordinates.csv` | Gene identifiers, genomic coordinates, contig identifiers, and strand information used for operon prediction. |
| `protein.translations.faa` | Protein sequences of predicted or imported genes in FASTA format. |
| `dna.translations.faa` | Nucleotide sequences of genes in FASTA format. |

### Function prediction output (`function_prediction_output/`)

| File | Description |
|---|---|
| `cog_reference.tsv` | DIAMOND BLASTP alignment results against the COG reference protein database. |

### Protein clustering output (`cdhit_output/`)

| File | Description |
|---|---|
| `clustered_proteins.fasta` | Representative protein sequences from CD-HIT clusters. |
| `clustered_proteins.fasta.clstr` | CD-HIT cluster assignments and sequence membership information. |
| `cluster_to_genes` | Mapping of protein clusters to their member genes, stored in Python pickle format. |
| `gene_to_clusters` | Mapping of genes to their assigned protein clusters, stored in Python pickle format. |

### Operon prediction and processing output (`operon_prediction_output/`)

| File | Description |
|---|---|
| `gene_pair_names_to_operon.csv` | Predicted operon membership of adjacent, same-strand gene pairs. |
| `gene_to_cogId.pkl` | Mapping of gene identifiers to their assigned COG identifiers. |
| `cogId_to_gene.pkl` | Mapping of COG identifiers to their associated genes. |
| `cog_pairs_df` | Co-operonic COG pairs obtained after merging predicted gene pairs into operons and filtering redundant gene pairs using CD-HIT cluster assignments. This file is stored in Python pickle format and serves as input for core-operon identification. |

### Core-operon identification output (`core_operon_output/`)

This directory contains the primary results of POEM, including the
identified Leiden communities, predicted core operons, and network
edge files.

| File | Description |
|---|---|
| `leiden_communities.pkl` | Identified Leiden communities containing COG identifiers and weighted edges, stored in Python pickle format. |
| `core_operons.csv` | Final predicted core operons, including their constituent COGs, parent community identifiers, sizes, edge weights, densities, and core-operon scores. Predictions are ranked by their core-operon scores. |
| `community_edges.csv` | Weighted COG associations within Leiden communities, including community identifiers. |
| `core_operon_edges.csv` | Weighted COG associations within predicted core operons, including core-operon and parent community identifiers. |


## 5. Visualization

POEM provides two approaches for visualizing identified Leiden
communities and predicted core operons:

- Interactive visualization using POEM's built-in interface.
- Independent network visualization using Cytoscape.

---

### 5.1 Interactive visualization using POEM

POEM includes an interactive web-based visualization interface built
using Dash. The interface allows users to explore the identified
Leiden communities and predicted core operons without requiring
additional network visualization software.

To launch the visualization interface independently, run:

```bash
./poem -s visualize-core-operon -o results/
```

The visualization stage uses the results available in
`core_operon_output/`.

Open the local URL displayed in the terminal in a web browser
to access the interactive interface.

**Visualization features:**

- Explore identified Leiden communities.
- Explore individual predicted core operons.
- Visualize COGs as nodes and their associations as weighted edges.
- Examine raw co-operonic association counts and Fisher edge weights.
- Filter predicted core operons by size.
- Filter predicted core operons by core-operon score.

#### Example visualization

The following screenshot illustrates POEM's built-in interactive
visualization interface for exploring Leiden communities and
predicted core operons.

<p align="center">
  <img src="images/poem_visualization.png" width="95%">
</p>

<p align="center">
  <em>POEM's interactive visualization interface.</em>
</p>

---
### 5.2 Network visualization using Cytoscape

POEM exports two network edge files in `core_operon_output/` that can be independently imported into [Cytoscape](https://cytoscape.org/):

- `community_edges.csv`: Weighted COG associations within identified Leiden communities.
- `core_operon_edges.csv`: Weighted COG associations within predicted core operons.

Both files include raw co-operonic association counts, Fisher edge weights, and normalized Fisher edge weights.

To visualize these networks, import either CSV file into Cytoscape using **File → Import → Network from File**, and assign the `source` and `target` columns as the source and target nodes, respectively.

Users can filter networks by `community_id` or `core_id` and customize node appearance, edge weights, and network layouts.

Cytoscape visualization does not require launching POEM's built-in visualization interface.

## 6. Contact

For questions, comments, feedback, or issues related to POEM, please contact:

- **Priyanka Banerjee**
  - Email: [pb11@iastate.edu](mailto:pb11@iastate.edu)
  - Alternate email: [banerjee.p1104@gmail.com](mailto:banerjee.p1104@gmail.com)

Users are also encouraged to report software issues or suggest improvements through the GitHub Issues section of this repository.