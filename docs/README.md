# mitogenome-pipeline

A SLURM-based pipeline for population mitogenomics — assembly, annotation,
population genetics, selection analysis, demographic history, and interspecific
phylogenetic placement. Designed for any mitochondrial genome, not just skinks.

---

## Overview

```
Raw FASTQ → Trim → Map → Dedup → Consensus → Align → Tree
                                                        ↓
                              Popgen ← Annotate → dN/dS → BSP
                                                        ↓
                              D-loop network ← Placement tree
```

| Step | Script | Description |
|------|--------|-------------|
| 00 | `m00_trim.sh` | Adapter trimming (fastp, optional) |
| 00 | `m00_nanopore_mito.sh` | ONT reference generation (optional) |
| 01 | `m01_map.sh` | BWA-MEM mapping to reference |
| 02 | `m02_dedup_filter.sh` | Fixmate, markdup, quality filter |
| 03 | `m03_call_consensus.sh` | bcftools variant call + consensus |
| 04 | `m04_qc_summary.sh` | Aggregate QC table |
| 05 | `m05_align.sh` | MAFFT whole-mitogenome alignment |
| 06 | `m06_tree.sh` | IQ-TREE intraspecific phylogeny |
| 07 | `m07_popgen.sh` | π, Tajima's D, Hd, Fu's Fs, FST, AMOVA |
| 08 | `m08_annotate.sh` | MITOS2 annotation + per-gene alignments |
| 09 | `m09_dnds.sh` | yn00 + codeml branch model + MK test |
| 10 | `m10_bsp.sh` | BEAST2 Bayesian Skyline Plot |
| 11 | `m11_report.sh` | HTML pipeline report |
| 12 | `m12_multigene.sh` | Interspecific placement tree (partitioned ML) |
| 13 | `m13_dloop.sh` | D-loop extraction + haplotype network |
| 14 | `m14_mismatch.sh` | Mismatch distribution analysis |

---

## Installation

### 1. Clone the repository

```bash
git clone https://github.com/YOURUSERNAME/mitogenome-pipeline
cd mitogenome-pipeline
```

### 2. Create conda environments

```bash
# Main environment
conda env create -f envs/environment_main.yml \
    -p /path/to/conda_envs/mito_main

# Annotation environment (MitoZ)
conda env create -f envs/environment_annot.yml \
    -p /path/to/conda_envs/mito_annot

# MITOS2 environment
conda env create -f envs/environment_mitos2.yml \
    -p /path/to/conda_envs/mito_mitos2

# BEAST2 + PAML environment
conda env create -f envs/environment_beast.yml \
    -p /path/to/conda_envs/mito_beast

# R plotting environment
conda env create -f envs/environment_plot_r.yml \
    -p /path/to/conda_envs/mito_plot_r
```

### 3. Download MITOS2 reference database

```bash
mkdir -p /path/to/mitos2_db
wget -qO- https://zenodo.org/record/4284483/files/mitos2-refdata-20201112.tar.gz \
    | tar -xz -C /path/to/mitos2_db
# Results in: /path/to/mitos2_db/refseq63m/
```

---

## Quick start

### 1. Configure

Edit `config/pipeline_config.sh` with your paths and species parameters:

```bash
# Key settings to change:
MAIN_ENV="/path/to/conda_envs/mito_main"
SPECIES="Your species name"
FOCAL_TAXON="Genus_species"
GENETIC_CODE=2          # 2=vertebrate, 5=invertebrate, etc.
CLADE="Chordata"        # MitoZ clade

# Population definitions
POP_DEFS=(
    "POP1:Site 1:#3b82f6"
    "POP2:Site 2:#22c55e"
)

# For interspecific placement tree
NCBI_EMAIL="your.email@institution.ac.uk"
PLACEMENT_OUTGROUPS="Outgroup_genus_species"
MK_OUTGROUP_ACCESSION="NC_000000.1"  # GenBank accession for MK test outgroup
```

### 2. Edit `mito_submit.sh`

Set your data paths:

```bash
REFERENCE="/path/to/reference_mito.fa"
INPUT_DIR="/path/to/fastq_files"
OUTPUT_DIR="/path/to/output"
```

### 3. Submit

```bash
# Full pipeline
sbatch scripts/mito_submit.sh

# Start from a specific step
sbatch scripts/mito_submit.sh --from-step 6

# Dry run (shows sbatch commands without submitting)
sbatch scripts/mito_submit.sh -n

# Override species at submission time
sbatch scripts/mito_submit.sh --species "Parus major" --genetic-code 2
```

---

## Adapting to different taxa

### Vertebrates (default)
```bash
--genetic-code 2 --clade Chordata
--clock-rate-min 0.005 --clock-rate-max 0.02  # squamates
--clock-rate-min 0.01  --clock-rate-max 0.05  # birds/mammals
```

### Invertebrates
```bash
--genetic-code 5 --clade Arthropoda    # insects
--genetic-code 9 --clade Echinodermata # echinoderms
--clock-rate-min 0.01 --clock-rate-max 0.05
```

### Configuring population definitions

Populations are identified by matching a regex against sample IDs:

```bash
# Default: matches "-SI75" → "SI"
--pop-regex '-([A-Z]+)\d'

# For sample IDs like "Sample_POP1_42":
--pop-regex '_([A-Z0-9]+)_'

# For sample IDs like "POP1_individual42":
--pop-regex '^([^_]+)'
```

Each population needs a definition in `POP_DEFS` or passed via `--pop-def`:
```bash
sbatch mito_submit.sh \
    --pop-def "SI:Santo Island:#3b82f6" \
    --pop-def "NS:North Shore:#22c55e"
```

### Configuring the placement tree

The placement tree uses up to 3 gene partitions. Specify which genes to use:

```bash
# 2-gene tree (CYTB + 12S only — if ND1 data unavailable)
--placement-genes "CYTB 12S"

# 3-gene tree with ND1 from a published dataset
--placement-genes "CYTB 12S ND1" \
--reference-accessions "HM160578:HM161336[accn]" \
--reference-gene "ND1"

# With a comparative genome
--comparative-genome /path/to/genome.fna \
--comparative-contig CONTIG_ID \
--comparative-taxon "Genus_species"
```

---

## Output structure

```
output/
├── bam/                    # Sorted, deduplicated BAMs
├── consensus/              # Per-sample consensus FASTAs
├── aligned/                # Whole-mitogenome MAFFT alignment + consensus
├── tree/                   # IQ-TREE intraspecific tree
├── popgen/                 # Population genetics TSVs
├── dnds/                   # yn00, codeml, MK test results
│   └── alignments/         # Per-gene MAFFT alignments
├── bsp/                    # BEAST2 BSP results
├── mitos2_annotation/      # MITOS2 GFF annotation
├── multigene/              # Placement tree + report
├── dloop/                  # D-loop alignment + haplotype network
├── mismatch/               # Mismatch distribution results
├── qc/                     # QC summaries
├── logs/                   # SLURM job logs
└── mito_report_all.html    # Full HTML pipeline report
```

---

## Citing this pipeline

If you use this pipeline, please cite the tools it wraps:

- **BWA**: Li & Durbin (2009) *Bioinformatics* 25:1754
- **SAMtools/BCFtools**: Danecek et al. (2021) *GigaScience* 10:giab008
- **MAFFT**: Katoh & Standley (2013) *Mol Biol Evol* 30:772
- **IQ-TREE**: Minh et al. (2020) *Mol Biol Evol* 37:1530
- **MITOS2**: Donath et al. (2019) *Mol Phylogenet Evol* 132:328
- **BEAST2**: Bouckaert et al. (2019) *PLOS Comput Biol* 15:e1006650
- **PAML**: Yang (2007) *Mol Biol Evol* 24:1586
- **fastp**: Chen et al. (2018) *Bioinformatics* 34:i884

---

## Troubleshooting

**"No files matching pattern found"** — check `FILE_PATTERN` matches your FASTQ
naming convention. Default is `*_f_paired.fastq.gz`.

**MITOS2 produces empty GFF** — ensure `MITOS2_DB` points to the correct
database directory containing `refseq63m/`. Check `mitos2_annotation/mitos2.log`.

**BEAST2 low ESS** — increase chain length in `m10_generate_xml.py`
(default: 300M). ESS < 200 indicates insufficient sampling.

**Placement tree missing taxa** — check that `PREV_GENBANK_CYTB` and
`PREV_GENBANK_12S` point to existing FASTAs, or set `""` to fetch fresh.

---

## License

MIT License. See `LICENSE` for details.
