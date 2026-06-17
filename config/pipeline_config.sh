#!/usr/bin/env bash
# =============================================================================
# pipeline_config.sh — Central configuration for mitogenome pipeline
# =============================================================================
# Edit this file to configure the pipeline for your species and HPC system.
# All parameters here can be overridden at the command line via mito_pipeline.sh.
#
# After editing, set CONFIG in mito_submit.sh to point to this file, or
# pass --config /path/to/pipeline_config.sh at submission time.
# =============================================================================

# ── HPC / system paths ────────────────────────────────────────────────────────
# Root for conda environments
CONDA_ROOT="${HOME}/conda_envs"

# Full paths to each conda environment
MAIN_ENV="${CONDA_ROOT}/mito_main"      # bwa, samtools, bcftools, mafft, iqtree, python
ANNOT_ENV="${CONDA_ROOT}/mito_annot"    # MitoZ + BioPython
MITOS2_ENV="${CONDA_ROOT}/mito_mitos2"  # MITOS2 + infernal
BEAST_ENV="${CONDA_ROOT}/mito_beast"    # BEAST2 + PAML
PLOT_R_ENV="${CONDA_ROOT}/mito_plot_r"  # R + ggtree + ggplot2

# MITOS2 reference database
MITOS2_DB="${HOME}/mitos2_db"
MITOS2_REF="refseq63m"   # refseq63m = vertebrates+invertebrates; refseq89f = all

# ── Input / output ────────────────────────────────────────────────────────────
REFERENCE=""      # Path to reference mitogenome FASTA — REQUIRED
INPUT_DIR=""      # Path to directory containing FASTQ files — REQUIRED
OUTPUT_DIR=""     # Path to output directory — REQUIRED
SCRIPTS_DIR=""    # Path to pipeline scripts (default: same dir as mito_submit.sh)

# ── Species / taxon parameters ────────────────────────────────────────────────
SPECIES="Unknown species"
# ^ Full binomial e.g. "Plestiodon longirostris". Used in report titles.

FOCAL_TAXON="Unknown_species"
# ^ Underscored version used in FASTA headers and file names.
# e.g. "Plestiodon_longirostris"

GENETIC_CODE=2
# ^ NCBI genetic code table number:
#   2  = vertebrate mitochondrial (default)
#   4  = mold/protozoan/coelenterate mito
#   5  = invertebrate mitochondrial
#   9  = echinoderm/flatworm mito
#   13 = ascidian mitochondrial
#   14 = alternative flatworm mito

CLADE="Chordata"
# ^ MitoZ annotation clade. Options: Chordata, Arthropoda, Mollusca, Echinodermata

# ── Population definitions ────────────────────────────────────────────────────
# Format: "PATTERN:LABEL:HEX_COLOUR"
# PATTERN is matched case-insensitively against sample IDs.
# Edit to match your actual population structure.
POP_DEFS=(
    "POP1:Population 1:#3b82f6"
    "POP2:Population 2:#22c55e"
    "POP3:Population 3:#f97316"
    "POP4:Population 4:#a855f7"
)

POP_REGEX='-([A-Z]+)\d'
# ^ Python regex with one capture group extracting population code from sample ID.
# Examples:
#   '-([A-Z]+)\d'   matches "Sample-SI75"  -> "SI"
#   '_([A-Z]{2,4})_' matches "Sp_POP1_42" -> "POP1"
#   '^([^_]+)'       matches "POP1_ind42"  -> "POP1"

# ── Interspecific placement tree (m12) ───────────────────────────────────────
NCBI_EMAIL="your.email@institution.ac.uk"
# ^ Required for NCBI Entrez queries in m12 and m09 MK test.

PLACEMENT_OUTGROUPS="Outgroup_species1,Outgroup_species2"
# ^ Comma-separated tip labels for rooting the placement tree.
# Must match taxon names that appear (or will appear) in the tree.

PLACEMENT_GENES="CYTB 12S ND1"
# ^ Space-separated list of genes to use in the partitioned placement tree.
# Each gene needs: your focal species consensus + comparative sequences.
# Reduce to "CYTB 12S" if ND1 data is unavailable for comparison taxa.

# Reference accession range for comparative gene sequences (Entrez search term)
# e.g. for Brandley et al. 2011 ND1 dataset: "HM160578:HM161336[accn]"
# Set "" to skip fetching a reference dataset from NCBI.
REFERENCE_ACCESSION_RANGE=""
REFERENCE_GENE="ND1"
# ^ Gene to identify and extract from REFERENCE_ACCESSION_RANGE records.

# Closely related genome assembly for comparative gene extraction
# The pipeline will run MITOS2 on COMPARATIVE_MITO_CONTIG and extract genes.
# Set COMPARATIVE_GENOME="" to skip.
COMPARATIVE_GENOME=""         # Path to genome FASTA
COMPARATIVE_MITO_CONTIG=""    # Contig/chromosome ID containing the mitogenome
COMPARATIVE_TAXON=""          # Taxon name for FASTA headers e.g. "Genus_species"

# Pre-existing GenBank comparative sequence FASTAs (from a previous run or download)
# Set "" to fetch fresh from NCBI each time.
PREV_GENBANK_CYTB=""
PREV_GENBANK_12S=""

# ── McDonald-Kreitman test outgroup (m09) ────────────────────────────────────
MK_OUTGROUP_ACCESSION=""
# ^ GenBank accession for outgroup CYTB/BSP_GENE sequence for MK test.
# e.g. "NC_000888.1" or "MH259407.1"
# Leave "" to skip MK test.

MK_OUTGROUP_NAME="Outgroup"
# ^ Display name used in reports.

# ── BEAST2 clock rate prior (m10) ────────────────────────────────────────────
# Uniform prior: U(CLOCK_RATE_MIN, CLOCK_RATE_MAX) subs/site/Myr
# Calibrate to your group:
#   Squamates:  0.005 – 0.02   Brandley et al. 2011
#   Birds:      0.01  – 0.05
#   Mammals:    0.01  – 0.04
#   Insects:    0.01  – 0.05
CLOCK_RATE_MIN=0.005
CLOCK_RATE_MAX=0.02

BSP_GENE="CYTB"
# ^ Gene alignment used for Bayesian Skyline Plot.
# Must be one of the genes extracted in m08 (CYTB, ND1, COX1, etc.)

# ── Quality / filtering thresholds ───────────────────────────────────────────
MIN_MAPQ=20       # Minimum mapping quality for samtools view
MIN_DEPTH=3       # Minimum depth to call a consensus base
MIN_AF=0.7        # Minimum allele frequency for consensus calling
MIN_BQ=20         # Minimum base quality for bcftools mpileup
MIN_POP_SIZE=5    # Min samples per population for per-pop analyses
DEPTH_WARN=10     # Warn if mean coverage below this value

# ── File naming patterns ──────────────────────────────────────────────────────
FILE_PATTERN="*_f_paired.fastq.gz"   # Glob matching forward read files
REV_PATTERN=""                        # Glob for reverse (auto-derived if "")
LANE_PATTERN="_L00[0-9]*"             # Pattern stripped from filename to get sample ID
NO_MERGE=false                        # true = skip lane merging (single-lane data)

# ── SLURM resource limits ─────────────────────────────────────────────────────
THREADS=8
TIME_TRIM="06:00:00";   MEM_TRIM="16G"
TIME_MAP="12:00:00";    MEM_MAP="32G"
TIME_DEDUP="04:00:00";  MEM_DEDUP="16G"
TIME_CONS="02:00:00";   MEM_CONS="8G"
TIME_QC="01:00:00";     MEM_QC="8G"
TIME_ALIGN="01:00:00";  MEM_ALIGN="16G"
TIME_TREE="04:00:00";   MEM_TREE="16G"
