#!/usr/bin/env bash
# =============================================================================
# mito_submit.sh — Pipeline submission script
# =============================================================================
# Edit the variables below for your HPC system and study, then submit with:
#   sbatch mito_submit.sh
#   sbatch mito_submit.sh --from-step 6
#   sbatch mito_submit.sh -n   (dry run)
#
# All settings here can also be moved to config/pipeline_config.sh and
# loaded automatically. Command-line arguments override config values.
# =============================================================================
#SBATCH --job-name=mito_driver
#SBATCH --output=logs/driver_%j.log
#SBATCH --time=00:10:00
#SBATCH --mem=4G
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1

set -euo pipefail

# =============================================================================
# USER CONFIGURATION — edit these for your study
# =============================================================================

# ── HPC paths ─────────────────────────────────────────────────────────────────
CONDA_ROOT="${HOME}/conda_envs"
MAIN_ENV="${CONDA_ROOT}/mito_main"
ANNOT_ENV="${CONDA_ROOT}/mito_annot"
MITOS2_ENV="${CONDA_ROOT}/mito_mitos2"
BEAST_ENV="${CONDA_ROOT}/mito_beast"
BEAST_BIN="${BEAST_ENV}/bin/beast"
SCRIPTS="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# ── Data paths ────────────────────────────────────────────────────────────────
REFERENCE=""       # Path to reference mitogenome FASTA — REQUIRED
INPUT_DIR=""       # Path to directory containing FASTQ files — REQUIRED
OUTPUT_DIR=""      # Path to output directory — REQUIRED

# ── MITOS2 ────────────────────────────────────────────────────────────────────
MITOS2_DB="${HOME}/mitos2_db"
MITOS2_REF="refseq63m"

# ── Species / taxon ───────────────────────────────────────────────────────────
SPECIES="Unknown species"
FOCAL_TAXON="Unknown_species"      # Underscored, used in FASTA headers
GENETIC_CODE=2                     # NCBI genetic code (2=vertebrate mito)
CLADE="Chordata"                   # MitoZ clade

# ── Populations ───────────────────────────────────────────────────────────────
# Add --pop-def "PATTERN:LABEL:COLOUR" flags below for each population
# e.g. --pop-def "POP1:Population 1:#3b82f6"
POP_DEF_FLAGS=""

# ── Placement tree ────────────────────────────────────────────────────────────
NCBI_EMAIL="your.email@institution.ac.uk"
PLACEMENT_OUTGROUPS=""             # e.g. "Outgroup_sp1,Outgroup_sp2"
PLACEMENT_GENES="CYTB 12S ND1"

# Reference accession range for comparative sequences (leave "" to skip)
REFERENCE_ACCESSION_RANGE=""       # e.g. "HM160578:HM161336[accn]"
REFERENCE_GENE="ND1"

# Comparative genome (leave "" to skip)
COMPARATIVE_GENOME=""
COMPARATIVE_MITO_CONTIG=""
COMPARATIVE_TAXON=""

# Pre-existing GenBank comparative FASTAs (leave "" to fetch fresh)
PREV_GENBANK_CYTB=""
PREV_GENBANK_12S=""

# ── MK test ───────────────────────────────────────────────────────────────────
MK_OUTGROUP_ACCESSION=""           # GenBank accession for MK outgroup
MK_OUTGROUP_NAME="Outgroup"

# ── BEAST2 ────────────────────────────────────────────────────────────────────
CLOCK_RATE_MIN=0.005
CLOCK_RATE_MAX=0.02
BSP_GENE="CYTB"

# ── Quality thresholds ────────────────────────────────────────────────────────
MIN_POP_SIZE=5

# =============================================================================
# SUBMISSION — do not edit below unless you know what you're doing
# =============================================================================

mkdir -p "${OUTPUT_DIR}/logs"

set +u; source ~/.bash_profile; conda activate "$MAIN_ENV"; set -u

[[ -z "$REFERENCE"  ]] && { echo "ERROR: REFERENCE not set"; exit 1; }
[[ -z "$INPUT_DIR"  ]] && { echo "ERROR: INPUT_DIR not set"; exit 1; }
[[ -z "$OUTPUT_DIR" ]] && { echo "ERROR: OUTPUT_DIR not set"; exit 1; }

bash "${SCRIPTS}/mito_pipeline.sh" \
    -r "$REFERENCE" \
    -i "$INPUT_DIR" \
    -o "$OUTPUT_DIR" \
    -e "$MAIN_ENV" \
    -t 8 \
    --species              "$SPECIES" \
    --focal-taxon          "$FOCAL_TAXON" \
    --genetic-code         "$GENETIC_CODE" \
    --clade                "$CLADE" \
    --annot-env            "$ANNOT_ENV" \
    --mitos2-env           "$MITOS2_ENV" \
    --mitos2-db            "$MITOS2_DB" \
    --mitos2-ref           "$MITOS2_REF" \
    --beast-env            "$BEAST_ENV" \
    --beast-bin            "$BEAST_BIN" \
    --ncbi-email           "$NCBI_EMAIL" \
    --placement-outgroups  "$PLACEMENT_OUTGROUPS" \
    --placement-genes      "$PLACEMENT_GENES" \
    --reference-accessions "$REFERENCE_ACCESSION_RANGE" \
    --reference-gene       "$REFERENCE_GENE" \
    --comparative-genome   "$COMPARATIVE_GENOME" \
    --comparative-contig   "$COMPARATIVE_MITO_CONTIG" \
    --comparative-taxon    "$COMPARATIVE_TAXON" \
    --prev-genbank-cytb    "$PREV_GENBANK_CYTB" \
    --prev-genbank-12s     "$PREV_GENBANK_12S" \
    --mk-outgroup-acc      "$MK_OUTGROUP_ACCESSION" \
    --mk-outgroup-name     "$MK_OUTGROUP_NAME" \
    --clock-rate-min       "$CLOCK_RATE_MIN" \
    --clock-rate-max       "$CLOCK_RATE_MAX" \
    --bsp-gene             "$BSP_GENE" \
    --min-pop-size         "$MIN_POP_SIZE" \
    $POP_DEF_FLAGS \
    "$@"
