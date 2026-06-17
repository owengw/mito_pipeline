#!/usr/bin/env bash
# =============================================================================
# m07_popgen.sh — Step 07: Population genetics statistics
# =============================================================================
# Computes nucleotide diversity (π), Tajima's D, haplotype diversity (Hd),
# Fu's Fs, pairwise FST between populations, and AMOVA from the whole-genome
# aligned FASTA, per population and combined.
# Also produces a sliding window analysis of π and Tajima's D.
# Input: aligned/all_samples_mito_aligned.fa + population codes in sample names.
# Output: popgen/ directory with TSV summaries and sliding window data.
# =============================================================================

set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

OUTPUT_DIR=""
ENV_DIR=""
MIN_POP_SIZE=5
WINDOW_SIZE=200
STEP_SIZE=50
POP_REGEX='-([A-Z]+)\d'

RED='[0;31m'; GREEN='[0;32m'; CYAN='[0;36m'; YELLOW='[1;33m'; RESET='[0m'
log()  { echo -e "${CYAN}[$(date '+%H:%M:%S')] $*${RESET}"; }
ok()   { echo -e "${GREEN}[$(date '+%H:%M:%S')] ✔  $*${RESET}"; }
warn() { echo -e "${YELLOW}[$(date '+%H:%M:%S')] ⚠  $*${RESET}"; }
err()  { echo -e "${RED}[$(date '+%H:%M:%S')] ✘  $*${RESET}" >&2; exit 1; }

while getopts ":o:e:p:w:s:R:" opt; do
    case $opt in
        o) OUTPUT_DIR="$OPTARG" ;;
        e) ENV_DIR="$OPTARG" ;;
        p) MIN_POP_SIZE="$OPTARG" ;;
        w) WINDOW_SIZE="$OPTARG" ;;
        s) STEP_SIZE="$OPTARG" ;;
        R) POP_REGEX="$OPTARG" ;;
        :) err "Option -$OPTARG requires an argument." ;;
        \?) err "Unknown option: -$OPTARG" ;;
    esac
done

[[ -z "$OUTPUT_DIR" ]] && err "Output directory required (-o)"
[[ -z "$ENV_DIR"    ]] && err "Conda environment required (-e)"

set +u
source ~/.bash_profile
conda activate "$ENV_DIR"
set -u

FASTA="${OUTPUT_DIR}/aligned/all_samples_mito_aligned.fa"
POPGEN_DIR="${OUTPUT_DIR}/popgen"

[[ ! -f "$FASTA" ]] && err "Aligned FASTA not found: $FASTA"

mkdir -p "$POPGEN_DIR"

log "Running population genetics analysis..."
log "  Input: $FASTA"
log "  Min population size: ${MIN_POP_SIZE}"
log "  Sliding window: ${WINDOW_SIZE} bp, step ${STEP_SIZE} bp"

python3 "${SCRIPT_DIR}/m07_popgen_stats.py" "$FASTA" "$POPGEN_DIR" "$MIN_POP_SIZE" "$WINDOW_SIZE" "$STEP_SIZE" "$POP_REGEX"

ok "Population genetics complete → ${POPGEN_DIR}"
