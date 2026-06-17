#!/usr/bin/env bash
# =============================================================================
# m06_tree.sh — Step 06: IQ-TREE intraspecific phylogeny + population colouring
# =============================================================================
# Runs IQ-TREE on the whole-mitogenome alignment of all samples, then
# generates a population-coloured HTML tree report using the same
# population definitions used elsewhere in the pipeline.
# =============================================================================

set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

OUTPUT_DIR=""; CONDA_ENV=""; THREADS=8; SPECIES="Unknown species"
POP_REGEX='-([A-Z]+)\d'

# Population colour definitions — edit to match your populations
# Format: "PATTERN:LABEL:HEX_COLOUR"
# PATTERN is matched case-insensitively against sample names
POP_DEFS=(
    "SI:Santo Island:#3b82f6"
    "NS:North Shore:#22c55e"
    "CAI:Castle Harbour Island:#f97316"
    "SB:Somerset Bridge:#a855f7"
)

RED='\033[0;31m'; GREEN='\033[0;32m'; CYAN='\033[0;36m'
YELLOW='\033[1;33m'; BOLD='\033[1m'; RESET='\033[0m'
log()  { echo -e "${CYAN}[$(date '+%H:%M:%S')] $*${RESET}"; }
ok()   { echo -e "${GREEN}[$(date '+%H:%M:%S')] ✔  $*${RESET}"; }
warn() { echo -e "${YELLOW}[$(date '+%H:%M:%S')] ⚠  $*${RESET}"; }
err()  { echo -e "${RED}[$(date '+%H:%M:%S')] ✘  $*${RESET}" >&2; exit 1; }

while getopts ":o:e:n:t:r:i:s:q:d:f:m:k:R:" opt; do
    case $opt in
        o) OUTPUT_DIR="$OPTARG" ;;
        e) CONDA_ENV="$OPTARG" ;;
        n) SPECIES="$OPTARG" ;;
        t) THREADS="$OPTARG" ;;
        r|i|s|q|d|f|m|k) : ;;
        R) POP_REGEX="$OPTARG" ;;
        :) err "Option -$OPTARG requires an argument." ;;
        \?) err "Unknown option: -$OPTARG" ;;
    esac
done

[[ -z "$OUTPUT_DIR" ]] && err "Output directory required (-o)"
[[ -z "$CONDA_ENV"  ]] && err "Conda environment required (-e)"

set +u
source ~/.bash_profile
conda activate "$CONDA_ENV"
set -u

ALIGNED="${OUTPUT_DIR}/aligned/all_samples_mito_aligned.fa"
TREE_DIR="${OUTPUT_DIR}/tree"

[[ ! -f "$ALIGNED" ]] && err "Aligned FASTA not found: $ALIGNED — run step 05 first"
mkdir -p "$TREE_DIR"

# =============================================================================
# STEP 1: IQ-TREE
# =============================================================================
log "Running IQ-TREE (model test + 1000 UFBoot + 1000 SH-aLRT, ${THREADS} threads)..."
log "Using -m TEST to confirm best substitution model (usually GTR+G for mitogenomes)"

iqtree \
    -s "$ALIGNED" \
    --prefix "${TREE_DIR}/mito_tree" \
    -m TEST \
    -B 1000 \
    --alrt 1000 \
    -T "$THREADS" \
    --redo

TREEFILE="${TREE_DIR}/mito_tree.treefile"
[[ ! -f "$TREEFILE" ]] && err "IQ-TREE did not produce a treefile"
ok "IQ-TREE complete → ${TREEFILE}"

# =============================================================================
# STEP 2: Population-coloured HTML tree report
# =============================================================================
log "Generating population-coloured tree report..."

python3 "${SCRIPT_DIR}/m06_tree_report.py" \
    "$TREEFILE" \
    "${TREE_DIR}/mito_tree_report.html" \
    "$SPECIES" \
    "${POP_DEFS[@]}"

ok "Population-coloured tree report → ${TREE_DIR}/mito_tree_report.html"
