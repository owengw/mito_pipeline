#!/usr/bin/env bash
# =============================================================================
# m05_align.sh — Step 05: MAFFT alignment + majority-rule consensus
# =============================================================================

set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

OUTPUT_DIR=""; CONDA_ENV=""; THREADS=8

RED='\033[0;31m'; GREEN='\033[0;32m'; CYAN='\033[0;36m'; BOLD='\033[1m'; RESET='\033[0m'
log()  { echo -e "${CYAN}[$(date '+%H:%M:%S')] $*${RESET}"; }
ok()   { echo -e "${GREEN}[$(date '+%H:%M:%S')] ✔  $*${RESET}"; }
err()  { echo -e "${RED}[$(date '+%H:%M:%S')] ✘  $*${RESET}" >&2; exit 1; }

while getopts ":o:e:t:r:i:s:q:d:f:m:k" opt; do
    case $opt in
        o) OUTPUT_DIR="$OPTARG" ;;
        e) CONDA_ENV="$OPTARG" ;;
        t) THREADS="$OPTARG" ;;
        r|i|s|q|d|f|m|k) : ;;  # silently ignore unused common args
        :) err "Option -$OPTARG requires an argument." ;;
        \?) err "Unknown option: -$OPTARG" ;;
    esac
done

[[ -z "$OUTPUT_DIR" ]] && err "Output directory required (-o)"
[[ -z "$CONDA_ENV" ]]  && err "Conda environment required (-e)"

set +u
source ~/.bash_profile
conda activate "$CONDA_ENV"
set -u

FASTA="${OUTPUT_DIR}/all_samples_mito.fa"
ALIGNED="${OUTPUT_DIR}/aligned/all_samples_mito_aligned.fa"
CONSENSUS="${OUTPUT_DIR}/aligned/consensus_mito.fa"

[[ ! -f "$FASTA" ]] && err "Input FASTA not found: $FASTA"
mkdir -p "${OUTPUT_DIR}/aligned"

N_SEQS=$(grep -c '>' "$FASTA")
log "Aligning ${N_SEQS} sequences with MAFFT (${THREADS} threads)..."

mafft \
    --auto \
    --thread "$THREADS" \
    --reorder \
    "$FASTA" \
    > "$ALIGNED"

ok "Alignment complete → ${ALIGNED}"

log "Generating majority-rule consensus..."

python3 "${SCRIPT_DIR}/m05_consensus.py" "$ALIGNED" "$CONSENSUS"

ok "Consensus sequence → ${CONSENSUS}"