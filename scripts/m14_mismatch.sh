#!/usr/bin/env bash
# =============================================================================
# m14_mismatch.sh — Mismatch distribution analysis per population
# Uses D-loop aligned sequences from m13.
# =============================================================================
#SBATCH --job-name=m14_mismatch
#SBATCH --output=logs/m14_%j.log
#SBATCH --error=logs/m14_%j.err
#SBATCH --mem=4G
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=2
#SBATCH --time=01:00:00

set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

OUTPUT_DIR=""
MAIN_ENV=""
POP_DEFS=()

RED='\033[0;31m'; GREEN='\033[0;32m'; CYAN='\033[0;36m'; BOLD='\033[1m'; RESET='\033[0m'
log() { echo -e "${CYAN}[$(date '+%H:%M:%S')] $*${RESET}"; }
ok()  { echo -e "${GREEN}[$(date '+%H:%M:%S')] ✔  $*${RESET}"; }
err() { echo -e "\033[0;31m[$(date '+%H:%M:%S')] ✘  $*${RESET}" >&2; exit 1; }

while [[ $# -gt 0 ]]; do
    case "$1" in
        -o) OUTPUT_DIR="$2"; shift 2 ;;
        -e) MAIN_ENV="$2";   shift 2 ;;
        --) shift; POP_DEFS=("$@"); break ;;
        *) shift ;;
    esac
done

[[ -z "$OUTPUT_DIR" ]] && err "Output directory required (-o)"
[[ -z "$MAIN_ENV"   ]] && err "Main conda environment required (-e)"

set +u; source ~/.bash_profile; conda activate "$MAIN_ENV"; set -u

DLOOP_ALIGNED="${OUTPUT_DIR}/dloop/dloop_aligned.fa"
OUTDIR="${OUTPUT_DIR}/mismatch"

[[ ! -f "$DLOOP_ALIGNED" ]] && \
    err "D-loop alignment not found: ${DLOOP_ALIGNED} — run m13 first"

mkdir -p "$OUTDIR"
log "Running mismatch distribution analysis..."

POP_ARGS=()
for pd in "${POP_DEFS[@]}"; do POP_ARGS+=(--pop-defs "$pd"); done

"${MAIN_ENV}/bin/python3" "${SCRIPT_DIR}/compute_mismatch.py" \
    --aligned  "$DLOOP_ALIGNED" \
    --outdir   "$OUTDIR" \
    "${POP_ARGS[@]}"

ok "Mismatch analysis complete → ${OUTDIR}/mismatch_summary.json"
