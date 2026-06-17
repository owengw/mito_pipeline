#!/usr/bin/env bash
# =============================================================================
# m13_dloop.sh — D-loop extraction, NJ tree, and haplotype network
# =============================================================================
# Steps:
#   1. Extract D-loop from each sample's assembled mitogenome using MITOS2 GFF
#   2. Align with MAFFT
#   3. Build NJ tree (IQ-TREE)
#   4. Generate haplotype network + HTML report
# All paths and population definitions come from mito_pipeline.sh.
# =============================================================================
#SBATCH --job-name=m13_dloop
#SBATCH --output=logs/m13_%j.log
#SBATCH --error=logs/m13_%j.err
#SBATCH --mem=8G
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=4
#SBATCH --time=06:00:00

set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

OUTPUT_DIR=""
MAIN_ENV=""
POP_DEFS=()

THREADS=${SLURM_CPUS_PER_TASK:-4}

RED='\033[0;31m'; YELLOW='\033[1;33m'; GREEN='\033[0;32m'
CYAN='\033[0;36m'; BOLD='\033[1m'; RESET='\033[0m'
log()  { echo -e "${CYAN}[$(date '+%H:%M:%S')] $*${RESET}"; }
ok()   { echo -e "${GREEN}[$(date '+%H:%M:%S')] ✔  $*${RESET}"; }
warn() { echo -e "${YELLOW}[$(date '+%H:%M:%S')] ⚠  $*${RESET}"; }
err()  { echo -e "${RED}[$(date '+%H:%M:%S')] ✘  $*${RESET}" >&2; exit 1; }

# Parse args — pop defs passed as remaining args after --
while [[ $# -gt 0 ]]; do
    case "$1" in
        -o) OUTPUT_DIR="$2"; shift 2 ;;
        -e) MAIN_ENV="$2";   shift 2 ;;
        -t) THREADS="$2";    shift 2 ;;
        --) shift; POP_DEFS=("$@"); break ;;
        *) shift ;;
    esac
done

[[ -z "$OUTPUT_DIR" ]] && err "Output directory required (-o)"
[[ -z "$MAIN_ENV"   ]] && err "Main conda environment required (-e)"

set +u; source ~/.bash_profile; conda activate "$MAIN_ENV"; set -u

PYTHON="${MAIN_ENV}/bin/python3"
MAFFT="${MAIN_ENV}/bin/mafft"
IQTREE="${MAIN_ENV}/bin/iqtree"

OUTDIR="${OUTPUT_DIR}/dloop"
ANNOT_DIR="${OUTPUT_DIR}/annotation_test"
MITOS2_GFF="${OUTPUT_DIR}/mitos2_annotation/result.gff"
ASSEMBLY_DIR="${OUTPUT_DIR}/consensus"

mkdir -p "$OUTDIR"

# ── Step 1: Extract D-loop ────────────────────────────────────────────────────
echo -e "\n${BOLD}━━━ STEP 1: Extract D-loop sequences ━━━${RESET}"

DLOOP_RAW="${OUTDIR}/dloop_all_raw.fa"

POP_ARGS=()
for pd in "${POP_DEFS[@]}"; do POP_ARGS+=(--pop-defs "$pd"); done

MITOS2_ARG=""
[[ -f "$MITOS2_GFF" ]] && MITOS2_ARG="--mitos2-gff ${MITOS2_GFF}"

"$PYTHON" "${SCRIPT_DIR}/extract_dloop.py" \
    --annot-dir    "$ANNOT_DIR" \
    --assembly-dir "$ASSEMBLY_DIR" \
    --outfile      "$DLOOP_RAW" \
    "${POP_ARGS[@]}" \
    $MITOS2_ARG

N_DLOOP=$(grep -c "^>" "$DLOOP_RAW" 2>/dev/null || echo 0)
[[ "$N_DLOOP" -eq 0 ]] && err "No D-loop sequences extracted — check annotation directory"
ok "Extracted ${N_DLOOP} D-loop sequences"

# ── Step 2: Align ─────────────────────────────────────────────────────────────
echo -e "\n${BOLD}━━━ STEP 2: Align D-loop sequences ━━━${RESET}"

DLOOP_ALIGNED="${OUTDIR}/dloop_aligned.fa"
"$MAFFT" --auto --thread "$THREADS" --reorder "$DLOOP_RAW" > "$DLOOP_ALIGNED" 2>/dev/null
ALN_LEN=$(awk 'NR==1{next} /^>/{exit} {seq=seq$0} END{print length(seq)}' "$DLOOP_ALIGNED" || echo 0)
ok "Aligned: ${N_DLOOP} sequences, ${ALN_LEN} bp"

# ── Step 3: NJ tree ───────────────────────────────────────────────────────────
echo -e "\n${BOLD}━━━ STEP 3: NJ tree (IQ-TREE) ━━━${RESET}"

BS_FLAGS="-B 1000"
[[ "$N_DLOOP" -lt 4 ]] && BS_FLAGS="" && warn "Only ${N_DLOOP} sequences — skipping bootstrap"

"$IQTREE" -s "$DLOOP_ALIGNED" -m GTR+G $BS_FLAGS \
    -T "$THREADS" --prefix "${OUTDIR}/dloop_nj" --redo 2>/dev/null || true

ok "D-loop NJ tree → ${OUTDIR}/dloop_nj.treefile"

# ── Step 4: Haplotype network + HTML report ───────────────────────────────────
echo -e "\n${BOLD}━━━ STEP 4: Haplotype network + HTML report ━━━${RESET}"

DLOOP_REPORT="${OUTDIR}/dloop_report.html"
"$PYTHON" "${SCRIPT_DIR}/make_dloop_report.py" \
    --aligned  "$DLOOP_ALIGNED" \
    --treefile "${OUTDIR}/dloop_nj.treefile" \
    --output   "$DLOOP_REPORT" \
    "${POP_ARGS[@]}"

ok "D-loop HTML report → ${DLOOP_REPORT}"
ok "m13_dloop complete"
