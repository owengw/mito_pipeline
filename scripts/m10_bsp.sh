#!/usr/bin/env bash
# =============================================================================
# m10_bsp.sh — Step 10: Bayesian Skyline Plot (BEAST2 v2.6.7)
# =============================================================================
# Runs BEAST2 BSP analysis on CYTB alignment.
# NOTE: CYTB is appropriate for BSP as it is faster-evolving than the whole
# mitogenome but more conserved than the D-loop, giving good signal for
# Bermuda timescales (~1-2 Myr island age, ~12-20 Myr divergence from
# mainland). Clock rate prior (0.005-0.02 subs/site/Myr) is based on
# squamate mitochondrial rates; see Brandley et al. 2011 Syst Biol 60:3-15
# for longirostris-specific divergence time estimates.
#   - Per-population runs (n >= MIN_POP_SIZE) + 1 combined run
#   - Runs execute IN PARALLEL (background jobs, wait at end)
# Clock: uncorrelated lognormal relaxed clock
# Substitution: HKY+G
# Clock rate prior: uniform(0.005, 0.02) subs/site/Myr
# Coalescent: Bayesian Skyline
# Chain: 300M (doubled from 150M for ESS > 200)
# =============================================================================

set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

OUTPUT_DIR=""; CONDA_ENV=""
BEAST_ENV="";  BEAST_BIN=""
MIN_POP_SIZE=5
CLOCK_RATE_MIN=0.005
CLOCK_RATE_MAX=0.02
SPECIES="Unknown species"
POP_REGEX='-([A-Z]+)\d'

RED='\033[0;31m'; GREEN='\033[0;32m'; CYAN='\033[0;36m'; YELLOW='\033[0;33m'; RESET='\033[0m'
log()  { echo -e "${CYAN}[$(date '+%H:%M:%S')] $*${RESET}"; }
ok()   { echo -e "${GREEN}[$(date '+%H:%M:%S')] ✔  $*${RESET}"; }
warn() { echo -e "${YELLOW}[$(date '+%H:%M:%S')] ⚠  $*${RESET}"; }
err()  { echo -e "${RED}[$(date '+%H:%M:%S')] ✘  $*${RESET}" >&2; exit 1; }

while getopts ":o:e:b:p:l:u:n:R:t:r:i:s:q:d:f:m:k" opt; do
    case $opt in
        o) OUTPUT_DIR="$OPTARG" ;;
        e) CONDA_ENV="$OPTARG" ;;
        b) BEAST_BIN="$OPTARG" ;;
        p) MIN_POP_SIZE="$OPTARG" ;;
        l) CLOCK_RATE_MIN="$OPTARG" ;;
        u) CLOCK_RATE_MAX="$OPTARG" ;;
        n) SPECIES="$OPTARG" ;;
        R) POP_REGEX="$OPTARG" ;;
        r|i|s|t|q|d|f|m|k) : ;;
        :) err "Option -$OPTARG requires an argument." ;;
        \?) err "Unknown option: -$OPTARG" ;;
    esac
done

[[ -z "$OUTPUT_DIR" ]] && err "Output directory required (-o)"
[[ -z "$CONDA_ENV"  ]] && err "Conda environment required (-e)"

# BEAST_ENV: conda env root (for treeannotator etc); BEAST_BIN: beast binary
[[ -z "$BEAST_ENV"  ]] && BEAST_ENV="$CONDA_ENV"
[[ -z "$BEAST_BIN"  ]] && BEAST_BIN="${BEAST_ENV}/bin/beast"
# If BEAST_BIN was set directly, derive BEAST_ENV from it (strip /bin/beast)
[[ "$BEAST_ENV" == "$CONDA_ENV" && -n "$BEAST_BIN" ]] && \
    BEAST_ENV="$(dirname "$(dirname "$BEAST_BIN")")"
[[ ! -f "$BEAST_BIN" ]] && err "BEAST2 binary not found: ${BEAST_BIN}"

set +u
source ~/.bash_profile
conda activate "$CONDA_ENV"
export PATH="${BEAST_ENV}/bin:${PATH}"
set -u

ALN_DIR="${OUTPUT_DIR}/dnds/alignments"
BSP_DIR="${OUTPUT_DIR}/bsp"
CYTB_ALN="${ALN_DIR}/CYTB_aligned.fa"
META="${OUTPUT_DIR}/bsp_pop_summary.json"

log "Species: ${SPECIES}"
log "BEAST2 binary: ${BEAST_BIN}"
log "Clock rate prior: Uniform(${CLOCK_RATE_MIN}, ${CLOCK_RATE_MAX}) subs/site/Myr"
log "Minimum population size for BSP: ${MIN_POP_SIZE}"

[[ ! -f "$CYTB_ALN" ]] && err "CYTB alignment not found: $CYTB_ALN"

mkdir -p "$BSP_DIR"

# ── Step 1: Split CYTB alignment by population ───────────────────────────────
log "Splitting CYTB alignment by population..."

python3 "${SCRIPT_DIR}/m10_split_cytb.py" "$CYTB_ALN" "$BSP_DIR" "$MIN_POP_SIZE" "$POP_REGEX"

ok "CYTB alignments split \u2192 ${BSP_DIR}"

# ── Step 2: Generate BEAST2 XML for each dataset ──────────────────────────────
# Remove any stale XMLs so they are always regenerated fresh
rm -f "${BSP_DIR}"/BSP_*.xml
log "Generating BEAST2 XML files..."

python3 "${SCRIPT_DIR}/m10_generate_xml.py" "$BSP_DIR" "$CLOCK_RATE_MIN" "$CLOCK_RATE_MAX" "$SPECIES"

ok "BEAST2 XML files generated → ${BSP_DIR}"

# ── Step 3: Run BEAST2 for each XML (PARALLEL) ────────────────────────────────
log "Running BEAST2..."

BEAST_PIDS=()
BEAST_RUNS=()

for XML in "${BSP_DIR}"/BSP_*.xml; do
    RUN=$(basename "$XML" .xml)
    LOG="${BSP_DIR}/${RUN}.log"
    STDERR_LOG="${BSP_DIR}/${RUN}.beast.stderr"

    log "  Launching BEAST2: ${RUN}..."
    (cd "${BSP_DIR}" && "${BEAST_BIN}" -threads 4 -overwrite "${RUN}.xml" \
        > "${STDERR_LOG}" 2>&1) &
    BEAST_PIDS+=($!)
    BEAST_RUNS+=("$RUN")
done

# Wait for all background jobs, report individually
ALL_OK=true
for i in "${!BEAST_PIDS[@]}"; do
    PID="${BEAST_PIDS[$i]}"
    RUN="${BEAST_RUNS[$i]}"
    if wait "$PID"; then
        ok "  ${RUN} complete"
    else
        warn "  ${RUN} BEAST2 FAILED — check ${BSP_DIR}/${RUN}.beast.stderr"
        ALL_OK=false
    fi
done

$ALL_OK && ok "All BEAST2 runs complete" || warn "One or more BEAST2 runs failed — check stderr logs above"

# ── Step 4: Check convergence with Tracer (headless ESS check) ───────────────
log "Checking ESS from BEAST2 log files..."

python3 "${SCRIPT_DIR}/m10_check_ess.py" "$BSP_DIR"

ok "ESS check complete → ${BSP_DIR}/ess_summary.tsv"

# ── Step 5: Run TreeAnnotator for each run ────────────────────────────────────
log "Running TreeAnnotator (burnin 10%)..."

for TREES in "${BSP_DIR}"/BSP_*.trees; do
    [[ -f "$TREES" ]] || continue
    RUN=$(basename "$TREES" .trees)
    MCC="${BSP_DIR}/${RUN}_MCC.tree"

    log "  TreeAnnotator: ${RUN} (burnin 10%)..."
    "${BEAST_ENV}/bin/treeannotator" -burnin 10 -heights mean \
        "$TREES" "$MCC" > "${BSP_DIR}/${RUN}.treeannotator.log" 2>&1 \
        && ok "  ${RUN} MCC tree written" \
        || warn "  TreeAnnotator failed for ${RUN}"
done

ok "TreeAnnotator complete"

# ── Step 6: Extract BSP skyline data for plotting ─────────────────────────────
log "Extracting BSP skyline data for R plotting..."

python3 "${SCRIPT_DIR}/m10_plot_bsp_r.py" "$BSP_DIR" "$SPECIES"

ok "R plotting script written → ${BSP_DIR}/plot_bsp.R"
log "Run manually in R: source('${BSP_DIR}/plot_bsp.R')"