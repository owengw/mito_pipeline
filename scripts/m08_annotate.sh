#!/usr/bin/env bash
# =============================================================================
# m08_annotate.sh — Step 08: Annotate consensus + extract per-gene alignments
# =============================================================================
# 1. Runs MITOS2 on the consensus mitogenome (full annotation incl. tRNAs)
#    Output used for: circular plot, D-loop extraction (m13)
# 2. Uses MitoZ GBF coordinates to extract each CDS from all individual
#    mitogenomes, then aligns with MAFFT
#    Output used for: dN/dS (m09), BSP (m10)
# =============================================================================

set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

OUTPUT_DIR=""
ANNOT_ENV=""
MITOS2_ENV=""
MITOS2_DB=""
MITOS2_REF="refseq63m"
GENETIC_CODE=2
CLADE="Chordata"

RED='\033[0;31m'; GREEN='\033[0;32m'; CYAN='\033[0;36m'
YELLOW='\033[1;33m'; BOLD='\033[1m'; RESET='\033[0m'
log()  { echo -e "${CYAN}[$(date '+%H:%M:%S')] $*${RESET}"; }
ok()   { echo -e "${GREEN}[$(date '+%H:%M:%S')] ✔  $*${RESET}"; }
warn() { echo -e "${YELLOW}[$(date '+%H:%M:%S')] ⚠  $*${RESET}"; }
err()  { echo -e "${RED}[$(date '+%H:%M:%S')] ✘  $*${RESET}" >&2; exit 1; }

while getopts ":o:e:M:D:R:C:c:t:r:i:s:q:d:f:m:k" opt; do
    case $opt in
        o) OUTPUT_DIR="$OPTARG" ;;
        e) ANNOT_ENV="$OPTARG" ;;
        M) MITOS2_ENV="$OPTARG" ;;
        D) MITOS2_DB="$OPTARG" ;;
        R) MITOS2_REF="$OPTARG" ;;
        C) GENETIC_CODE="$OPTARG" ;;
        c) CLADE="$OPTARG" ;;
        t|r|i|s|q|d|f|m|k) : ;;
        :) err "Option -$OPTARG requires an argument." ;;
        \?) err "Unknown option: -$OPTARG" ;;
    esac
done

[[ -z "$OUTPUT_DIR" ]] && err "Output directory required (-o)"
[[ -z "$ANNOT_ENV"  ]] && err "Annotation conda environment required (-e)"
[[ -z "$MITOS2_ENV" ]] && MITOS2_ENV="$ANNOT_ENV"
[[ -z "$MITOS2_DB"  ]] && err "MITOS2 database path required (-D)"

set +u; source ~/.bash_profile; conda activate "$ANNOT_ENV"; set -u

CONSENSUS="${OUTPUT_DIR}/aligned/consensus_mito.fa"
GBF_PATTERN="${OUTPUT_DIR}/annotation_test"
MITOS2_OUT="${OUTPUT_DIR}/mitos2_annotation"
CONSENSUS_DIR="${OUTPUT_DIR}/consensus"
DNDS_DIR="${OUTPUT_DIR}/dnds"
ALN_DIR="${DNDS_DIR}/alignments"

[[ ! -f "$CONSENSUS" ]]   && err "Consensus FASTA not found: $CONSENSUS (run step 05 first)"
[[ ! -d "$CONSENSUS_DIR" ]] && err "Consensus directory not found: $CONSENSUS_DIR"

# Find GBF file — search annotation output directory
GBF=$(find "${GBF_PATTERN}" -name "*.gbf" 2>/dev/null | head -1)
[[ -z "$GBF" ]] && err "MitoZ GBF not found in ${GBF_PATTERN} — run MitoZ annotation first"

mkdir -p "$MITOS2_OUT" "$ALN_DIR"

# =============================================================================
# PART 1: MITOS2 annotation
# =============================================================================
echo -e "\n${BOLD}━━━ PART 1: MITOS2 annotation ━━━${RESET}"

MITOS2_GFF="${MITOS2_OUT}/result.gff"

if [[ -f "$MITOS2_GFF" && -s "$MITOS2_GFF" ]]; then
    N_FEAT=$(grep -vc "^#" "$MITOS2_GFF" 2>/dev/null || echo 0)
    ok "MITOS2 annotation already exists (${N_FEAT} features) — skipping"
else
    log "Running MITOS2 (genetic code: ${GENETIC_CODE}, db: ${MITOS2_DB}/${MITOS2_REF})..."

    [[ ! -d "${MITOS2_DB}/${MITOS2_REF}" && ! -d "$MITOS2_DB" ]] && \
        err "MITOS2 database not found: ${MITOS2_DB}
  Download from: https://zenodo.org/record/4284483
  Or run: wget -qO- https://zenodo.org/record/4284483/files/mitos2-refdata-20201112.tar.gz | tar -xz -C ${MITOS2_DB}"

    [[ ! -d "$MITOS2_ENV" ]] && \
        err "MITOS2 environment not found: ${MITOS2_ENV}"

    export PATH="${MITOS2_ENV}/bin:${PATH}"
    "${MITOS2_ENV}/bin/runmitos" \
        -i "$CONSENSUS" \
        -c "$GENETIC_CODE" \
        -o "$MITOS2_OUT" \
        -R "$MITOS2_DB" \
        -r "$MITOS2_REF" \
        --linear \
        2>&1 | tee "${MITOS2_OUT}/mitos2.log"

    if [[ ! -f "$MITOS2_GFF" ]]; then
        warn "MITOS2 did not produce a GFF — check ${MITOS2_OUT}/mitos2.log"
    else
        N_FEAT=$(grep -vc "^#" "$MITOS2_GFF" 2>/dev/null || echo 0)
        ok "MITOS2 complete: ${N_FEAT} features → ${MITOS2_GFF}"
    fi
fi

# =============================================================================
# PART 2: Per-gene CDS extraction + MAFFT alignment
# =============================================================================
echo -e "\n${BOLD}━━━ PART 2: Per-gene CDS extraction (MitoZ GBF → MAFFT) ━━━${RESET}"

log "Genetic code: ${GENETIC_CODE} | MitoZ clade: ${CLADE}"
log "GBF: ${GBF}"

python3 "${SCRIPT_DIR}/m08_extract_genes.py" "$GBF" "$CONSENSUS_DIR" "$ALN_DIR" "$GENETIC_CODE"

ok "Gene sequences extracted → ${ALN_DIR}"

log "Aligning each gene with MAFFT..."
THREAD_COUNT=$(nproc 2>/dev/null || echo 8)
for UNALIGNED in "${ALN_DIR}"/*_unaligned.fa; do
    [[ -f "$UNALIGNED" ]] || continue
    GENE=$(basename "$UNALIGNED" _unaligned.fa)
    ALIGNED="${ALN_DIR}/${GENE}_aligned.fa"
    log "  Aligning ${GENE}..."
    mafft --auto --thread "$THREAD_COUNT" --reorder "$UNALIGNED" > "$ALIGNED" 2>/dev/null
    rm -f "$UNALIGNED"
    ok "  ${GENE} → ${ALIGNED}"
done

ok "Step 08 complete"
echo -e "  MITOS2 GFF:       ${MITOS2_GFF}"
echo -e "  Gene alignments:  ${ALN_DIR}"
