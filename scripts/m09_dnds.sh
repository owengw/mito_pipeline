#!/usr/bin/env bash
# =============================================================================
# m09_dnds.sh — Step 09: dN/dS analysis with PAML (yn00 + codeml)
# =============================================================================
# Runs yn00 (pairwise dN/dS) and codeml branch model on each gene alignment.
# Uses IQ-TREE treefile from m06 with population labels as branch annotations.
# Populations with fewer than MIN_POP_SIZE samples are skipped for branch model.
# Also runs McDonald-Kreitman test on CYTB comparing longirostris polymorphism
# to divergence from P. egregius outgroup to detect adaptive evolution.
# =============================================================================

set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

OUTPUT_DIR=""
BEAST_ENV=""
GENETIC_CODE=2
SPECIES="Unknown species"
MIN_POP_SIZE=5

RED='\033[0;31m'; GREEN='\033[0;32m'; CYAN='\033[0;36m'; YELLOW='\033[1;33m'; BOLD='\033[1m'; RESET='\033[0m'
log()  { echo -e "${CYAN}[$(date '+%H:%M:%S')] $*${RESET}"; }
ok()   { echo -e "${GREEN}[$(date '+%H:%M:%S')] ✔  $*${RESET}"; }
warn() { echo -e "${YELLOW}[$(date '+%H:%M:%S')] ⚠  $*${RESET}"; }
err()  { echo -e "${RED}[$(date '+%H:%M:%S')] ✘  $*${RESET}" >&2; exit 1; }

while getopts ":o:e:C:n:p:t:r:i:s:q:d:f:m:k" opt; do
    case $opt in
        o) OUTPUT_DIR="$OPTARG" ;;
        e) BEAST_ENV="$OPTARG" ;;
        C) GENETIC_CODE="$OPTARG" ;;
        n) SPECIES="$OPTARG" ;;
        p) MIN_POP_SIZE="$OPTARG" ;;
        t|r|i|s|q|d|f|m|k) : ;;
        :) err "Option -$OPTARG requires an argument." ;;
        \?) err "Unknown option: -$OPTARG" ;;
    esac
done

[[ -z "$OUTPUT_DIR" ]] && err "Output directory required (-o)"
[[ -z "$BEAST_ENV"  ]] && err "BEAST2 conda environment required (-e)"

set +u
source ~/.bash_profile
conda activate "$BEAST_ENV"
set -u

ALN_DIR="${OUTPUT_DIR}/dnds/alignments"
DNDS_DIR="${OUTPUT_DIR}/dnds"
YN00_DIR="${DNDS_DIR}/yn00"
CODEML_DIR="${DNDS_DIR}/codeml"
TREEFILE="${OUTPUT_DIR}/tree/mito_tree.treefile"

[[ ! -d "$ALN_DIR"  ]] && err "Alignment directory not found: $ALN_DIR"
[[ ! -f "$TREEFILE" ]] && err "IQ-TREE treefile not found: $TREEFILE"

mkdir -p "$YN00_DIR" "$CODEML_DIR"

declare -A CODE_MAP=([1]=0 [2]=1 [3]=2 [4]=3 [5]=4 [6]=5 [9]=8 [13]=12 [14]=13)
PAML_ICODE="${CODE_MAP[$GENETIC_CODE]:-1}"
log "Species: ${SPECIES}"
log "Genetic code: NCBI=${GENETIC_CODE} → PAML icode=${PAML_ICODE}"
log "Minimum population size for branch model: ${MIN_POP_SIZE}"

# ── Step 1: Prepare population-labelled trees + size check ───────────────────
log "Preparing population-labelled trees for codeml branch model..."

python3 "${SCRIPT_DIR}/m09_prep_trees.py" "$TREEFILE" "$CODEML_DIR" "$MIN_POP_SIZE"

ok "Population trees written → ${CODEML_DIR}"

# ── Step 2: Convert alignments to PHYLIP ─────────────────────────────────────
log "Converting alignments to PHYLIP format..."

python3 "${SCRIPT_DIR}/m09_convert_phylip.py" "$ALN_DIR"

ok "PHYLIP files written → ${ALN_DIR}"

# ── Step 3: Run yn00 (all samples, no population filter needed) ───────────────
log "Running yn00 (pairwise dN/dS) for each gene..."

for PHY in "${ALN_DIR}"/*.phy; do
    GENE=$(basename "$PHY" .phy)
    WORKDIR="${YN00_DIR}/${GENE}"
    mkdir -p "$WORKDIR"
    cp "$PHY" "${WORKDIR}/seqfile.phy"

    cat > "${WORKDIR}/yn00.ctl" <<CTLEOF
seqfile   = seqfile.phy
outfile   = yn00_results.txt
verbose   = 0
icode     = ${PAML_ICODE}
weighting = 0
CTLEOF

    log "  Running yn00 for ${GENE}..."
    (cd "$WORKDIR" && yn00 yn00.ctl > yn00.log 2>&1) \
        && ok "  ${GENE} done" \
        || warn "  yn00 failed for ${GENE} — check ${WORKDIR}/yn00.log"
done

ok "yn00 complete → ${YN00_DIR}"

# ── Step 4: Run codeml (included populations only) ────────────────────────────
log "Running codeml branch model (populations with n >= ${MIN_POP_SIZE})..."

for PHY in "${ALN_DIR}"/*.phy; do
    GENE=$(basename "$PHY" .phy)
    log "  codeml for gene: ${GENE}"

    NULL_DIR="${CODEML_DIR}/${GENE}/null"
    mkdir -p "$NULL_DIR"
    cp "$PHY" "${NULL_DIR}/seqfile.phy"
    cp "${CODEML_DIR}/tree_null.nwk" "${NULL_DIR}/tree.nwk"

    cat > "${NULL_DIR}/codeml.ctl" <<CTLEOF
seqfile   = seqfile.phy
treefile  = tree.nwk
outfile   = codeml_null.txt
noisy     = 0
verbose   = 0
runmode   = 0
seqtype   = 1
CodonFreq = 2
model     = 0
NSsites   = 0
icode     = ${PAML_ICODE}
fix_kappa = 0
kappa     = 2
fix_omega = 0
omega     = 0.5
CTLEOF

    (cd "$NULL_DIR" && codeml codeml.ctl > codeml.log 2>&1) \
        || warn "  codeml null failed for ${GENE}"

    # Only tree files for included populations will exist — loop over what's there
    for POPTREE in "${CODEML_DIR}"/tree_*.nwk; do
        POP=$(basename "$POPTREE" .nwk | sed 's/tree_//')
        [[ "$POP" == "null" ]] && continue

        POP_DIR="${CODEML_DIR}/${GENE}/${POP}"
        mkdir -p "$POP_DIR"
        cp "$PHY" "${POP_DIR}/seqfile.phy"
        cp "$POPTREE" "${POP_DIR}/tree.nwk"

        cat > "${POP_DIR}/codeml.ctl" <<CTLEOF
seqfile   = seqfile.phy
treefile  = tree.nwk
outfile   = codeml_branch.txt
noisy     = 0
verbose   = 0
runmode   = 0
seqtype   = 1
CodonFreq = 2
model     = 2
NSsites   = 0
icode     = ${PAML_ICODE}
fix_kappa = 0
kappa     = 2
fix_omega = 0
omega     = 0.5
CTLEOF

        (cd "$POP_DIR" && codeml codeml.ctl > codeml.log 2>&1) \
            || warn "  codeml branch failed for ${GENE}/${POP}"
    done

    ok "  ${GENE} codeml done"
done

ok "codeml complete → ${CODEML_DIR}"

# ── Step 5: Parse results ─────────────────────────────────────────────────────
log "Parsing results into summary tables..."

python3 "${SCRIPT_DIR}/m09_parse_results.py" "$YN00_DIR" "$CODEML_DIR" "$DNDS_DIR"

ok "Results parsed → ${DNDS_DIR}/yn00_summary.tsv and ${DNDS_DIR}/codeml_branch_summary.tsv"

# ── Step 6: McDonald-Kreitman test ────────────────────────────────────────────
# Compares polymorphism within longirostris to divergence from outgroup
# to test for adaptive evolution. Requires outgroup reference sequences.
# Outgroup: uses P. egregius (MH259407.1) fetched from GenBank.
log "Running McDonald-Kreitman tests..."

python3 "${SCRIPT_DIR}/m09_mk_test.py" "$ALN_DIR" "$DNDS_DIR" "$GENETIC_CODE"

ok "McDonald-Kreitman tests complete → ${DNDS_DIR}/mk_test_summary.tsv"