#!/usr/bin/env bash
# =============================================================================
# m12_multigene.sh — Interspecific placement tree (generalised)
# =============================================================================
# Partitioned ML tree using 2-3 mitochondrial genes.
# All species-specific and path-specific parameters are passed as arguments
# or read from pipeline_config.sh via mito_pipeline.sh.
#
# Steps:
#   1. Build focal species consensus sequences from m08 alignments + MITOS2 GFF
#   2. Extract genes from comparative genome via MITOS2 (optional)
#   3. Fetch reference gene dataset from NCBI accession range (optional)
#   4. Fetch additional species from NCBI (optional)
#   5. Assemble per-gene FASTAs — one sequence per species, longest wins
#   6. Align each gene with MAFFT
#   7. Concatenate + partitioned IQ-TREE
#   8. Generate HTML + SVG report
# =============================================================================
#SBATCH --job-name=m12_placement
#SBATCH --output=logs/m12_%j.log
#SBATCH --error=logs/m12_%j.err
#SBATCH --mem=16G
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=8
#SBATCH --time=04:00:00

set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# ── Defaults (overridden by mito_pipeline.sh) ─────────────────────────────────
MAIN_ENV=""
MITOS2_ENV=""
MITOS2_DB=""
MITOS2_REF="refseq63m"
OUTPUT_DIR=""
THREADS=${SLURM_CPUS_PER_TASK:-8}
BOOTSTRAP=1000
EMAIL=""

# Focal species
FOCAL_TAXON="Unknown_species"

# Comparative genome (optional — set "" to skip)
COMPARATIVE_GENOME=""
COMPARATIVE_MITO_CONTIG=""
COMPARATIVE_TAXON=""

# Reference accession range (optional — set "" to skip)
REFERENCE_ACCESSION_RANGE=""
REFERENCE_GENE="ND1"

# Genes to include in placement tree
PLACEMENT_GENES="CYTB 12S ND1"

# Outgroup taxa for IQ-TREE rooting (comma-separated)
PLACEMENT_OUTGROUPS=""

# Pre-existing GenBank FASTAs (optional — "" to fetch fresh)
PREV_GENBANK_CYTB=""
PREV_GENBANK_12S=""

RED='\033[0;31m'; YELLOW='\033[1;33m'; GREEN='\033[0;32m'
CYAN='\033[0;36m'; BOLD='\033[1m'; RESET='\033[0m'
log()  { echo -e "${CYAN}[$(date '+%H:%M:%S')] $*${RESET}"; }
ok()   { echo -e "${GREEN}[$(date '+%H:%M:%S')] ✔  $*${RESET}"; }
warn() { echo -e "${YELLOW}[$(date '+%H:%M:%S')] ⚠  $*${RESET}"; }
err()  { echo -e "${RED}[$(date '+%H:%M:%S')] ✘  $*${RESET}" >&2; exit 1; }

while getopts ":o:e:M:D:R:t:F:G:C:T:A:P:X:g:m:k" opt; do
    case $opt in
        o) OUTPUT_DIR="$OPTARG" ;;
        e) MAIN_ENV="$OPTARG" ;;
        M) MITOS2_ENV="$OPTARG" ;;
        D) MITOS2_DB="$OPTARG" ;;
        R) MITOS2_REF="$OPTARG" ;;
        t) THREADS="$OPTARG" ;;
        F) FOCAL_TAXON="$OPTARG" ;;
        G) COMPARATIVE_GENOME="$OPTARG" ;;
        C) COMPARATIVE_MITO_CONTIG="$OPTARG" ;;
        T) COMPARATIVE_TAXON="$OPTARG" ;;
        A) REFERENCE_ACCESSION_RANGE="$OPTARG" ;;
        P) PLACEMENT_OUTGROUPS="$OPTARG" ;;
        X) PLACEMENT_GENES="$OPTARG" ;;
        g) REFERENCE_GENE="$OPTARG" ;;
        m) EMAIL="$OPTARG" ;;
        k) : ;;
        :) err "Option -$OPTARG requires an argument." ;;
        \?) err "Unknown option: -$OPTARG" ;;
    esac
done

[[ -z "$OUTPUT_DIR" ]] && err "Output directory required (-o)"
[[ -z "$MAIN_ENV"   ]] && err "Main conda environment required (-e)"

set +u; source ~/.bash_profile; conda activate "$MAIN_ENV"; set -u

PYTHON="${MAIN_ENV}/bin/python3"
MAFFT="${MAIN_ENV}/bin/mafft"
IQTREE="${MAIN_ENV}/bin/iqtree"
SAMTOOLS="${MAIN_ENV}/bin/samtools"

OUTDIR="${OUTPUT_DIR}/multigene"
MITOS2_OUT="${OUTPUT_DIR}/mitos2_annotation"
DNDS_ALN="${OUTPUT_DIR}/dnds/alignments"
mkdir -p "$OUTDIR"

# Parse gene list
read -ra GENES <<< "$PLACEMENT_GENES"
log "Genes: ${GENES[*]}"
log "Focal taxon: ${FOCAL_TAXON}"
log "Outgroups: ${PLACEMENT_OUTGROUPS}"

# =============================================================================
# STEP 1: Focal species consensus sequences
# =============================================================================
echo -e "\n${BOLD}━━━ STEP 1: Focal species consensus sequences ━━━${RESET}"

declare -A FOCAL_GENE_FA
for GENE in "${GENES[@]}"; do
    GENE_UPPER="${GENE^^}"
    OUT_FA="${OUTDIR}/${FOCAL_TAXON}_${GENE_UPPER}.fa"
    FOCAL_GENE_FA[$GENE_UPPER]="$OUT_FA"

    if [[ -f "$OUT_FA" && -s "$OUT_FA" ]]; then
        LEN=$(grep -v "^>" "$OUT_FA" | tr -d '\n' | wc -c)
        ok "${GENE_UPPER} consensus exists (${LEN} bp) — skipping"
        continue
    fi

    # Try aligned FASTA from m08 first
    if [[ -f "${DNDS_ALN}/${GENE_UPPER}_aligned.fa" ]]; then
        log "Building ${GENE_UPPER} consensus from m08 alignment..."
        "$PYTHON" "${SCRIPT_DIR}/m12_longi_consensus.py" \
            "${DNDS_ALN}/${GENE_UPPER}_aligned.fa" \
            "$OUT_FA" "$FOCAL_TAXON"
    # Then try MITOS2 GFF extraction (for rRNA genes like 12S)
    elif [[ -f "${MITOS2_OUT}/result.gff" ]]; then
        log "Extracting ${GENE_UPPER} from MITOS2 annotation..."
        "$PYTHON" "${SCRIPT_DIR}/m12_extract_12S.py" \
            "${MITOS2_OUT}/result.gff" \
            "${OUTPUT_DIR}/aligned/consensus_mito.fa" \
            "$OUT_FA" "$FOCAL_TAXON"
    else
        warn "Cannot build ${GENE_UPPER} consensus — no alignment or MITOS2 GFF found"
        touch "$OUT_FA"
    fi
done

# =============================================================================
# STEP 2: Comparative genome gene extraction (optional)
# =============================================================================
echo -e "\n${BOLD}━━━ STEP 2: Comparative genome genes (optional) ━━━${RESET}"

declare -A COMP_GENE_FA
if [[ -n "$COMPARATIVE_GENOME" && -f "$COMPARATIVE_GENOME" ]]; then
    COMP_MITOS2="${OUTDIR}/comparative_mitos2"
    COMP_MITO_FA="${OUTDIR}/comparative_mito_contig.fa"

    if [[ ! -f "$COMP_MITO_FA" || ! -s "$COMP_MITO_FA" ]]; then
        log "Extracting comparative mito contig..."
        "$SAMTOOLS" faidx "$COMPARATIVE_GENOME" "$COMPARATIVE_MITO_CONTIG" \
            | sed "s/>${COMPARATIVE_MITO_CONTIG}/>$COMPARATIVE_TAXON/" \
            > "$COMP_MITO_FA"
    fi

    if [[ ! -f "${COMP_MITOS2}/result.gff" ]]; then
        log "Running MITOS2 on comparative mito contig..."
        mkdir -p "$COMP_MITOS2"
        export PATH="${MITOS2_ENV}/bin:${PATH}"
        "${MITOS2_ENV}/bin/runmitos" \
            -i "$COMP_MITO_FA" -c 2 \
            -o "$COMP_MITOS2" \
            -R "$MITOS2_DB" -r "$MITOS2_REF" --linear \
            2>&1 | tee "${COMP_MITOS2}/mitos2.log"
    fi

    # Extract each gene
    CYTB_OUT="${OUTDIR}/comparative_CYTB.fa"
    S12_OUT="${OUTDIR}/comparative_12S.fa"
    ND1_OUT="${OUTDIR}/comparative_ND1.fa"
    "$PYTHON" "${SCRIPT_DIR}/m12_extract_genes_mitos2.py" \
        "${COMP_MITOS2}/result.gff" "$COMP_MITO_FA" \
        "$CYTB_OUT" "$S12_OUT" "$ND1_OUT" "$COMPARATIVE_TAXON"

    for GENE in CYTB 12S ND1; do
        COMP_GENE_FA[$GENE]="${OUTDIR}/comparative_${GENE}.fa"
    done
    ok "Comparative genome genes extracted"
else
    ok "No comparative genome specified — skipping"
fi

# =============================================================================
# STEP 3: Fetch reference gene dataset (optional)
# =============================================================================
echo -e "\n${BOLD}━━━ STEP 3: Reference gene dataset from NCBI ━━━${RESET}"

REF_GENE_FA="${OUTDIR}/reference_${REFERENCE_GENE}.fa"
if [[ -n "$REFERENCE_ACCESSION_RANGE" ]]; then
    if [[ -f "$REF_GENE_FA" && -s "$REF_GENE_FA" ]]; then
        N=$(grep -c "^>" "$REF_GENE_FA")
        ok "Reference ${REFERENCE_GENE} already fetched (${N} sequences) — skipping"
    else
        log "Fetching ${REFERENCE_GENE} from: ${REFERENCE_ACCESSION_RANGE}"
        "$PYTHON" "${SCRIPT_DIR}/m12_fetch_reference_gene.py" \
            "$REF_GENE_FA" "$EMAIL" \
            --accession-range "$REFERENCE_ACCESSION_RANGE" \
            --gene "$REFERENCE_GENE"
    fi
else
    ok "No reference accession range specified — skipping"
    REF_GENE_FA=""
fi

# =============================================================================
# STEP 4: Assemble per-gene FASTAs
# =============================================================================
echo -e "\n${BOLD}━━━ STEP 4: Assemble per-gene FASTAs ━━━${RESET}"

declare -A COMBINED_GENE_FA
for GENE in "${GENES[@]}"; do
    GENE_UPPER="${GENE^^}"
    COMBINED="${OUTDIR}/placement_${GENE_UPPER}_combined.fa"
    COMBINED_GENE_FA[$GENE_UPPER]="$COMBINED"

    # Choose GenBank source
    GENBANK_FA=""
    if [[ "$GENE_UPPER" == "CYTB" && -n "$PREV_GENBANK_CYTB" && -f "$PREV_GENBANK_CYTB" ]]; then
        GENBANK_FA="$PREV_GENBANK_CYTB"
    elif [[ "$GENE_UPPER" == "12S" && -n "$PREV_GENBANK_12S" && -f "$PREV_GENBANK_12S" ]]; then
        GENBANK_FA="$PREV_GENBANK_12S"
    elif [[ "$GENE_UPPER" == "$REFERENCE_GENE" && -n "$REF_GENE_FA" && -f "$REF_GENE_FA" ]]; then
        GENBANK_FA="$REF_GENE_FA"
    fi

    FOCAL_FA="${FOCAL_GENE_FA[$GENE_UPPER]:-}"
    COMP_FA="${COMP_GENE_FA[$GENE_UPPER]:-}"

    log "Assembling ${GENE_UPPER}..."
    "$PYTHON" "${SCRIPT_DIR}/m12_assemble_gene.py" \
        "${GENBANK_FA:-/dev/null}" \
        "${FOCAL_FA:-/dev/null}" \
        "${COMP_FA:-/dev/null}" \
        "$COMBINED" "$GENE_UPPER" \
        --focal-taxon "$FOCAL_TAXON"

    N=$(grep -c "^>" "$COMBINED" 2>/dev/null || echo 0)
    ok "${GENE_UPPER}: ${N} sequences"
done

# =============================================================================
# STEP 5: Align each gene
# =============================================================================
echo -e "\n${BOLD}━━━ STEP 5: MAFFT alignment ━━━${RESET}"

declare -A ALIGNED_GENE_FA
for GENE in "${GENES[@]}"; do
    GENE_UPPER="${GENE^^}"
    COMBINED="${COMBINED_GENE_FA[$GENE_UPPER]}"
    ALIGNED="${OUTDIR}/placement_${GENE_UPPER}_aligned.fa"
    ALIGNED_GENE_FA[$GENE_UPPER]="$ALIGNED"

    log "Aligning ${GENE_UPPER}..."
    "$MAFFT" --auto --thread "$THREADS" --reorder "$COMBINED" \
        > "$ALIGNED" 2>/dev/null
    N=$(grep -c "^>" "$ALIGNED")
    LEN=$(awk '/^>/{if(seq)print length(seq); seq=""} !/^>/{seq=seq$0} END{if(seq)print length(seq)}' \
         "$ALIGNED" | head -1)
    ok "${GENE_UPPER}: ${N} sequences, ${LEN} bp"
done

# =============================================================================
# STEP 6: Concatenate + partitioned IQ-TREE
# =============================================================================
echo -e "\n${BOLD}━━━ STEP 6: Concatenate + partitioned IQ-TREE ━━━${RESET}"

CONCAT_FA="${OUTDIR}/placement_concat.fa"
PARTITION_FILE="${OUTDIR}/placement_partitions.txt"
rm -f "$CONCAT_FA" "$PARTITION_FILE"

# Build argument list for m12_concatenate.py
CONCAT_ARGS=()
GENE_NAME_ARGS=()
for GENE in "${GENES[@]}"; do
    GENE_UPPER="${GENE^^}"
    CONCAT_ARGS+=("${ALIGNED_GENE_FA[$GENE_UPPER]}")
    GENE_NAME_ARGS+=("$GENE_UPPER")
done
CONCAT_ARGS+=("$CONCAT_FA" "$PARTITION_FILE")

"$PYTHON" "${SCRIPT_DIR}/m12_concatenate.py" \
    "${CONCAT_ARGS[@]}" \
    --focal-taxon "$FOCAL_TAXON" \
    --gene-names "${GENE_NAME_ARGS[@]}"

N_TAXA=$(grep -c "^>" "$CONCAT_FA")
ok "Concatenated: ${N_TAXA} taxa"

[[ -z "$PLACEMENT_OUTGROUPS" ]] && \
    warn "No outgroups specified (-P) — tree will be unrooted"

OG_FLAG=""
[[ -n "$PLACEMENT_OUTGROUPS" ]] && OG_FLAG="-o ${PLACEMENT_OUTGROUPS}"

log "Running partitioned IQ-TREE (${BOOTSTRAP} UFBoot + SH-aLRT)..."
"$IQTREE" \
    -s "$CONCAT_FA" \
    -p "$PARTITION_FILE" \
    -st DNA \
    -B "$BOOTSTRAP" \
    --alrt "$BOOTSTRAP" \
    -T "$THREADS" \
    $OG_FLAG \
    --prefix "${OUTDIR}/placement_iqtree" \
    --redo \
    2>&1 | tee "${OUTDIR}/iqtree_placement.log"

TREEFILE="${OUTDIR}/placement_iqtree.treefile"
[[ ! -f "$TREEFILE" ]] && err "IQ-TREE did not produce a treefile"
ok "IQ-TREE complete → ${TREEFILE}"

# =============================================================================
# STEP 7: HTML + SVG report
# =============================================================================
echo -e "\n${BOLD}━━━ STEP 7: Report ━━━${RESET}"

GENES_LABEL=$(IFS=" + "; echo "${GENES[*]}")
"$PYTHON" "${SCRIPT_DIR}/make_multigene_report.py" \
    --outdir   "$OUTDIR" \
    --treefile "$TREEFILE" \
    --output   "${OUTDIR}/placement_report.html" \
    --svg      "${OUTDIR}/placement_tree.svg" \
    --title    "${FOCAL_TAXON//_/ } — interspecific placement (${GENES_LABEL})"

ok "Report → ${OUTDIR}/placement_report.html"
ok "SVG    → ${OUTDIR}/placement_tree.svg"
ok "m12_multigene complete"
