#!/usr/bin/env bash
# =============================================================================
# m00_nanopore_mito.sh — Generate P. longirostris reference mitogenome from ONT
# =============================================================================
#SBATCH --job-name=mito_m00_nanopore
#SBATCH --output=/mnt/parscratch/users/bi4og/genome/mito_out/logs/m00_nanopore_%j.out
#SBATCH --error=/mnt/parscratch/users/bi4og/genome/mito_out/logs/m00_nanopore_%j.err
#SBATCH --mem=64G
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=16
#SBATCH --time=12:00:00

set -euo pipefail

ONT_DIR="/mnt/parscratch/users/bi4og/genome/raw"
REF_MITO="/mnt/parscratch/users/bi4og/genome/Plestiodon_ref_mito.fa"
OUTDIR="/mnt/parscratch/users/bi4og/genome/mito_out/nanopore"
FINAL_DIR="/mnt/parscratch/users/bi4og/genome/mito_out/reference"
PIPELINE_ENV="/mnt/parscratch/users/bi4og/conda_envs/mito_main"
ANNOT_ENV="/mnt/parscratch/users/bi4og/conda_envs/mito_annot"
MEDAKA_ENV="/mnt/parscratch/users/bi4og/conda_envs/medaka_env"
MEDAKA_MODEL="r1041_e82_400bps_hac_v4.3.0"
THREADS=${SLURM_CPUS_PER_TASK:-16}

RED='\033[0;31m'; YELLOW='\033[1;33m'; GREEN='\033[0;32m'
CYAN='\033[0;36m'; BOLD='\033[1m'; RESET='\033[0m'
log()  { echo -e "${CYAN}[$(date '+%H:%M:%S')] $*${RESET}"; }
ok()   { echo -e "${GREEN}[$(date '+%H:%M:%S')] ✔  $*${RESET}"; }
warn() { echo -e "${YELLOW}[$(date '+%H:%M:%S')] ⚠  $*${RESET}"; }
err()  { echo -e "${RED}[$(date '+%H:%M:%S')] ✘  $*${RESET}" >&2; exit 1; }

mkdir -p "$OUTDIR" "$FINAL_DIR" \
    /mnt/parscratch/users/bi4og/genome/mito_out/logs

set +u; source ~/.bash_profile; conda activate "$PIPELINE_ENV"; set -u

for tool in minimap2 samtools bcftools bgzip python3; do
    command -v "$tool" &>/dev/null || err "$tool not found in $PIPELINE_ENV"
done
ok "Core tools found"

if ! conda run -p "$MEDAKA_ENV" medaka --version &>/dev/null 2>&1; then
    log "Creating Medaka environment at ${MEDAKA_ENV}..."
    conda create -y -p "$MEDAKA_ENV" -c bioconda -c conda-forge medaka \
        2>&1 | tail -5 || warn "Medaka install failed — polishing will be skipped"
else
    ok "Medaka found in ${MEDAKA_ENV}"
fi

# =============================================================================
# STEP 1: Concatenate ONT reads
# =============================================================================
echo -e "\n${BOLD}━━━ STEP 1: Concatenate ONT reads ━━━${RESET}"
CONCAT_READS="${OUTDIR}/all_ont_reads.fastq.gz"
if [[ -f "$CONCAT_READS" && -s "$CONCAT_READS" ]]; then
    ok "Already exists — skipping: ${CONCAT_READS}"
else
    N_FILES=$(ls "${ONT_DIR}"/*.fastq.gz 2>/dev/null | wc -l)
    [[ "$N_FILES" -eq 0 ]] && err "No fastq.gz files in ${ONT_DIR}"
    log "Concatenating ${N_FILES} files (~10 min)..."
    cat "${ONT_DIR}"/*.fastq.gz > "$CONCAT_READS"
    ok "Done → ${CONCAT_READS}"
fi

# =============================================================================
# STEP 2: Extract mitochondrial reads
# =============================================================================
echo -e "\n${BOLD}━━━ STEP 2: Extract mitochondrial reads ━━━${RESET}"
MITO_BAM="${OUTDIR}/mito_mapped.bam"
MITO_READS="${OUTDIR}/mito_reads.fastq"

if [[ -f "$MITO_READS" && -s "$MITO_READS" ]]; then
    N_MITO=$(awk 'NR%4==1' "$MITO_READS" | wc -l)
    ok "Already extracted (${N_MITO} reads) — skipping"
else
    log "Mapping to P. egregius mitogenome (~40 min)..."
    minimap2 -ax map-ont -t "$THREADS" "$REF_MITO" "$CONCAT_READS" | \
        samtools sort -@ "$THREADS" -o "$MITO_BAM"
    samtools index "$MITO_BAM"

    N_MAPPED=$(samtools flagstat "$MITO_BAM" | grep "mapped (" | awk '{print $1}')
    MEAN_COV=$(samtools coverage "$MITO_BAM" | awk 'NR>1{print $7}' | head -1)
    ok "Mapped ${N_MAPPED} reads at ${MEAN_COV}x coverage"
    samtools coverage "$MITO_BAM" > "${OUTDIR}/coverage_vs_reference.tsv"

    log "Extracting mapped reads..."
    samtools fastq -F 4 "$MITO_BAM" > "$MITO_READS"
    N_RAW=$(awk 'NR%4==1' "$MITO_READS" | wc -l)

    # Deduplicate by read ID (circular mitogenome causes multi-mapping)
    log "Deduplicating reads by ID..."
    TMPDEDUP=$(mktemp /tmp/m00_dedup_XXXXXX.py)
    cat > "$TMPDEDUP" << 'ENDPY'
import sys
seen, out = set(), []
with open(sys.argv[1]) as fh:
    while True:
        lines = [fh.readline() for _ in range(4)]
        if not lines[0]:
            break
        if lines[0].split()[0] not in seen:
            seen.add(lines[0].split()[0])
            out.extend(lines)
with open(sys.argv[1], 'w') as fh:
    fh.writelines(out)
print(f"  Kept {len(seen)} unique reads (removed {int(sys.argv[2]) - len(seen)} duplicates)")
ENDPY
    python3 "$TMPDEDUP" "$MITO_READS" "$N_RAW"
    rm -f "$TMPDEDUP"
    N_DEDUP=$(awk 'NR%4==1' "$MITO_READS" | wc -l)
    ok "After deduplication: ${N_DEDUP} unique reads"
fi

# =============================================================================
# STEP 3: Reference-guided consensus via bcftools
# =============================================================================
echo -e "\n${BOLD}━━━ STEP 3: Reference-guided consensus ━━━${RESET}"
CONSENSUS_FA="${OUTDIR}/longirostris_draft.fa"
REF_BAM="${OUTDIR}/mito_vs_ref.bam"
VCF_RAW="${OUTDIR}/variants_raw.vcf.gz"
VCF_FILT="${OUTDIR}/variants_filtered.vcf.gz"

if [[ -f "$CONSENSUS_FA" && -s "$CONSENSUS_FA" ]]; then
    ok "Consensus already exists — skipping"
else
    log "Mapping reads for variant calling..."
    minimap2 -ax map-ont -t "$THREADS" "$REF_MITO" "$MITO_READS" | \
        samtools sort -@ "$THREADS" -o "$REF_BAM"
    samtools index "$REF_BAM"

    MEAN_COV=$(samtools coverage "$REF_BAM" | awk 'NR>1{print $7}' | head -1)
    ok "Coverage: ${MEAN_COV}x"
    samtools coverage "$REF_BAM" > "${OUTDIR}/coverage_final.tsv"

    log "Calling variants (haploid, max depth 10000x)..."
    bcftools mpileup -a "AD,DP" -d 10000 -f "$REF_MITO" "$REF_BAM" 2>/dev/null | \
    bcftools call -mv --ploidy 1 2>/dev/null | \
    bgzip -c > "$VCF_RAW"
    bcftools index "$VCF_RAW"
    N_RAW=$(bcftools view -H "$VCF_RAW" | wc -l)
    ok "Raw variants: ${N_RAW}"

    # Use INFO/DP explicitly to avoid FORMAT/DP ambiguity
    log "Filtering (QUAL>=20, INFO/DP>=10)..."
    bcftools filter -e 'QUAL<20 || INFO/DP<10' "$VCF_RAW" | \
    bgzip -c > "$VCF_FILT"
    bcftools index "$VCF_FILT"
    N_FILT=$(bcftools view -H "$VCF_FILT" | wc -l)
    ok "Filtered variants: ${N_FILT}"

    # Apply with -s - to use REF/ALT (bypasses GT field encoding issues)
    log "Applying ${N_FILT} variants to reference..."
    bcftools consensus -f "$REF_MITO" -s - \
        -o "${OUTDIR}/consensus_tmp.fa" "$VCF_FILT" 2>/dev/null

    TMPPY=$(mktemp /tmp/m00_rename_XXXXXX.py)
    cat > "$TMPPY" << 'ENDPY'
import sys
from Bio import SeqIO
rec = next(SeqIO.parse(sys.argv[1], "fasta"))
rec.id = "Pl_longiros"
rec.description = "topology=circular"
SeqIO.write([rec], sys.argv[2], "fasta")
print(f"  Consensus: {len(rec.seq):,} bp ({sys.argv[3]} variants applied)")
ENDPY
    python3 "$TMPPY" "${OUTDIR}/consensus_tmp.fa" "$CONSENSUS_FA" "$N_FILT"
    rm -f "$TMPPY" "${OUTDIR}/consensus_tmp.fa"

    LEN=$(grep -v "^>" "$CONSENSUS_FA" | tr -d '\n' | wc -c)
    ok "Consensus: ${LEN} bp → ${CONSENSUS_FA}"
fi

LEN=$(grep -v "^>" "$CONSENSUS_FA" | tr -d '\n' | wc -c)
if [[ "$LEN" -lt 14000 || "$LEN" -gt 22000 ]]; then
    warn "Length ${LEN} bp outside expected 14-22 kb range"
else
    ok "Length check passed: ${LEN} bp"
fi

# =============================================================================
# STEP 4: Polish with Medaka
# =============================================================================
echo -e "\n${BOLD}━━━ STEP 4: Polish with Medaka ━━━${RESET}"
MEDAKA_DIR="${OUTDIR}/medaka"
POLISHED="${MEDAKA_DIR}/consensus.fasta"

if [[ -f "$POLISHED" && -s "$POLISHED" ]]; then
    ok "Medaka polishing already done — skipping"
else
    if conda run -p "$MEDAKA_ENV" medaka --version &>/dev/null 2>&1; then
        log "Running Medaka (model: ${MEDAKA_MODEL})..."
        conda run -p "$MEDAKA_ENV" medaka_consensus \
            -i "$MITO_READS" -d "$CONSENSUS_FA" \
            -o "$MEDAKA_DIR" -m "$MEDAKA_MODEL" -t "$THREADS" \
            2>&1 | tee "${OUTDIR}/medaka.log"
        [[ ! -f "$POLISHED" ]] && err "Medaka failed — check ${OUTDIR}/medaka.log"
        ok "Medaka polishing complete"
    else
        warn "Medaka not available — using unpolished consensus"
        mkdir -p "$MEDAKA_DIR"
        cp "$CONSENSUS_FA" "$POLISHED"
    fi
fi

# =============================================================================
# STEP 5: Finalise reference
# =============================================================================
echo -e "\n${BOLD}━━━ STEP 5: Finalise reference ━━━${RESET}"
FINAL_FA="${FINAL_DIR}/longirostris_mito.fa"

TMPPY=$(mktemp /tmp/m00_finalise_XXXXXX.py)
cat > "$TMPPY" << 'ENDPY'
import sys
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
recs    = list(SeqIO.parse(sys.argv[1], "fasta"))
ref_rec = next(SeqIO.parse(sys.argv[3], "fasta"))
if not recs:
    sys.exit("ERROR: no sequences in polished file")
rec   = max(recs, key=lambda r: len(r.seq))
final = SeqRecord(
    rec.seq,
    id="Pl_longiros",
    name="Pl_longiros",
    description="topology=circular"
)
SeqIO.write([final], sys.argv[2], "fasta")
seq = str(rec.seq).upper()
gc  = (seq.count('G') + seq.count('C')) / len(seq) * 100
print(f"Final reference: {len(seq):,} bp, {gc:.1f}% GC, {seq.count('N')} Ns")
ENDPY
python3 "$TMPPY" "$POLISHED" "$FINAL_FA" "$REF_MITO"
rm -f "$TMPPY"

samtools faidx "$FINAL_FA"
ok "Indexed: ${FINAL_FA}.fai"

minimap2 -c "$REF_MITO" "$FINAL_FA" 2>/dev/null | \
    awk '{printf "  Identity vs P. egregius: %.2f%% (%d SNPs in %d bp)\n",
          $10/$11*100, $11-$10, $11}' | head -3

# =============================================================================
# STEP 6: Annotate with MitoZ
# =============================================================================
echo -e "\n${BOLD}━━━ STEP 6: Annotate with MitoZ ━━━${RESET}"
ANNOT_OUT="${FINAL_DIR}/annotation"
mkdir -p "$ANNOT_OUT"

# Use conda run to avoid activation issues in SLURM subshells
# Command is lowercase 'mitoz', requires --workdir and --profiles_dir
MITOZ_PROFILES="${ANNOT_ENV}/lib/python3.9/site-packages/mitoz/profiles"
MITOZ_RESULT="${ANNOT_OUT}/longirostris_mito.result"

if conda run -p "$ANNOT_ENV" mitoz --version &>/dev/null 2>&1; then
    if [[ -f "${MITOZ_RESULT}/summary.txt" ]]; then
        ok "MitoZ annotation already done — skipping"
    else
        log "Running MitoZ annotation (~10-30 min)..."
        # Clean up any partial failed run
        rm -rf "${ANNOT_OUT}"/tmp_* "${ANNOT_OUT}"/longirostris_mito.*.result 2>/dev/null || true
        mkdir -p "$ANNOT_OUT"
        conda run -p "$ANNOT_ENV" mitoz annotate \
            --workdir "$ANNOT_OUT" \
            --outprefix longirostris_mito \
            --fastafile "$FINAL_FA" \
            --profiles_dir "$MITOZ_PROFILES" \
            --species_name "Plestiodon longirostris" \
            --genetic_code 2 \
            --clade Chordata \
            --thread_number "$THREADS" \
            2>&1 | tee "${ANNOT_OUT}/mitoz_annotate.log"
        ok "MitoZ annotation complete → ${ANNOT_OUT}"
    fi
else
    warn "MitoZ not found in ${ANNOT_ENV}"
    warn "Install with: conda install -c bioconda mitoz --prefix ${ANNOT_ENV}"
    warn "Then resubmit — step 6 will skip all completed steps and run annotation only"
fi

# =============================================================================
# SUMMARY
# =============================================================================
echo -e "\n${BOLD}━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━${RESET}"
echo -e "${BOLD}  m00 COMPLETE${RESET}"
echo -e "${BOLD}━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━${RESET}"
LEN=$(grep -v "^>" "$FINAL_FA" | tr -d '\n' | wc -c)
ok "Final reference: ${FINAL_FA} (${LEN} bp)"
echo ""
echo -e "  ${BOLD}Rerun the full pipeline with the new reference:${RESET}"
echo "  bash /mnt/parscratch/users/bi4og/scripts/mito_pipeline.sh \\"
echo "      -r ${FINAL_FA} \\"
echo "      -i /mnt/parscratch/users/bi4og/physalia/adapter_clipped \\"
echo "      -o /mnt/parscratch/users/bi4og/genome/mito_out \\"
echo "      -e /mnt/parscratch/users/bi4og/conda_envs/mito_main \\"
echo "      --species \"Plestiodon longirostris\" \\"
echo "      --annot-env /mnt/parscratch/users/bi4og/conda_envs/mito_annot \\"
echo "      --beast-env /mnt/parscratch/users/bi4og/conda_envs/mito_beast \\"
echo "      --from-step 1"