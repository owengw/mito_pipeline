#!/usr/bin/env python3
"""m09_mk_test.py — McDonald-Kreitman test comparing ingroup polymorphism
to outgroup divergence for a given gene alignment.

Usage:
    python m09_mk_test.py <aln_dir> <out_dir> <genetic_code> \
        [--gene CYTB] [--outgroup-acc NC_000888.1] \
        [--outgroup-name Outgroup] [--email user@inst.ac.uk]

Defaults:
    --gene         CYTB
    --outgroup-acc (none — MK test skipped if not provided)
    --outgroup-name Outgroup
    --email        anonymous@example.com
"""
import sys
import os
import csv
import argparse
import time
from collections import Counter

parser = argparse.ArgumentParser()
parser.add_argument("aln_dir",      help="Directory containing *_aligned.fa files")
parser.add_argument("out_dir",      help="Output directory")
parser.add_argument("genetic_code", type=int, help="NCBI genetic code")
parser.add_argument("--gene",           default="CYTB",
                    help="Gene to test (must have *_aligned.fa in aln_dir)")
parser.add_argument("--outgroup-acc",   default="",
                    help="GenBank accession for outgroup sequence")
parser.add_argument("--outgroup-name",  default="Outgroup",
                    help="Display name for outgroup in output")
parser.add_argument("--email",          default="anonymous@example.com",
                    help="Email for NCBI Entrez queries")
args = parser.parse_args()

aln_dir      = args.aln_dir
out_dir      = args.out_dir
genetic_code = args.genetic_code
gene         = args.gene
OUTGROUP_ACC = args.outgroup_acc
OUTGROUP_NAME= args.outgroup_name

if not OUTGROUP_ACC:
    print(f"No outgroup accession provided (--outgroup-acc) — skipping MK test for {gene}")
    sys.exit(0)

from Bio import Entrez, SeqIO
from Bio.Seq import Seq

Entrez.email = args.email

OUTGROUP_FA = os.path.join(out_dir, f"outgroup_{OUTGROUP_NAME}_{gene}.fa")

if not os.path.exists(OUTGROUP_FA):
    print(f"Fetching outgroup ({OUTGROUP_ACC}) from NCBI...")
    try:
        h   = Entrez.efetch(db="nucleotide", id=OUTGROUP_ACC,
                            rettype="fasta", retmode="text")
        rec = next(SeqIO.parse(h, "fasta")); h.close()
        rec.id = OUTGROUP_NAME; rec.description = ""
        SeqIO.write([rec], OUTGROUP_FA, "fasta")
        print(f"  Outgroup fetched: {len(rec.seq)} bp")
    except Exception as e:
        print(f"  WARNING: could not fetch outgroup: {e}")
        sys.exit(0)
else:
    rec = next(SeqIO.parse(OUTGROUP_FA, "fasta"))
    print(f"Outgroup already present: {OUTGROUP_FA} ({len(rec.seq)} bp)")

outgroup_seq = str(next(SeqIO.parse(OUTGROUP_FA, "fasta")).seq).upper()

def classify_site(codon_a, codon_b, code):
    from Bio.Data import CodonTable
    try:
        table = CodonTable.unambiguous_dna_by_id[code]
        aa_a = table.forward_table.get(codon_a.upper().replace('-','N'), None)
        aa_b = table.forward_table.get(codon_b.upper().replace('-','N'), None)
        if aa_a is None or aa_b is None:
            return None
        return 'S' if aa_a == aa_b else 'N'
    except Exception:
        return None

mk_rows = []

aln_path = os.path.join(aln_dir, f"{gene}_aligned.fa")
if not os.path.exists(aln_path):
    print(f"  {gene} alignment not found: {aln_path} — skipping MK test")
    sys.exit(0)

records = list(SeqIO.parse(aln_path, "fasta"))
n       = len(records)
aln_len = len(records[0].seq)
print(f"\n{gene}: {n} ingroup sequences, {aln_len} bp alignment")

og_clean   = outgroup_seq.replace("-", "")[:aln_len]
og_padded  = og_clean.ljust(aln_len, 'N')[:aln_len]

Ps = Pn = Ds = Dn = 0

for codon_start in range(0, aln_len - 2, 3):
    codons_in = [str(r.seq[codon_start:codon_start+3]).upper()
                 for r in records]
    codons_in = [c for c in codons_in if '-' not in c and 'N' not in c]
    if len(codons_in) < 4:
        continue

    og_codon = og_padded[codon_start:codon_start+3].upper()
    if '-' in og_codon or 'N' in og_codon or len(og_codon) < 3:
        continue

    consensus_codon = Counter(codons_in).most_common(1)[0][0]
    unique_codons   = set(codons_in)

    if len(unique_codons) > 1:
        for alt in unique_codons:
            if alt != consensus_codon:
                st = classify_site(consensus_codon, alt, genetic_code)
                if st == 'S': Ps += 1
                elif st == 'N': Pn += 1

    if consensus_codon != og_codon:
        st = classify_site(consensus_codon, og_codon, genetic_code)
        if st == 'S': Ds += 1
        elif st == 'N': Dn += 1

print(f"  Ps={Ps} Pn={Pn} Ds={Ds} Dn={Dn}")

ni  = (Pn/Ps) / (Dn/Ds) if Ps > 0 and Ds > 0 else None
dos = (Dn/(Dn+Ds) - Pn/(Pn+Ps)) if (Dn+Ds) > 0 and (Pn+Ps) > 0 else None

p_val = "NA"
try:
    from scipy.stats import fisher_exact
    _, p = fisher_exact([[Pn, Ps],[Dn, Ds]])
    p_val = f"{p:.4f}"
except ImportError:
    p_val = "scipy_not_available"

interp = "neutral"
if ni is not None:
    if   ni < 1 and dos is not None and dos > 0: interp = "positive_selection"
    elif ni > 1 and dos is not None and dos < 0: interp = "purifying_selection"

row = {
    'gene': gene, 'outgroup': OUTGROUP_ACC,
    'outgroup_name': OUTGROUP_NAME,
    'Ps': Ps, 'Pn': Pn, 'Ds': Ds, 'Dn': Dn,
    'NI':  f"{ni:.4f}"  if ni  is not None else "NA",
    'DoS': f"{dos:.4f}" if dos is not None else "NA",
    'p_value': p_val, 'interpretation': interp,
}
mk_rows.append(row)
print(f"  NI={row['NI']}  DoS={row['DoS']}  p={p_val}  → {interp}")

mk_path = os.path.join(out_dir, "mk_test_summary.tsv")
with open(mk_path, 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(row.keys()), delimiter='\t')
    w.writeheader(); w.writerows(mk_rows)
print(f"MK test results → {mk_path}")
