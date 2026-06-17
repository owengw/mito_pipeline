#!/usr/bin/env python3
"""m05_consensus.py — Build majority-rule consensus from MAFFT alignment.

Usage:
    python m05_consensus.py <aligned.fa> <out.fa> [taxon_name]

Arguments:
    aligned.fa   MAFFT-aligned multi-FASTA
    out.fa       Output consensus FASTA
    taxon_name   Header for the consensus sequence (default: consensus_mitogenome)
"""
import sys
from collections import Counter

aligned_path = sys.argv[1]
out_path     = sys.argv[2]
taxon_name   = sys.argv[3] if len(sys.argv) > 3 else "consensus_mitogenome"

seqs = []
current = []
with open(aligned_path) as f:
    for line in f:
        line = line.strip()
        if line.startswith(">"):
            if current:
                seqs.append("".join(current))
            current = []
        else:
            current.append(line)
    if current:
        seqs.append("".join(current))

if not seqs:
    sys.exit(f"ERROR: no sequences found in {aligned_path}")

length = len(seqs[0])
consensus = []
for i in range(length):
    col    = [s[i] for s in seqs if i < len(s)]
    counts = Counter(b for b in col if b not in "-N")
    consensus.append(counts.most_common(1)[0][0] if counts else "N")

seq = "".join(consensus)
with open(out_path, "w") as f:
    f.write(f">{taxon_name}\n")
    for i in range(0, len(seq), 60):
        f.write(seq[i:i+60] + "\n")

print(f"Consensus: {len(seq)} bp → {out_path}")
