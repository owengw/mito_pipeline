#!/usr/bin/env python3
"""m12_longi_consensus.py — Build majority-rule consensus from a gene alignment.

Usage:
    python m12_longi_consensus.py <aligned.fa> <out.fa> <taxon_name>

Generalised from the Plestiodon-specific version — works with any species.
"""
import sys
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq
from collections import Counter

aln_path   = sys.argv[1]
out_path   = sys.argv[2]
taxon_name = sys.argv[3]

records = list(SeqIO.parse(aln_path, "fasta"))
n = len(records)
print(f"  Loaded {n} sequences from {aln_path}")

if n == 0:
    sys.exit(f"ERROR: no sequences in {aln_path}")

length = len(records[0].seq)
consensus = []
for i in range(length):
    col   = [str(r.seq[i]).upper() for r in records]
    bases = [b for b in col if b not in ("-", "N")]
    consensus.append(Counter(bases).most_common(1)[0][0] if bases else "N")

seq = "".join(consensus).replace("-", "")
rec = SeqRecord(Seq(seq), id=taxon_name, name=taxon_name,
                description=f"consensus from {n} sequences")
SeqIO.write([rec], out_path, "fasta")
print(f"  Consensus: {len(seq)} bp → {out_path}")
