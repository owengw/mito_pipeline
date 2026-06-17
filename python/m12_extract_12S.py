#!/usr/bin/env python3
"""m12_extract_12S.py — Extract 12S rRNA from MITOS2 GFF + consensus FASTA."""
import sys
from pathlib import Path
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq

gff_path     = sys.argv[1]
fasta_path   = sys.argv[2]
out_path     = sys.argv[3]
taxon_name   = sys.argv[4]

S12_KEYWORDS = ["12s", "rrns", "s-rrna", "small subunit", "small ribosomal",
                "12s ribosomal", "rrnS"]

def parse_12S(gff_path):
    with open(gff_path) as f:
        for line in f:
            if line.startswith("#"): continue
            parts = line.strip().split("\t")
            if len(parts) < 9: continue
            feat  = parts[2].lower()
            attrs = parts[8].lower()
            combined = feat + " " + attrs
            if any(k.lower() in combined for k in S12_KEYWORDS):
                start  = int(parts[3]) - 1
                end    = int(parts[4])
                strand = parts[6]
                return start, end, strand
    return None

coords = parse_12S(gff_path)
if not coords:
    print(f"WARNING: no 12S feature found in {gff_path}")
    # Write empty file so downstream doesn't fail
    Path(out_path).write_text("")
    sys.exit(0)

start, end, strand = coords
rec = next(SeqIO.parse(fasta_path, "fasta"))
seq = rec.seq[start:end]
if strand == "-":
    seq = seq.reverse_complement()

print(f"12S extracted: {start+1}-{end} ({strand}) = {len(seq)} bp")

out_rec = SeqRecord(Seq(str(seq)), id=taxon_name, name=taxon_name, description="")
SeqIO.write([out_rec], out_path, "fasta")
print(f"Written → {out_path}")
