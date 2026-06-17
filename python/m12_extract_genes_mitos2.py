#!/usr/bin/env python3
"""m12_extract_genes_mitos2.py — Extract 12S, CYTB and ND1 from MITOS2 GFF."""
import sys
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq

gff_path   = sys.argv[1]
fasta_path = sys.argv[2]
cytb_out   = sys.argv[3]
s12_out    = sys.argv[4]
nd1_out    = sys.argv[5]
taxon_name = sys.argv[6]

CYTB_KW = ["cytochrome b", "cytb", "cob", "mt-cyb"]
S12_KW  = ["12s", "rrns", "s-rrna", "small subunit", "small ribosomal"]
ND1_KW  = ["nad1", "nd1", "nadh dehydrogenase subunit 1"]

def parse_feature(gff_path, keywords):
    best = None
    with open(gff_path) as f:
        for line in f:
            if line.startswith("#"): continue
            parts = line.strip().split("\t")
            if len(parts) < 9: continue
            combined = (parts[2] + " " + parts[8]).lower()
            if any(k in combined for k in keywords):
                start  = int(parts[3]) - 1
                end    = int(parts[4])
                strand = parts[6]
                if best is None or (end - start) > (best[1] - best[0]):
                    best = (start, end, strand)
    return best

rec = next(SeqIO.parse(fasta_path, "fasta"))

for out_path, keywords, gene_name in [
    (cytb_out, CYTB_KW, "CYTB"),
    (s12_out,  S12_KW,  "12S"),
    (nd1_out,  ND1_KW,  "ND1"),
]:
    coords = parse_feature(gff_path, keywords)
    if not coords:
        print(f"WARNING: {gene_name} not found in {gff_path}")
        open(out_path, 'w').close()
        continue
    start, end, strand = coords
    seq = rec.seq[start:end]
    if strand == "-":
        seq = seq.reverse_complement()
    out_rec = SeqRecord(Seq(str(seq)), id=taxon_name,
                        name=taxon_name, description="")
    SeqIO.write([out_rec], out_path, "fasta")
    print(f"{gene_name}: {start+1}-{end} ({strand}) = {len(seq)} bp → {out_path}")
