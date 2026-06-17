#!/usr/bin/env python3
"""m12_assemble_gene.py — Combine gene FASTAs and deduplicate to one per species.

Usage:
    python m12_assemble_gene.py <genbank.fa> <focal.fa> <comparative.fa> \
        <out.fa> <gene_name> [--focal-taxon Genus_species]

Arguments:
    genbank.fa      Comparative sequences from GenBank (may be empty)
    focal.fa        Focal species consensus sequence
    comparative.fa  Comparative genome-derived sequence (may be empty)
    out.fa          Output FASTA
    gene_name       Gene name for log output
    --focal-taxon   Taxon name to place first (default: auto-detected as longest match)
"""
import sys
import os
import re
import argparse
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq

parser = argparse.ArgumentParser()
parser.add_argument("genbank_fa")
parser.add_argument("focal_fa")
parser.add_argument("comparative_fa")
parser.add_argument("out_fa")
parser.add_argument("gene_name")
parser.add_argument("--focal-taxon", default="",
                    help="Taxon name to sort first in output")
args = parser.parse_args()

def taxon_from_id(seq_id):
    """Strip accession suffix to get species name."""
    clean = re.sub(r'_[A-Z]{1,2}\d+\.\d+$', '', seq_id)
    clean = re.sub(r'_\d+$', '', clean)
    return clean

best = {}

def add_records(path):
    if not path or not os.path.exists(path):
        return
    try:
        for rec in SeqIO.parse(path, "fasta"):
            seq_clean = str(rec.seq).replace("-", "")
            if len(seq_clean) < 100:
                continue
            taxon = taxon_from_id(rec.id)
            rec_clean = SeqRecord(Seq(seq_clean), id=taxon,
                                  name=taxon, description="")
            if taxon not in best or len(seq_clean) > len(str(best[taxon].seq)):
                best[taxon] = rec_clean
    except Exception as e:
        print(f"  WARNING: could not read {path}: {e}")

add_records(args.genbank_fa)
add_records(args.focal_fa)
add_records(args.comparative_fa)

# Focal taxon first, then alphabetical
focal = args.focal_taxon
records = []
if focal and focal in best:
    records.append(best.pop(focal))
for taxon in sorted(best.keys()):
    records.append(best[taxon])

SeqIO.write(records, args.out_fa, "fasta")
print(f"{args.gene_name}: {len(records)} taxa → {args.out_fa}")
for r in records:
    print(f"  {r.id:<45} {len(r.seq)} bp")
