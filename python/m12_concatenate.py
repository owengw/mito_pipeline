#!/usr/bin/env python3
"""m12_concatenate.py — Concatenate gene alignments for partitioned phylogenetics.

Accepts 2 or 3 gene alignments. Drops taxa present only in 12S (poor signal).
Writes a RAxML-style partition file for IQ-TREE.

Usage:
    python m12_concatenate.py <gene1.fa> <gene2.fa> [<gene3.fa>] <out.fa> <partitions.txt> \
        [--focal-taxon Genus_species] [--gene-names CYTB 12S ND1]

The focal taxon is placed first in the output alignment.
"""
import sys
import argparse
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq

parser = argparse.ArgumentParser()
parser.add_argument("alignments", nargs="+",
                    help="2 or 3 aligned FASTA files followed by output FASTA and partition file")
parser.add_argument("--focal-taxon", default="",
                    help="Taxon name to place first in output (e.g. your focal species)")
parser.add_argument("--gene-names",  nargs="+", default=[],
                    help="Names for each gene partition (default: gene1, gene2, ...)")
args = parser.parse_args()

# Last two positional args are output files; rest are input alignments
if len(args.alignments) < 4:
    sys.exit("ERROR: provide at least 2 alignment FASTAs, output FASTA, and partition file")

out_fa    = args.alignments[-2]
part_file = args.alignments[-1]
aln_files = args.alignments[:-2]

gene_names = args.gene_names if args.gene_names else \
             [f"gene{i+1}" for i in range(len(aln_files))]
if len(gene_names) < len(aln_files):
    gene_names += [f"gene{i+1}" for i in range(len(gene_names), len(aln_files))]

def load_aln(path):
    try:
        return {r.id: str(r.seq) for r in SeqIO.parse(path, "fasta")}
    except Exception as e:
        print(f"WARNING: could not load {path}: {e}")
        return {}

alns     = [load_aln(f) for f in aln_files]
aln_lens = [len(next(iter(a.values()))) if a else 0 for a in alns]
total    = sum(aln_lens)

print(f"Gene lengths: {' '.join(f'{n}={l}' for n,l in zip(gene_names, aln_lens))} total={total}")

# Union of all taxa
all_taxa = sorted(set().union(*[set(a.keys()) for a in alns]))

# Focal taxon first
if args.focal_taxon and args.focal_taxon in all_taxa:
    all_taxa = [args.focal_taxon] + [t for t in all_taxa if t != args.focal_taxon]

# Inclusion rule: keep if has at least one high-signal gene (not 12S alone)
# Identify 12S-only taxa by checking which alignments they appear in
high_signal_genes = [i for i, n in enumerate(gene_names)
                     if n.upper() not in ("12S", "RRNS", "S-RRNA")]
low_signal_only   = [i for i, n in enumerate(gene_names)
                     if n.upper() in ("12S", "RRNS", "S-RRNA")]

records  = []
dropped  = []
missing_report = {}

for taxon in all_taxa:
    seqs_by_gene = [a.get(taxon, "N" * aln_lens[i]) for i, a in enumerate(alns)]
    concat       = "".join(seqs_by_gene)
    genes_present = [gene_names[i] for i, a in enumerate(alns) if taxon in a]
    missing_report[taxon] = genes_present

    # Drop if only present in low-signal genes (e.g. 12S only)
    has_high_signal = any(taxon in alns[i] for i in high_signal_genes) \
                      if high_signal_genes else True
    if not has_high_signal and not all(taxon in alns[i] for i in range(len(alns))):
        dropped.append((taxon, genes_present))
    else:
        records.append(SeqRecord(Seq(concat), id=taxon, name=taxon, description=""))

if dropped:
    print(f"\nDropped {len(dropped)} taxa (low-signal genes only):")
    for tid, genes in sorted(dropped):
        print(f"  {tid:<45} genes={genes}")

print(f"\nRetained {len(records)} taxa:")
for r in records:
    genes = missing_report[r.id]
    pct_n = 100 * str(r.seq).upper().count("N") / len(r.seq)
    print(f"  {r.id:<45} genes={genes} missing={pct_n:.0f}%")

SeqIO.write(records, out_fa, "fasta")

# RAxML-style partition file
with open(part_file, "w") as f:
    pos = 1
    for name, length in zip(gene_names, aln_lens):
        if length:
            f.write(f"DNA, {name} = {pos}-{pos+length-1}\n")
            pos += length

print(f"\nPartition file → {part_file}")
print(f"Concat FASTA   → {out_fa}")
