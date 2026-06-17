#!/usr/bin/env python3
"""m12_fetch_reference_gene.py — Fetch gene sequences from a GenBank accession range.

Generalised replacement for m12_fetch_brandley_nd1.py.
Fetches records matching an Entrez search term, extracts sequences for a
specified gene, keeps one sequence per species (longest).

Usage:
    python m12_fetch_reference_gene.py <out.fa> <email> \
        --accession-range "HM160578:HM161336[accn]" \
        --gene ND1 \
        [--key-species "Genus_species1" "Genus_species2" ...]
"""
import sys
import time
import argparse
from collections import defaultdict
from Bio import Entrez, SeqIO
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq

parser = argparse.ArgumentParser()
parser.add_argument("out_fa",              help="Output FASTA file")
parser.add_argument("email",               help="Email for NCBI Entrez")
parser.add_argument("--accession-range",   required=True,
                    help="Entrez search term e.g. 'HM160578:HM161336[accn]'")
parser.add_argument("--gene",              default="ND1",
                    help="Gene name to identify and extract (default: ND1)")
parser.add_argument("--key-species",       nargs="*", default=[],
                    help="Species names to report coverage for")
parser.add_argument("--batch-size",        type=int, default=50)
args = parser.parse_args()

Entrez.email = args.email
Entrez.tool  = "mito_pipeline"
gene         = args.gene.upper()
gene_kws     = [gene, gene.lower(), f"NADH dehydrogenase subunit {gene[2:]}" if gene.startswith("ND") else gene]

print(f"Fetching {gene} sequences from: {args.accession_range}")

h = Entrez.esearch(db="nucleotide", term=args.accession_range, retmax=800)
r = Entrez.read(h); h.close()
all_ids = r["IdList"]
print(f"  Total records found: {len(all_ids)}")
time.sleep(0.5)

# Fetch in batches
all_records = []
for i in range(0, len(all_ids), args.batch_size):
    batch = all_ids[i:i+args.batch_size]
    h2 = Entrez.efetch(db="nucleotide", id=batch, rettype="gb", retmode="text")
    for rec in SeqIO.parse(h2, "genbank"):
        all_records.append(rec)
    h2.close()
    time.sleep(0.4)
    print(f"  Fetched {min(i+args.batch_size, len(all_ids))}/{len(all_ids)}...")

print(f"  Total records fetched: {len(all_records)}")

# Filter to target gene, one per species
gene_by_species = defaultdict(list)
for rec in all_records:
    organism = rec.annotations.get("organism", "")
    if not organism:
        continue
    is_target = False
    for feat in rec.features:
        if feat.type in ("CDS", "gene", "misc_RNA"):
            feat_gene = feat.qualifiers.get("gene", [""])[0].upper()
            feat_prod = feat.qualifiers.get("product", [""])[0].upper()
            if any(kw.upper() in feat_gene or kw.upper() in feat_prod
                   for kw in gene_kws):
                is_target = True
                break
    if is_target:
        safe = organism.replace(" ", "_")
        gene_by_species[safe].append(rec)

print(f"\n{gene} found for {len(gene_by_species)} species")

output_records = []
for sp in sorted(gene_by_species.keys()):
    recs = gene_by_species[sp]
    best = max(recs, key=lambda r: len(r.seq))
    clean = SeqRecord(Seq(str(best.seq).upper()),
                      id=sp, name=sp, description="")
    output_records.append(clean)

SeqIO.write(output_records, args.out_fa, "fasta")
print(f"Written {len(output_records)} sequences → {args.out_fa}")

if args.key_species:
    print("\nKey species coverage:")
    for sp in args.key_species:
        safe   = sp.replace(" ", "_")
        status = "✔" if safe in gene_by_species else "✘"
        print(f"  {status} {sp}")
