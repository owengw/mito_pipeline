#!/usr/bin/env python3
"""m12_fetch_brandley_nd1.py — Fetch ND1 sequences from Brandley et al. 2011
GenBank accessions HM160578-HM161336.

Fetches one ND1 sequence per species (longest/best), writes to a FASTA.
These can be used as a third partition in the placement tree to expand
taxon sampling beyond what CYTB/12S alone provides.

Usage:
    python m12_fetch_brandley_nd1.py output_nd1.fa bi4og@sheffield.ac.uk
"""
import sys
import time
import re
from collections import defaultdict
from Bio import Entrez, SeqIO
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq

out_fa = sys.argv[1]
email  = sys.argv[2]

Entrez.email = email
Entrez.tool  = "mito_pipeline"

print("Fetching Brandley et al. 2011 ND1 sequences (HM160578-HM161336)...")

# Search the full accession range
h = Entrez.esearch(db="nucleotide",
                   term="HM160578:HM161336[accn]",
                   retmax=800)
r = Entrez.read(h); h.close()
all_ids = r["IdList"]
print(f"  Total records: {len(all_ids)}")
time.sleep(0.5)

# Fetch all in batches of 50
batch_size = 50
all_records = []
for i in range(0, len(all_ids), batch_size):
    batch = all_ids[i:i+batch_size]
    h2 = Entrez.efetch(db="nucleotide", id=batch,
                       rettype="gb", retmode="text")
    for rec in SeqIO.parse(h2, "genbank"):
        all_records.append(rec)
    h2.close()
    time.sleep(0.4)
    print(f"  Fetched {min(i+batch_size, len(all_ids))}/{len(all_ids)}...")

print(f"  Total records fetched: {len(all_records)}")

# Filter to ND1 only and get best per species
nd1_by_species = defaultdict(list)

for rec in all_records:
    organism = rec.annotations.get("organism", "")
    if not organism:
        continue
    # Check if this is an ND1 record
    is_nd1 = False
    for feat in rec.features:
        if feat.type in ("CDS", "gene"):
            gene = feat.qualifiers.get("gene", [""])[0].upper()
            prod = feat.qualifiers.get("product", [""])[0].upper()
            if "ND1" in gene or "NADH DEHYDROGENASE SUBUNIT 1" in prod:
                is_nd1 = True
                break
    if is_nd1:
        safe = organism.replace(" ", "_")
        nd1_by_species[safe].append(rec)

print(f"\nND1 sequences found for {len(nd1_by_species)} species:")
for sp in sorted(nd1_by_species.keys()):
    recs = nd1_by_species[sp]
    print(f"  {sp}: {len(recs)} sequences")

# Keep one per species — longest
output_records = []
for sp in sorted(nd1_by_species.keys()):
    recs = nd1_by_species[sp]
    best = max(recs, key=lambda r: len(r.seq))
    clean = SeqRecord(
        Seq(str(best.seq).upper()),
        id=sp, name=sp, description=""
    )
    output_records.append(clean)

SeqIO.write(output_records, out_fa, "fasta")
print(f"\nWritten {len(output_records)} ND1 sequences → {out_fa}")

# Report which key North American species we now have
NA_SPECIES = [
    "Plestiodon_longirostris", "Plestiodon_egregius", "Plestiodon_reynoldsi",
    "Plestiodon_fasciatus", "Plestiodon_laticeps", "Plestiodon_inexpectatus",
    "Plestiodon_gilberti", "Plestiodon_skiltonianus", "Plestiodon_multivirgatus",
    "Plestiodon_septentrionalis", "Plestiodon_anthracinus",
    "Plestiodon_lynxe", "Plestiodon_sumichrasti", "Plestiodon_dugesii",
]
print("\nKey species coverage:")
for sp in NA_SPECIES:
    status = "✔" if sp in nd1_by_species else "✘"
    print(f"  {status} {sp.replace('_', ' ')}")
