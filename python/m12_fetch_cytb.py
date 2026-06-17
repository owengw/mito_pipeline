#!/usr/bin/env python3
"""m12_fetch_cytb.py — Fetch CYTB sequences from NCBI by accession."""
import sys
import time
from Bio import Entrez, SeqIO
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq

out_fa  = sys.argv[1]
email   = sys.argv[2]
args    = sys.argv[3:]
Entrez.email = email
Entrez.tool  = "mito_pipeline"

# Parse accession map: "Genus_species:ACCESSION:role"
accession_map = {}
for arg in args:
    parts = arg.split(":")
    if len(parts) == 3:
        taxon, accession, role = parts
        accession_map[taxon] = (accession, role)

def fetch_by_accession(accession, taxon_safe, role):
    """Fetch a sequence directly by accession number."""
    try:
        h   = Entrez.efetch(db="nucleotide", id=accession,
                            rettype="fasta", retmode="text")
        rec = next(SeqIO.parse(h, "fasta"))
        h.close()
        rec.id          = taxon_safe
        rec.name        = taxon_safe
        rec.description = role
        time.sleep(0.35)
        return rec
    except Exception as e:
        print(f"    fetch error for {accession}: {e}")
        return None

records  = []
coverage = []
for taxon_safe, (accession, role) in sorted(accession_map.items()):
    display = taxon_safe.replace("_", " ")
    print(f"  {display} ({role}) — accession {accession}")
    rec = fetch_by_accession(accession, taxon_safe, role)
    if rec:
        records.append(rec)
        print(f"    ✔ {len(rec.seq)} bp")
        coverage.append((display, role, len(rec.seq)))
    else:
        print(f"    ✘ failed")
        coverage.append((display, role, 0))

SeqIO.write(records, out_fa, "fasta")
print(f"\nFetched {len(records)}/{len(accession_map)} sequences → {out_fa}")
print("\nSummary:")
for taxon, role, length in coverage:
    print(f"  {'✔' if length else '✘'} {taxon:<35} {role:<10} {length or 'MISSING'}")
