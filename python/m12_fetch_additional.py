#!/usr/bin/env python3
"""m12_fetch_additional.py — Fetch any missing North American Plestiodon sequences.

Searches NCBI for species not already in the GenBank FASTAs and appends them.
Only adds sequences not already present — safe to re-run.
"""
import sys
import time
import re
from Bio import Entrez, SeqIO
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq

cytb_fa = sys.argv[1]
s12_fa  = sys.argv[2]
email   = sys.argv[3]

Entrez.email = email
Entrez.tool  = "mito_pipeline"

# Species to try fetching, with gene and size range
# Format: (species, gene_keyword, min_len, max_len, output_fasta)
TARGETS = [
    # CYTB targets
    ("Plestiodon inexpectatus", "cytochrome b",  800, 1400, cytb_fa),
    ("Plestiodon tetragrammus", "cytochrome b",  800, 1400, cytb_fa),
    # 12S targets
    ("Plestiodon tetragrammus", "12S ribosomal", 400, 1200, s12_fa),
]

def already_present(fasta_path, taxon):
    """Check if taxon already in FASTA."""
    safe = taxon.replace(" ", "_")
    try:
        for rec in SeqIO.parse(fasta_path, "fasta"):
            if safe.lower() in rec.id.lower():
                return True
    except Exception:
        pass
    return False

def fetch_sequence(taxon, gene_kw, min_len, max_len):
    """Fetch best sequence from NCBI for taxon + gene."""
    query = (f'"{taxon}"[Organism] AND {gene_kw}[Title] '
             f'AND {min_len}:{max_len}[SLEN]')
    try:
        h = Entrez.esearch(db="nucleotide", term=query,
                           retmax=5, sort="relevance")
        r = Entrez.read(h); h.close(); time.sleep(0.35)
        if not r["IdList"]:
            return None
        # Fetch the best (closest to expected length)
        best = None
        for uid in r["IdList"][:3]:
            h2  = Entrez.efetch(db="nucleotide", id=uid,
                                rettype="fasta", retmode="text")
            rec = next(SeqIO.parse(h2, "fasta")); h2.close()
            time.sleep(0.35)
            if min_len <= len(rec.seq) <= max_len:
                if best is None or abs(len(rec.seq) - (min_len+max_len)//2) < \
                                   abs(len(best.seq) - (min_len+max_len)//2):
                    best = rec
        return best
    except Exception as e:
        print(f"  WARNING: fetch failed for {taxon}: {e}")
        return None

print("Fetching additional North American species from NCBI...")

for taxon, gene_kw, min_len, max_len, out_fa in TARGETS:
    safe = taxon.replace(" ", "_")
    gene_short = "CYTB" if "cyto" in gene_kw.lower() else "12S"

    if already_present(out_fa, taxon):
        print(f"  ✔ {taxon} ({gene_short}) — already present")
        continue

    print(f"  Fetching {taxon} ({gene_short})...")
    rec = fetch_sequence(taxon, gene_kw, min_len, max_len)
    if rec:
        rec.id          = safe
        rec.name        = safe
        rec.description = "ingroup"
        # Append to existing FASTA
        with open(out_fa, "a") as f:
            SeqIO.write([rec], f, "fasta")
        print(f"    ✔ Added {len(rec.seq)} bp ({rec.id})")
    else:
        print(f"    ✘ Not found")

print("Done.")
