#!/usr/bin/env python3
"""m08_extract_genes.py — Extract per-gene CDS from individual mitogenomes using MitoZ GBF coordinates."""
import sys
import os
import re
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

gbf_path     = sys.argv[1]
cons_dir     = sys.argv[2]
aln_dir      = sys.argv[3]
genetic_code = int(sys.argv[4])

# ── Parse CDS coordinates from GBF ───────────────────────────────────────────
genes = {}
with open(gbf_path) as f:
    current_gene = None
    for line in f:
        m_cds  = re.match(r'\s+CDS\s+(?:complement\()?(\d+)\.\.(\d+)\)?', line)
        m_gene = re.match(r'\s+/gene="([^"]+)"', line)
        if m_cds:
            start  = int(m_cds.group(1)) - 1
            end    = int(m_cds.group(2))
            strand = -1 if 'complement' in line else 1
            current_gene = {'start': start, 'end': end, 'strand': strand}
        elif m_gene and current_gene is not None:
            gene_name = m_gene.group(1)
            if gene_name not in genes:
                genes[gene_name] = current_gene
            current_gene = None

print(f"  CDS genes parsed: {list(genes.keys())}")

# ── Load individual consensus FASTAs ─────────────────────────────────────────
fa_files = sorted([f for f in os.listdir(cons_dir) if f.endswith('_mito.fa')])
print(f"  Individual FASTAs found: {len(fa_files)}")

seqs = {}
for fa in fa_files:
    sample = fa.replace('_mito.fa', '')
    rec = next(SeqIO.parse(os.path.join(cons_dir, fa), 'fasta'))
    seqs[sample] = str(rec.seq)

# ── Extract per-gene sequences ────────────────────────────────────────────────
for gene, coords in genes.items():
    start, end, strand = coords['start'], coords['end'], coords['strand']
    records = []
    for sample, full_seq in seqs.items():
        subseq = full_seq[start:end]
        if strand == -1:
            subseq = str(Seq(subseq).reverse_complement())
        records.append(SeqRecord(Seq(subseq), id=sample, description=''))

    out_fa = os.path.join(aln_dir, f'{gene}_unaligned.fa')
    SeqIO.write(records, out_fa, 'fasta')
    print(f"  {gene}: {end - start} bp, {len(records)} sequences")

print("  Gene extraction complete.")