#!/usr/bin/env python3
"""m10_split_bsp_gene.py — Split a gene alignment by population for BEAST2 BSP.

Generalised replacement for m10_split_cytb.py — works with any gene.

Usage:
    python m10_split_bsp_gene.py <gene_aln.fa> <bsp_dir> <min_pop_size> \
        <pop_regex> [gene_name]

    gene_name defaults to the stem of gene_aln.fa
"""
import sys
import os
import re
import json
from Bio import SeqIO

gene_path    = sys.argv[1]
bsp_dir      = sys.argv[2]
min_pop_size = int(sys.argv[3])
pop_regex    = sys.argv[4]
gene_name    = sys.argv[5] if len(sys.argv) > 5 else \
               os.path.basename(gene_path).replace('_aligned.fa','').replace('.fa','')

records = list(SeqIO.parse(gene_path, 'fasta'))
print(f"Total sequences: {len(records)}")

pop_records = {}
unmatched   = []
for rec in records:
    m = re.search(pop_regex, rec.id)
    if m:
        pop_records.setdefault(m.group(1), []).append(rec)
    else:
        unmatched.append(rec.id)

if unmatched:
    print(f"  WARNING: {len(unmatched)} sequences did not match pop_regex '{pop_regex}'")

included_pops = {}
excluded_pops = {}
for pop, recs in sorted(pop_records.items()):
    n = len(recs)
    if n >= min_pop_size:
        included_pops[pop] = n
        out_fa = os.path.join(bsp_dir, f'{gene_name}_{pop}.fa')
        SeqIO.write(recs, out_fa, 'fasta')
        print(f"  {pop}: n={n} → {out_fa}")
    else:
        excluded_pops[pop] = n
        print(f"  {pop}: n={n} — SKIPPED (below min_pop_size={min_pop_size})")

all_out = os.path.join(bsp_dir, f'{gene_name}_all.fa')
SeqIO.write(records, all_out, 'fasta')
print(f"  ALL: {len(records)} sequences → {all_out}")

summary_path = os.path.join(bsp_dir, f'bsp_pop_summary_{gene_name}.json')
with open(summary_path, 'w') as jf:
    json.dump({
        'gene': gene_name,
        'min_pop_size': min_pop_size,
        'all_pops':      {p: len(r) for p, r in pop_records.items()},
        'included_pops': included_pops,
        'excluded_pops': excluded_pops,
    }, jf, indent=2)

print(f"Included: {sorted(included_pops.keys())}")
if excluded_pops:
    print(f"Excluded: {excluded_pops}")
