#!/usr/bin/env python3
"""m09_convert_phylip.py — Convert per-gene FASTA alignments to PHYLIP format for PAML."""
import sys, os
from Bio import AlignIO

aln_dir = sys.argv[1]
for fa in sorted(os.listdir(aln_dir)):
    if not fa.endswith('_aligned.fa'):
        continue
    gene     = fa.replace('_aligned.fa', '')
    in_path  = os.path.join(aln_dir, fa)
    out_path = os.path.join(aln_dir, f'{gene}.phy')
    aln = AlignIO.read(in_path, 'fasta')
    for rec in aln:
        rec.id = rec.id[:30]; rec.description = ''

    # Find first fully ungapped codon start, trim to codon boundaries
    from Bio.Align import MultipleSeqAlignment
    from Bio.SeqRecord import SeqRecord
    from Bio.Seq import Seq
    aln_len = aln.get_alignment_length()
    # Find first column where no sequence has a gap or N
    first_col = 0
    for i in range(aln_len):
        if all(str(r.seq[i]).upper() not in ('-', 'N') for r in aln):
            first_col = i
            break
    # Round up to codon boundary
    first_codon = first_col + ((3 - (first_col % 3)) % 3)
    # Find last fully ungapped column
    last_col = aln_len - 1
    for i in range(aln_len - 1, -1, -1):
        if all(str(r.seq[i]).upper() not in ('-', 'N') for r in aln):
            last_col = i
            break
    # Round down to codon boundary
    last_codon = first_codon + (((last_col - first_codon + 1) // 3) * 3)
    aln = aln[:, first_codon:last_codon]
    new_len = aln.get_alignment_length()
    if new_len < aln_len:
        print(f"  {gene}: trimmed to codon boundaries [{first_codon}:{last_codon}] → {new_len} bp")
    # yn00 requires strict PHYLIP: 10-char name, 2 spaces, sequence with no internal spaces
    n_seq = len(aln)
    aln_len = aln.get_alignment_length()
    with open(out_path, 'w') as phy_out:
        phy_out.write(f' {n_seq} {aln_len}\n')
        for r in aln:
            name = r.id[:10].ljust(10)
            seq  = str(r.seq).upper()
            phy_out.write(f'{name}  {seq}\n')
    print(f"  {gene}: {len(aln)} sequences, {aln.get_alignment_length()} bp → {gene}.phy")
print("PHYLIP conversion complete.")
