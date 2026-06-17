#!/usr/bin/env python3
"""m09_parse_results.py — Parse yn00 and codeml output files into summary TSVs."""
import sys, os, re, csv, json

yn00_dir   = sys.argv[1]
codeml_dir = sys.argv[2]
out_dir    = sys.argv[3]

pop_size_file = os.path.join(codeml_dir, "pop_sizes.json")
pop_sizes, excluded_pops = {}, {}
if os.path.exists(pop_size_file):
    with open(pop_size_file) as f:
        d = json.load(f)
        pop_sizes     = d.get('all_pops', {})
        excluded_pops = d.get('excluded_pops', {})

# yn00
yn00_rows = []
for gene in sorted(os.listdir(yn00_dir)):
    result_file = os.path.join(yn00_dir, gene, 'yn00_results.txt')
    if not os.path.exists(result_file): continue
    with open(result_file) as f: content = f.read()
    dn_vals, ds_vals, omega_vals = [], [], []
    for line in content.split('\n'):
        parts = line.split()
        if len(parts) >= 7:
            try:
                ds = float(parts[4]); dn = float(parts[5]); omega = float(parts[6])
                if 0 <= omega <= 99 and ds >= 0:
                    dn_vals.append(dn); ds_vals.append(ds); omega_vals.append(omega)
            except (ValueError, IndexError): pass
    if omega_vals:
        yn00_rows.append({'gene': gene, 'n_pairs': len(omega_vals),
            'mean_dN': f"{sum(dn_vals)/len(dn_vals):.6f}",
            'mean_dS': f"{sum(ds_vals)/len(ds_vals):.6f}",
            'mean_dNdS': f"{sum(omega_vals)/len(omega_vals):.6f}",
            'min_dNdS': f"{min(omega_vals):.6f}",
            'max_dNdS': f"{max(omega_vals):.6f}"})

with open(os.path.join(out_dir, 'yn00_summary.tsv'), 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=['gene','n_pairs','mean_dN','mean_dS',
                                       'mean_dNdS','min_dNdS','max_dNdS'], delimiter='\t')
    w.writeheader(); w.writerows(yn00_rows)
print(f"yn00 summary written.")

# codeml
def parse_lnl(path):
    if not os.path.exists(path): return None
    with open(path) as f:
        for line in f:
            m = re.search(r'lnL\s*\([^)]+\)\s*=\s*([-\d.]+)', line)
            if m: return float(m.group(1))
    return None

def parse_omega(path):
    if not os.path.exists(path): return None, None
    with open(path) as f:
        for line in f:
            m = re.search(r'w \(dN/dS\) for branches:\s*([\d.]+)\s+([\d.]+)', line)
            if m: return float(m.group(1)), float(m.group(2))
    return None, None

codeml_rows = []
for gene in sorted(os.listdir(codeml_dir)):
    gene_dir = os.path.join(codeml_dir, gene)
    if not os.path.isdir(gene_dir): continue
    null_lnl = parse_lnl(os.path.join(gene_dir, 'null', 'codeml_null.txt'))
    if null_lnl is None: continue
    for pop_dir in sorted(os.listdir(gene_dir)):
        if pop_dir == 'null': continue
        pop_path = os.path.join(gene_dir, pop_dir)
        if not os.path.isdir(pop_path): continue
        alt_lnl    = parse_lnl(os.path.join(pop_path, 'codeml_branch.txt'))
        bg_w, fg_w = parse_omega(os.path.join(pop_path, 'codeml_branch.txt'))
        if alt_lnl is None: continue
        lrt = 2 * (alt_lnl - null_lnl)
        codeml_rows.append({
            'gene': gene, 'population': pop_dir,
            'n_samples': pop_sizes.get(pop_dir, 'NA'),
            'lnL_null': f"{null_lnl:.4f}", 'lnL_branch': f"{alt_lnl:.4f}",
            'LRT': f"{lrt:.4f}", 'p<0.05': "YES" if lrt > 3.841 else "no",
            'omega_background': f"{bg_w:.4f}" if bg_w is not None else 'NA',
            'omega_foreground': f"{fg_w:.4f}" if fg_w is not None else 'NA'})

if excluded_pops:
    with open(os.path.join(out_dir, 'codeml_excluded_pops.tsv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=['population','n_samples','reason'], delimiter='\t')
        w.writeheader()
        for pop, n in sorted(excluded_pops.items()):
            w.writerow({'population': pop, 'n_samples': n,
                        'reason': 'below min_pop_size threshold'})
    print(f"Excluded populations written.")

with open(os.path.join(out_dir, 'codeml_branch_summary.tsv'), 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=['gene','population','n_samples','lnL_null',
                                       'lnL_branch','LRT','p<0.05',
                                       'omega_background','omega_foreground'], delimiter='\t')
    w.writeheader(); w.writerows(codeml_rows)
print(f"codeml summary written.")
