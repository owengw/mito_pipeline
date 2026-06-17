#!/usr/bin/env python3
"""m09_prep_trees.py — Prepare population-labelled trees for codeml branch model."""
import sys, os, re, json

treefile     = sys.argv[1]
codeml_dir   = sys.argv[2]
min_pop_size = int(sys.argv[3])

def get_pop(name):
    m = re.search(r'-([A-Z]+)\d', name)
    return m.group(1) if m else "Unknown"

with open(treefile) as f:
    tree_str = f.read().strip()

pop_counts = {}
for name in re.findall(r'[A-Za-z0-9_\-]+(?=[:,()\s])', tree_str):
    if '-' in name:
        pop = get_pop(name)
        if pop != "Unknown":
            pop_counts[pop] = pop_counts.get(pop, 0) + 1

print(f"Population sample counts: {pop_counts}")

included = {p: n for p, n in pop_counts.items() if n >= min_pop_size}
excluded = {p: n for p, n in pop_counts.items() if n < min_pop_size}

if excluded:
    print(f"WARNING: Skipping branch model for populations with n < {min_pop_size}: {excluded}")
print(f"Included for branch model: {included}")

with open(os.path.join(codeml_dir, "pop_sizes.json"), 'w') as f:
    json.dump({'min_pop_size': min_pop_size, 'all_pops': pop_counts,
               'included_pops': included, 'excluded_pops': excluded}, f, indent=2)

for focal_pop in sorted(included.keys()):
    labelled = re.sub(
        r'[A-Za-z0-9_\-]+-[A-Z]+\d+[A-Za-z0-9_\-]*',
        lambda m: m.group(0) + ' #1' if get_pop(m.group(0)) == focal_pop else m.group(0),
        tree_str
    )
    out_tree = os.path.join(codeml_dir, f"tree_{focal_pop}.nwk")
    with open(out_tree, 'w') as f:
        f.write(labelled + '\n')
    print(f"  Written: tree_{focal_pop}.nwk  (n={included[focal_pop]})")

with open(os.path.join(codeml_dir, "tree_null.nwk"), 'w') as f:
    f.write(tree_str + '\n')
print("  Written: tree_null.nwk")
