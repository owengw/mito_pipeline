#!/usr/bin/env python3
"""m06_tree_report.py — Population-coloured HTML tree report."""

import sys, re, copy, math
from collections import defaultdict

treefile   = sys.argv[1]
outfile    = sys.argv[2]
species    = sys.argv[3]
pop_args   = sys.argv[4:]

# ── Population colour map ─────────────────────────────────────────────────────
pop_map = []   # list of (pattern, label, colour)
for pd in pop_args:
    parts = pd.split(":")
    if len(parts) == 3:
        pop_map.append((parts[0].upper(), parts[1], parts[2]))

def get_pop(name):
    for pattern, label, colour in pop_map:
        if pattern in name.upper():
            return label, colour
    return "Unknown", "#94a3b8"

# ── Newick parser ─────────────────────────────────────────────────────────────
def parse_newick(s):
    s = re.sub(r'\[&[^\]]*\]', '', s)
    s = re.sub(r'\[[^\]]*\]', '', s)
    s = s.strip().rstrip(";")
    ancestors, tree, subtree = [], {}, {}
    tree = subtree
    tokens = re.split(r'\s*(;|\(|\)|,|:)\s*', s)
    i = 0
    while i < len(tokens):
        tok = tokens[i].strip()
        if tok == '(':
            subtree['children'] = [{}]
            ancestors.append(subtree)
            subtree = subtree['children'][0]
        elif tok == ',':
            parent = ancestors[-1]
            parent['children'].append({})
            subtree = parent['children'][-1]
        elif tok == ')':
            subtree = ancestors.pop()
        elif tok == ':':
            if i + 1 < len(tokens):
                try:    subtree['length'] = float(tokens[i+1].strip())
                except: pass
                i += 1
        elif tok and tok != ';':
            if 'name' not in subtree:
                subtree['name'] = tok
        i += 1
    return tree

def all_leaves(node):
    if 'children' not in node: return [node]
    out = []
    for c in node['children']: out.extend(all_leaves(c))
    return out

def sort_tree(node):
    """Sort children by number of leaves (fewer leaves at top) for readability."""
    if 'children' not in node: return node
    for c in node['children']: sort_tree(c)
    node['children'].sort(key=lambda c: len(all_leaves(c)))
    return node

# ── Population summary ────────────────────────────────────────────────────────
with open(treefile) as f:
    newick = f.read().strip()

tree = parse_newick(newick)
sort_tree(tree)
leaves = all_leaves(tree)
n_leaves = len(leaves)

pop_counts = defaultdict(int)
for leaf in leaves:
    label, colour = get_pop(leaf.get('name', ''))
    pop_counts[label] += 1

print(f"  {n_leaves} leaves parsed")
print(f"  Population counts: {dict(pop_counts)}")

# ── SVG tree renderer ─────────────────────────────────────────────────────────
def render_svg(tree, width=1100, leaf_h=10):
    leaves    = all_leaves(tree)
    n         = len(leaves)
    height    = max(600, n * leaf_h + 80)
    ml, mr, mt = 20, 220, 40

    def max_depth(node, d=0):
        bl = node.get('length', 0.01)
        if 'children' not in node: return d + bl
        return max(max_depth(c, d + bl) for c in node['children'])

    max_d  = max_depth(tree) or 1.0
    draw_w = width - ml - mr

    # Assign y to leaves
    leaf_list = []
    def collect(node):
        if 'children' not in node: leaf_list.append(node)
        else:
            for c in node['children']: collect(c)
    collect(tree)

    leaf_y = {id(l): mt + i * leaf_h + leaf_h / 2 for i, l in enumerate(leaf_list)}
    nx_map, ny_map = {}, {}

    def compute(node, x=0):
        bl = node.get('length', 0.01) if node is not tree else 0
        nx = x + (bl / max_d) * draw_w + ml
        if 'children' not in node:
            ny = leaf_y[id(node)]
        else:
            child_ys = []
            for c in node['children']:
                compute(c, nx - ml)
                child_ys.append(ny_map[id(c)])
            ny = sum(child_ys) / len(child_ys)
        nx_map[id(node)] = nx
        ny_map[id(node)] = ny

    compute(tree, 0)

    lines = []

    def draw(node):
        nx = nx_map[id(node)]
        ny = ny_map[id(node)]
        _, colour = get_pop(node.get('name', ''))

        if 'children' not in node:
            # Leaf label
            label = node.get('name', '').replace('_mito', '').replace('_', ' ')
            lines.append(
                f'<text x="{nx+5:.1f}" y="{ny+3:.1f}" '
                f'font-size="7" fill="{colour}">{label}</text>')
            lines.append(
                f'<circle cx="{nx:.1f}" cy="{ny:.1f}" r="2.5" '
                f'fill="{colour}" stroke="none"/>')
        else:
            child_ys = [ny_map[id(c)] for c in node['children']]
            # Vertical connector
            lines.append(
                f'<line x1="{nx:.1f}" y1="{min(child_ys):.1f}" '
                f'x2="{nx:.1f}" y2="{max(child_ys):.1f}" '
                f'stroke="#1e3a5f" stroke-width="0.8"/>')
            # Bootstrap — IQ-TREE with -alrt outputs "SH-aLRT/UFBoot" at nodes
            bs_raw = node.get('name', '')
            try:
                # Handle "alrt/ufboot" format or plain ufboot
                if '/' in bs_raw:
                    alrt, ufb = [float(x) for x in bs_raw.split('/')]
                    # Dual threshold: UFBoot>=95 AND SH-aLRT>=80 = well-supported
                    if ufb >= 95 and alrt >= 80:   bscol = "#fbbf24"
                    elif ufb >= 70 and alrt >= 80: bscol = "#475569"
                    else:                           bscol = None
                    bs_label = f"{ufb:.0f}"
                else:
                    bs = float(bs_raw)
                    if bs >= 95:   bscol = "#fbbf24"
                    elif bs >= 70: bscol = "#475569"
                    else:          bscol = None
                    bs_label = f"{bs:.0f}"
                if bscol:
                    lines.append(
                        f'<text x="{nx+2:.1f}" y="{ny-2:.1f}" '
                        f'font-size="5.5" fill="{bscol}">{bs_label}</text>')
            except (ValueError, TypeError):
                pass
            for c in node['children']:
                draw(c)

        # Horizontal branch
        if node is not tree:
            px = nx - ((node.get('length', 0.01) / max_d) * draw_w)
            lines.append(
                f'<line x1="{px:.1f}" y1="{ny:.1f}" '
                f'x2="{nx:.1f}" y2="{ny:.1f}" '
                f'stroke="#1e3a5f" stroke-width="0.8"/>')

    draw(tree)

    # Scale bar (0.01 subs/site)
    sb_len = (0.01 / max_d) * draw_w
    sb_y   = height - 18
    lines.append(f'<line x1="{ml}" y1="{sb_y}" x2="{ml+sb_len:.1f}" y2="{sb_y}" '
                 f'stroke="#475569" stroke-width="1.2"/>')
    lines.append(f'<text x="{ml}" y="{sb_y-4}" font-size="8" fill="#475569">0.01 subs/site</text>')

    return (f'<svg viewBox="0 0 {width} {height}" '
            f'style="width:100%;display:block" '
            f'xmlns="http://www.w3.org/2000/svg">'
            f'<rect width="{width}" height="{height}" fill="#0a1628"/>'
            + "".join(lines) + "</svg>")

svg = render_svg(tree)

# ── Legend ────────────────────────────────────────────────────────────────────
legend_html = ""
for pattern, label, colour in pop_map:
    n = pop_counts.get(label, 0)
    legend_html += (
        f'<span style="display:inline-flex;align-items:center;gap:5px;margin:3px 12px 3px 0">'
        f'<span style="width:10px;height:10px;border-radius:50%;background:{colour};flex-shrink:0"></span>'
        f'<span style="color:#94a3b8;font-size:11px">{label} (n={n})</span></span>'
    )
# Unknown
n_unk = pop_counts.get("Unknown", 0)
if n_unk:
    legend_html += (
        f'<span style="display:inline-flex;align-items:center;gap:5px;margin:3px 12px 3px 0">'
        f'<span style="width:10px;height:10px;border-radius:50%;background:#94a3b8;flex-shrink:0"></span>'
        f'<span style="color:#94a3b8;font-size:11px">Unknown (n={n_unk})</span></span>'
    )

html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<title>Intraspecific tree — {species}</title>
<style>
  * {{ box-sizing:border-box; margin:0; padding:0 }}
  body {{ background:#0f172a; color:#e2e8f0;
          font-family:'Courier New',monospace; padding:20px }}
  h1   {{ color:#f97316; font-size:18px; letter-spacing:1px; margin-bottom:4px }}
  .subtitle {{ color:#475569; font-size:11px; margin-bottom:12px }}
  .legend   {{ margin-bottom:10px; line-height:2 }}
  .bs-note  {{ font-size:11px; color:#94a3b8; margin-bottom:10px }}
  .tree-wrap {{ background:#0a1628; border:1px solid #1e293b;
                border-radius:8px; overflow:auto; max-height:88vh; padding:8px }}
  .card {{ background:#0a1628; border:1px solid #1e293b; border-radius:8px;
            padding:14px; margin-top:14px }}
  ul   {{ padding-left:18px; color:#94a3b8; font-size:12px; line-height:1.8 }}
  li b {{ color:#e2e8f0 }}
</style>
</head>
<body>
<h1>Intraspecific tree — {species}</h1>
<p class="subtitle">Whole mitogenome · IQ-TREE ML · best-fit model · 1000 UFBoot + 1000 SH-aLRT · {n_leaves} samples</p>

<div class="legend">{legend_html}</div>
<p class="bs-note">Node support (UFBoot/SH-aLRT dual threshold): <span style="color:#fbbf24">yellow UFBoot≥95 + SH-aLRT≥80</span> · <span style="color:#475569">grey UFBoot≥70 + SH-aLRT≥80</span> · hidden otherwise. Scroll vertically to navigate.</p>

<div class="tree-wrap">{svg}</div>

<div class="card">
  <ul>
    <li><b>Input:</b> Whole-mitogenome MAFFT alignment of all {n_leaves} samples</li>
    <li><b>Model:</b> Best-fit model selected by ModelTest (IQ-TREE -m TEST); typically GTR+G for vertebrate mitogenomes</li>
    <li><b>Bootstrap:</b> 1000 ultrafast bootstrap replicates (UFBoot) + 1000 SH-aLRT replicates for robust node support</li>
    <li><b>Node support:</b> Shown where UFBoot ≥70 AND SH-aLRT ≥80 (dual threshold reduces false positives common with UFBoot alone)</li>
    <li><b>Tip colours:</b> Population assignment based on sample ID prefix</li>
    <li><b>Population structure</b> is explored in detail in the D-loop haplotype network</li>
  </ul>
</div>
</body>
</html>"""

with open(outfile, "w") as f:
    f.write(html)
print(f"  Report written → {outfile}")