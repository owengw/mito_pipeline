#!/usr/bin/env python3
# =============================================================================
# make_dloop_report.py — D-loop haplotype network + NJ tree HTML report
#
# Generates an interactive HTML report containing:
#   Tab 1: TCS-style haplotype network (all populations, colour-coded)
#   Tab 2: Unrooted NJ tree coloured by population
#
# Usage:
#   python3 make_dloop_report.py \
#       --aligned dloop_aligned.fa \
#       --treefile dloop_nj.treefile \
#       --output dloop_report.html \
#       --pop-defs SI:SI:#3b82f6 NS:NS:#22c55e CAI:CAI:#f97316 SB:SB:#a855f7
# =============================================================================

import argparse
import copy
import math
import re
import sys
from collections import defaultdict, Counter
from Bio import SeqIO

parser = argparse.ArgumentParser()
parser.add_argument("--aligned",  required=True)
parser.add_argument("--treefile", required=True)
parser.add_argument("--output",   required=True)
parser.add_argument("--pop-defs", nargs="+", default=[])
args = parser.parse_args()

# ── Population colour map ─────────────────────────────────────────────────────
pop_colours = {}
pop_patterns = []
for pd in args.pop_defs:
    parts = pd.split(":")
    if len(parts) >= 2:
        pattern = parts[0]
        pop     = parts[1]
        colour  = parts[2] if len(parts) > 2 else "#94a3b8"
        pop_colours[pop] = colour
        pop_patterns.append((pattern, pop, colour))

def get_pop(sample_id):
    sid = sample_id.split("|")[1] if "|" in sample_id else sample_id
    for pattern, pop, colour in pop_patterns:
        if pattern.upper() in sample_id.upper():
            return pop, colour
    return "UNK", "#94a3b8"

# ── Load aligned sequences ────────────────────────────────────────────────────
records = list(SeqIO.parse(args.aligned, "fasta"))
print(f"Loaded {len(records)} aligned sequences")

# ── Build haplotypes ──────────────────────────────────────────────────────────
# Group identical sequences; track which populations carry each haplotype
hap_seqs  = {}   # hap_id -> sequence string
hap_pops  = defaultdict(lambda: defaultdict(int))  # hap_id -> {pop: count}
seq_to_hap = {}

hap_counter = 0
for rec in records:
    seq = str(rec.seq).upper()
    pop, colour = get_pop(rec.id)
    if seq not in seq_to_hap:
        hap_counter += 1
        hid = f"H{hap_counter}"
        seq_to_hap[seq] = hid
        hap_seqs[hid]   = seq
    hid = seq_to_hap[seq]
    hap_pops[hid][pop] += 1

print(f"Unique haplotypes: {hap_counter}")

# ── Population-level median network ──────────────────────────────────────────
# Rather than showing all 160+ individual haplotypes (unreadable),
# compute a population-level network:
#   - One node per population
#   - Node size proportional to sample count
#   - Edge weight = mean pairwise distance between populations
#   - Edge label = mean number of mutations

def hamming(s1, s2):
    """Count pairwise differences (ignoring gaps and Ns)."""
    diffs = 0
    compared = 0
    for a, b in zip(s1, s2):
        if a in "-N" or b in "-N":
            continue
        compared += 1
        if a != b:
            diffs += 1
    return diffs, compared

# Group sequences by population
pop_seqs = defaultdict(list)
for rec in records:
    pop, colour = get_pop(rec.id)
    pop_seqs[pop].append(str(rec.seq).upper())

# Compute mean pairwise distance between all pairs of populations
pops = sorted(p for p in pop_seqs if p != "UNK")
pop_counts = {p: len(pop_seqs[p]) for p in pops}

pop_distances = {}  # (p1, p2) -> mean distance
for i, p1 in enumerate(pops):
    for j, p2 in enumerate(pops):
        if i >= j:
            continue
        dists = []
        for s1 in pop_seqs[p1]:
            for s2 in pop_seqs[p2]:
                d, _ = hamming(s1, s2)
                dists.append(d)
        mean_d = sum(dists) / len(dists) if dists else 0
        pop_distances[(p1, p2)] = round(mean_d, 1)
        pop_distances[(p2, p1)] = round(mean_d, 1)

# Also compute within-population diversity
pop_within = {}
for p in pops:
    seqs = pop_seqs[p]
    if len(seqs) < 2:
        pop_within[p] = 0.0
        continue
    dists = []
    for i in range(len(seqs)):
        for j in range(i+1, len(seqs)):
            d, _ = hamming(seqs[i], seqs[j])
            dists.append(d)
    pop_within[p] = round(sum(dists) / len(dists), 1) if dists else 0.0

print(f"Population network: {len(pops)} populations")
for p in pops:
    print(f"  {p}: n={pop_counts[p]}, within-diversity={pop_within[p]:.1f}")

# ── Layout population network ─────────────────────────────────────────────────
def layout_pop_network(pops, distances, width=600, height=500):
    """Place population nodes using force-directed layout."""
    import random
    random.seed(42)

    if len(pops) == 0:
        return {}
    if len(pops) == 1:
        return {pops[0]: [width//2, height//2]}

    pos = {p: [random.uniform(150, width-150),
               random.uniform(150, height-150)] for p in pops}

    k = math.sqrt((width * height) / len(pops)) * 0.8

    for iteration in range(300):
        disp = {p: [0.0, 0.0] for p in pops}

        # Repulsive forces
        for i, p1 in enumerate(pops):
            for j, p2 in enumerate(pops):
                if i >= j:
                    continue
                dx = pos[p1][0] - pos[p2][0]
                dy = pos[p1][1] - pos[p2][1]
                d  = max(math.sqrt(dx*dx + dy*dy), 1.0)
                fr = (k * k) / d
                disp[p1][0] += (dx/d) * fr
                disp[p1][1] += (dy/d) * fr
                disp[p2][0] -= (dx/d) * fr
                disp[p2][1] -= (dy/d) * fr

        # Attractive forces (weighted by distance — closer pops attract more)
        for i, p1 in enumerate(pops):
            for j, p2 in enumerate(pops):
                if i >= j:
                    continue
                dist_val = distances.get((p1, p2), 999)
                dx = pos[p1][0] - pos[p2][0]
                dy = pos[p1][1] - pos[p2][1]
                d  = max(math.sqrt(dx*dx + dy*dy), 1.0)
                # Attraction inversely proportional to genetic distance
                fa = (d * d) / (k * (1 + dist_val * 0.1))
                disp[p1][0] -= (dx/d) * fa
                disp[p1][1] -= (dy/d) * fa
                disp[p2][0] += (dx/d) * fa
                disp[p2][1] += (dy/d) * fa

        temp = k * (1 - iteration / 300)
        for p in pops:
            d  = max(math.sqrt(disp[p][0]**2 + disp[p][1]**2), 0.01)
            mv = min(d, temp) * 0.1
            pos[p][0] = max(80, min(width-80,  pos[p][0] + (disp[p][0]/d) * mv))
            pos[p][1] = max(80, min(height-80, pos[p][1] + (disp[p][1]/d) * mv))

    return pos

pop_pos = layout_pop_network(pops, pop_distances)

# ── Build population network SVG ──────────────────────────────────────────────
def build_pop_network_svg(pops, pop_counts, pop_distances, pop_within,
                          pop_colours, pos, width=640, height=520):
    parts = []
    max_count = max(pop_counts.values()) if pop_counts else 1
    max_dist  = max(pop_distances.values()) if pop_distances else 1

    # Draw edges first (behind nodes)
    drawn_edges = set()
    for i, p1 in enumerate(pops):
        for j, p2 in enumerate(pops):
            if i >= j or (p1,p2) in drawn_edges:
                continue
            drawn_edges.add((p1,p2))
            d = pop_distances.get((p1,p2), 0)
            x1, y1 = pos[p1]
            x2, y2 = pos[p2]
            # Edge thickness inversely proportional to distance
            thickness = max(0.5, 4.0 * (1 - d / (max_dist + 1)))
            opacity   = max(0.2, 0.8 * (1 - d / (max_dist + 1)))
            mid_x, mid_y = (x1+x2)/2, (y1+y2)/2
            parts.append(
                f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" '
                f'stroke="#94a3b8" stroke-width="{thickness:.1f}" '
                f'stroke-opacity="{opacity:.2f}"/>')
            # Distance label on edge
            parts.append(
                f'<text x="{mid_x:.1f}" y="{mid_y:.1f}" font-size="10" '
                f'fill="#64748b" text-anchor="middle" '
                f'style="dominant-baseline:middle">{d:.1f} mut</text>')

    # Draw nodes
    for p in pops:
        x, y   = pos[p]
        col    = pop_colours.get(p, "#94a3b8")
        n      = pop_counts[p]
        r      = 20 + 25 * (n / max_count) ** 0.5   # radius 20-45
        within = pop_within.get(p, 0)

        # Node circle
        parts.append(
            f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r:.1f}" '
            f'fill="{col}" fill-opacity="0.85" '
            f'stroke="#0f172a" stroke-width="2"/>')

        # Population label
        parts.append(
            f'<text x="{x:.1f}" y="{y:.1f}" font-size="14" '
            f'fill="white" text-anchor="middle" font-weight="bold" '
            f'style="dominant-baseline:middle">{p}</text>')

        # Count and diversity below node
        parts.append(
            f'<text x="{x:.1f}" y="{y+r+14:.1f}" font-size="11" '
            f'fill="{col}" text-anchor="middle">n={n}</text>')
        parts.append(
            f'<text x="{x:.1f}" y="{y+r+26:.1f}" font-size="10" '
            f'fill="#64748b" text-anchor="middle">π={within:.1f} mut</text>')

    return (f'<svg viewBox="0 0 {width} {height}" '
            f'style="width:100%;max-width:640px;display:block">\n' +
            '\n'.join(parts) + '\n</svg>')

network_svg = build_pop_network_svg(
    pops, pop_counts, pop_distances, pop_within, pop_colours, pop_pos)

# ── Also build a haplotype frequency summary per population ───────────────────
# Count unique haplotypes per population and their sharing
hap_ids  = sorted(hap_seqs.keys(), key=lambda x: int(x[1:]))
n_haps   = len(hap_ids)
hap_totals = {h: sum(hap_pops[h].values()) for h in hap_ids}

# Shared haplotypes (present in >1 population)
shared_haps = {h for h in hap_ids if len(hap_pops[h]) > 1}
print(f"Shared haplotypes (>1 pop): {len(shared_haps)}")

# ── Build network SVG ─────────────────────────────────────────────────────────
def build_network_svg(hap_ids, hap_pops, hap_totals, pos, edges,
                      pop_colours, width=820, height=620):
    """
    Render haplotype network as SVG.
    Node size proportional to haplotype frequency.
    Pie chart sectors show population composition per haplotype.
    Edge labels show number of mutations.
    """
    parts = []

    # Edges
    for h1, h2, d_val in edges:
        x1, y1 = pos[h1]
        x2, y2 = pos[h2]
        # Draw tick marks on edge for each mutation step
        mid_x = (x1 + x2) / 2
        mid_y = (y1 + y2) / 2
        colour = "#334155" if d_val <= 1 else "#475569"
        width_attr = "1.5" if d_val <= 1 else "1"
        parts.append(
            f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" '
            f'stroke="{colour}" stroke-width="{width_attr}"/>')
        if d_val > 1:
            parts.append(
                f'<text x="{mid_x:.1f}" y="{mid_y:.1f}" font-size="8" '
                f'fill="#64748b" text-anchor="middle">{d_val}</text>')

    # Nodes — pie chart per haplotype
    for h in hap_ids:
        x, y      = pos[h]
        total     = hap_totals[h]
        r         = max(6, min(22, 5 + math.sqrt(total) * 3))
        pops_here = hap_pops[h]

        if len(pops_here) == 1:
            # Solid circle
            pop_name = list(pops_here.keys())[0]
            col = pop_colours.get(pop_name, "#94a3b8")
            parts.append(
                f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r:.1f}" '
                f'fill="{col}" stroke="#0f172a" stroke-width="1.5"/>')
        else:
            # Pie sectors
            sorted_pops = sorted(pops_here.items(), key=lambda kv: -kv[1])
            angle = -math.pi / 2
            for pop_name, count in sorted_pops:
                col     = pop_colours.get(pop_name, "#94a3b8")
                frac    = count / total
                sweep   = frac * 2 * math.pi
                x1s     = x + r * math.cos(angle)
                y1s     = y + r * math.sin(angle)
                angle  += sweep
                x2s     = x + r * math.cos(angle)
                y2s     = y + r * math.sin(angle)
                large   = 1 if sweep > math.pi else 0
                parts.append(
                    f'<path d="M{x:.1f},{y:.1f} L{x1s:.2f},{y1s:.2f} '
                    f'A{r:.1f},{r:.1f} 0 {large},1 {x2s:.2f},{y2s:.2f} Z" '
                    f'fill="{col}" stroke="#0f172a" stroke-width="1"/>')

        # Haplotype label
        label_y = y - r - 3
        fs = 8 if total > 2 else 7
        fw = "bold" if total > 5 else "normal"
        parts.append(
            f'<text x="{x:.1f}" y="{label_y:.1f}" font-size="{fs}" '
            f'fill="#e2e8f0" text-anchor="middle" font-weight="{fw}">{h}</text>')
        if total > 1:
            parts.append(
                f'<text x="{x:.1f}" y="{y+r+10:.1f}" font-size="7" '
                f'fill="#94a3b8" text-anchor="middle">(n={total})</text>')

    return (f'<svg viewBox="0 0 {width} {height}" '
            f'style="width:100%;display:block">\n' +
            '\n'.join(parts) + '\n</svg>')

network_svg = build_pop_network_svg(
    pops, pop_counts, pop_distances, pop_within, pop_colours, pop_pos)

# ── Parse + render NJ tree ────────────────────────────────────────────────────
with open(args.treefile) as f:
    newick = f.read().strip()

def parse_newick(s):
    ancestors, tree = [], {}
    tokens = re.split(r'\s*(;|\(|\)|,|:)\s*', s)
    subtree = tree
    i = 0
    while i < len(tokens):
        tok = tokens[i]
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
                try:    subtree['length'] = float(tokens[i + 1])
                except: pass
                i += 1
        elif tok and tok != ';':
            if 'name' not in subtree:
                subtree['name'] = tok.replace('_', ' ')
        i += 1
    return tree

def all_leaves(node):
    if 'children' not in node: return [node]
    out = []
    for c in node['children']: out.extend(all_leaves(c))
    return out

def count_leaves(node):
    return len(all_leaves(node))

def assign_x_bl(node, depth=0):
    """Assign x position using branch lengths."""
    bl = node.get('length', 0.01)
    node['_x'] = depth + bl
    for c in node.get('children', []):
        assign_x_bl(c, node['_x'])

def assign_y(node, counter=None):
    if counter is None: counter = [0]
    if 'children' not in node:
        node['_y'] = counter[0]; counter[0] += 1
    else:
        for c in node['children']: assign_y(c, counter)
        node['_y'] = sum(c['_y'] for c in node['children']) / len(node['children'])
    return counter[0]

def render_nj_tree(tree):
    t = copy.deepcopy(tree)
    assign_x_bl(t, 0)
    total = assign_y(t)

    max_x = max(l['_x'] for l in all_leaves(t))

    PAD_L, PAD_R, PAD_T = 20, 200, 20
    SVG_W  = 900
    ROW_H  = max(6, min(14, 500 // max(total, 1)))
    SVG_H  = max(300, total * ROW_H + PAD_T * 2)
    TREE_W = SVG_W - PAD_L - PAD_R

    def px(node): return PAD_L + (node['_x'] / max(max_x, 0.001)) * TREE_W
    def py(node): return PAD_T + (node['_y'] / max(total - 1, 1)) * (SVG_H - PAD_T * 2)

    lines, labels = [], []

    def walk(node):
        x1, y1 = px(node), py(node)
        if 'children' in node:
            for c in node['children']:
                x2, y2 = px(c), py(c)
                lines.append(f'<line x1="{x1:.1f}" y1="{y2:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="#334155" stroke-width="1"/>')
                lines.append(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x1:.1f}" y2="{y2:.1f}" stroke="#334155" stroke-width="1"/>')
                walk(c)
        else:
            name     = node.get('name', '')
            # Parse pop from name (format: sampleID|POP)
            pop, col = get_pop(name)
            label    = name.split("|")[0] if "|" in name else name
            label    = label[:25]
            labels.append(f'<circle cx="{x1+2:.1f}" cy="{y1:.1f}" r="3" fill="{col}"/>')
            labels.append(f'<text x="{x1+8:.1f}" y="{y1+3:.1f}" font-size="8" fill="{col}" font-style="italic">{label}</text>')

    walk(t)
    content = '\n'.join(lines + labels)
    return (f'<svg viewBox="0 0 {SVG_W} {SVG_H}" style="width:100%;display:block">\n'
            f'{content}\n</svg>', total)

tree_parsed = parse_newick(newick)
tree_svg, n_leaves = render_nj_tree(tree_parsed)
print(f"NJ tree: {n_leaves} leaves")

# ── Legend ────────────────────────────────────────────────────────────────────
legend_html = ""
for pop, col in pop_colours.items():
    legend_html += (
        f'<span style="display:inline-flex;align-items:center;gap:5px;margin:3px 10px 3px 0">'
        f'<span style="width:12px;height:12px;border-radius:50%;background:{col};flex-shrink:0"></span>'
        f'<span style="color:#94a3b8;font-size:12px">{pop}</span></span>'
    )

# Haplotype frequency summary table
hap_table_rows = ""
for h in hap_ids:
    pops_str = "  ".join(f'<span style="color:{pop_colours.get(p,"#94a3b8")}">{p}:{c}</span>'
                          for p, c in sorted(hap_pops[h].items()))
    hap_table_rows += (
        f'<tr><td style="color:#e2e8f0;padding:2px 8px">{h}</td>'
        f'<td style="color:#94a3b8;padding:2px 8px">{hap_totals[h]}</td>'
        f'<td style="padding:2px 8px">{pops_str}</td></tr>'
    )

_JS_ID = "dloop_" + str(abs(hash(args.output)))[:6]

_JS_ID = "dloop_" + str(abs(hash(args.output)))[:6]

html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<title>D-loop Analysis — P. longirostris</title>
<style>
  * {{ box-sizing:border-box; margin:0; padding:0 }}
  .dl-report-wrap {{ background:#0f172a; color:#e2e8f0; font-family:'Courier New',monospace; padding:20px; border-radius:8px }}
  h1 {{ color:#3b82f6; font-size:20px; letter-spacing:1px; margin-bottom:4px }}
  .subtitle {{ color:#475569; font-size:12px; margin-bottom:16px }}
  .legend {{ margin-bottom:12px }}
  .tab-bar {{ display:flex; gap:8px; margin-bottom:12px }}
  .tab {{ padding:6px 16px; border-radius:4px; cursor:pointer; font-size:12px;
           border:1px solid #334155; background:#1e293b; color:#94a3b8 }}
  .tab.active {{ background:#3b82f6; border-color:#3b82f6; color:#000; font-weight:bold }}
  .tree-wrap {{ background:#0a1628; border:1px solid #1e293b; border-radius:8px;
                overflow:auto; max-height:80vh; padding:10px }}
  .tree-panel {{ display:none }}
  .tree-panel.active {{ display:block }}
  table {{ border-collapse:collapse; font-size:11px; margin-top:10px }}
  th {{ color:#64748b; padding:3px 8px; border-bottom:1px solid #1e293b; text-align:left }}
  .stats {{ background:#0a1628; border:1px solid #1e293b; border-radius:6px;
             padding:12px; margin-bottom:12px; font-size:12px }}
  .stats span {{ color:#3b82f6 }}
</style>
</head>
<body>
<div class="dl-report-wrap">
<h1>D-loop Analysis — Plestiodon longirostris</h1>
<p class="subtitle">Control region · {len(records)} sequences · {hap_counter} unique haplotypes · {len(pops)} populations</p>

<div class="stats">
  Sequences: <span>{len(records)}</span> &nbsp;|&nbsp;
  Haplotypes: <span>{hap_counter}</span> &nbsp;|&nbsp;
  Populations: <span>{len(pops)}</span> &nbsp;|&nbsp;
  Shared haplotypes: <span>{len(shared_haps)}</span>
</div>

<div class="legend">{legend_html}</div>

<div class="tab-bar">
  <div class="tab active" onclick="show_{_JS_ID}('network',this)">Population Network</div>
  <div class="tab" onclick="show_{_JS_ID}('tree',this)">NJ Tree</div>
  <div class="tab" onclick="show_{_JS_ID}('distances',this)">Distance Matrix</div>
  <div class="tab" onclick="show_{_JS_ID}('table',this)">Haplotype Summary</div>
</div>

<div class="tree-wrap">
  <div id="panel-network" class="tree-panel active">
    <p style="font-size:11px;color:#475569;margin-bottom:8px">
      Population-level median network. Node size proportional to sample count (n).
      Edge thickness and opacity reflect genetic similarity — thicker/darker = more similar.
      Edge labels show mean pairwise divergence (mutations). π = mean within-population divergence.
    </p>
    {network_svg}
  </div>
  <div id="panel-tree" class="tree-panel">
    <p style="font-size:11px;color:#475569;margin-bottom:8px">
      Unrooted NJ tree of all {len(records)} D-loop sequences coloured by population.
      Branch lengths proportional to substitutions.
    </p>
    {tree_svg}
  </div>
  <div id="panel-distances" class="tree-panel">
    <p style="font-size:11px;color:#475569;margin-bottom:8px">
      Mean pairwise divergence (number of mutations) between and within populations.
      Based on {len(records)} D-loop sequences, {hap_counter} unique haplotypes.
    </p>
    {(lambda: '<table style="font-size:12px;border-collapse:collapse;margin-top:8px"><thead><tr><th style="padding:6px 12px;color:#64748b;border-bottom:1px solid #334155"></th>' + ''.join(f'<th style="padding:6px 12px;color:{pop_colours.get(p,"#94a3b8")};border-bottom:1px solid #334155">{p}</th>' for p in pops) + '</tr></thead><tbody>' + ''.join('<tr><td style="color:' + pop_colours.get(p1,"#94a3b8") + ';padding:6px 12px;font-weight:bold;border-bottom:1px solid #1e293b">' + p1 + '</td>' + ''.join(('<td style="padding:6px 12px;text-align:center;color:#94a3b8;border-bottom:1px solid #1e293b">' + str(pop_distances.get((p1,p2),pop_distances.get((p2,p1),"—"))) + '</td>') if p1!=p2 else '<td style="padding:6px 12px;text-align:center;color:#475569;border-bottom:1px solid #1e293b;font-style:italic">' + str(pop_within.get(p1,0)) + '*</td>' for p2 in pops) + '</tr>' for p1 in pops) + '</tbody></table><p style="font-size:10px;color:#475569;margin-top:6px">* Diagonal = mean within-population divergence. All values in number of mutations.</p>')()
    }
  </div>
  <div id="panel-table" class="tree-panel">
    <p style="font-size:11px;color:#475569;margin-bottom:8px">
      {hap_counter} unique D-loop haplotypes across {len(records)} sequences.
      {len(shared_haps)} haplotypes shared between populations.
    </p>
    <table>
      <thead><tr>
        <th>Haplotype</th><th>Total n</th><th>By population</th>
      </tr></thead>
      <tbody>{hap_table_rows}</tbody>
    </table>
  </div>
</div>

<script>
function show_{_JS_ID}(which,el){{
  document.querySelectorAll('.tree-panel').forEach(p=>p.classList.remove('active'));
  document.querySelectorAll('.tab').forEach(t=>t.classList.remove('active'));
  document.getElementById('panel-'+which).classList.add('active');
  el.classList.add('active');
}}
</script>
</div>
</div>
</body>
</html>"""

with open(args.output, "w") as f:
    f.write(html)

print(f"HTML report written → {args.output}")
print(f"  Network: {len(pops)} populations, {hap_counter} haplotypes")
print(f"  NJ tree: {n_leaves} leaves")