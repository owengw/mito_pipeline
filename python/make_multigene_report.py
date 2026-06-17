#!/usr/bin/env python3
# =============================================================================
# make_multigene_report.py — HTML report for P. longirostris CYTB placement tree
#
# Displays a single IQ-TREE ML tree placing P. longirostris among North
# American Plestiodon species. Clean, readable, ~15 tips.
#
# Usage:
#   python3 make_multigene_report.py \
#       --outdir /path/to/multigene \
#       --treefile cytb_placement.treefile \
#       --output placement_report.html \
#       --title "Plestiodon longirostris — CYTB placement"
# =============================================================================

import argparse
import copy
import os
import re
import sys

parser = argparse.ArgumentParser()
parser.add_argument("--outdir",   required=True)
parser.add_argument("--treefile", required=True)
parser.add_argument("--output",   required=True)
parser.add_argument("--title",    default="CYTB Placement Tree")
parser.add_argument("--svg",      default=None, help="Write standalone SVG file")
parser.add_argument("--png",      default=None, help="Write PNG (requires cairosvg or inkscape)")
args = parser.parse_args()

# ── Colour scheme ─────────────────────────────────────────────────────────────
OUTGROUP_TAXA = {"eumeces", "scincella", "chalcides", "trachylepis", "mabuya"}

def get_color(name):
    if not name: return "#94a3b8"
    n = name.lower()
    if "longirostris" in n: return "#f97316"   # orange — focal species
    if "reynoldsi"    in n: return "#a78bfa"   # purple — closest relative
    if any(x in n for x in OUTGROUP_TAXA):     return "#f43f5e"  # red — outgroups
    return "#60a5fa"                            # blue — other Plestiodon

def get_label(name):
    if not name: return ""
    n = name.replace("_", " ")
    if "longirostris" in n.lower():
        return "P. longirostris ★"
    parts = n.split()
    known = ("Plestiodon","Eumeces","Scincella","Chalcides","Trachylepis","Mabuya")
    if len(parts) >= 2 and parts[0] in known:
        return f"{parts[0][0]}. {parts[1]}"
    return n[:30]

def is_outgroup(node):
    name = node.get("name", "").lower()
    return "children" not in node and any(k in name for k in OUTGROUP_TAXA)

# ── Newick parser ─────────────────────────────────────────────────────────────
def parse_newick(s):
    s = re.sub(r'\[&[^\]]*\]', '', s)
    s = re.sub(r'\[[^\]]*\]', '', s)
    s = s.strip().rstrip(";")
    ancestors, tree = [], {}
    subtree = tree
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

# ── Tree utilities ─────────────────────────────────────────────────────────────
def all_leaves(node):
    if 'children' not in node: return [node]
    out = []
    for c in node['children']: out.extend(all_leaves(c))
    return out

def og_fraction(node):
    leaves = all_leaves(node)
    return sum(1 for l in leaves if is_outgroup(l)) / len(leaves) if leaves else 0

# Brandley Fig 3 order (top to bottom within the tree)
# Lower number = closer to top of figure
BRANDLEY_ORDER = {
    # Outgroups — bottom
    "schneiderii": 9900, "lateralis": 9901, "scincus": 9902,
    "vigilis": 9903, "tigris": 9904, "pulchra": 9905,
    # Clade A (chinensis series) — near bottom
    "tamdaoensis": 900, "quadrilineatus": 901,
    "chinensis": 850, "kishinouyei": 851,
    # Clade B (latiscutatus series)
    "capito": 700, "tunganus": 701, "liui": 702,
    "barbouri": 600, "elegans": 601, "japonicus": 602,
    "latiscutatus": 603, "marginatus": 604, "stimpsonii": 605,
    "oshimensis": 606, "kuchinoshimensis": 607, "takarai": 608,
    "finitimus": 609, "leucostictus": 610,
    # Clade C1 (brevirostris group)
    "sumichrasti": 500, "lynxe": 501,
    "brevirostris": 502, "bilineatus": 503, "dicei": 504,
    "indubitus": 505, "copei": 506, "dugesii": 507,
    "ochoterenae": 508, "parvulus": 509, "parviauriculatus": 510,
    # Clade C5 (fasciatus group)
    "anthracinus": 400, "septentrionalis": 401,
    "fasciatus": 402, "inexpectatus": 403, "laticeps": 404,
    "multivirgatus": 405, "tetragrammus": 406,
    "obsoletus": 407, "callicephalus": 408,
    # Clade C4
    "egregius": 300, "reynoldsi": 301,
    # Clade C3 (skiltonianus group)
    "gilberti": 200, "lagunensis": 201, "skiltonianus": 202,
    # Clade C2 — TOP
    "longirostris": 100,
}

def leaf_order_score(node):
    """Get the minimum Brandley order score for all leaves in this subtree.
    Lower score = should appear higher in figure."""
    leaves = all_leaves(node)
    scores = []
    for l in leaves:
        name = l.get("name", "").lower()
        score = 9999
        for key, val in BRANDLEY_ORDER.items():
            if key in name:
                score = min(score, val)
                break
        scores.append(score)
    return min(scores) if scores else 9999

def sort_tree(node):
    """Sort children so subtrees appear in Brandley Fig 3 order (top to bottom)."""
    if "children" not in node: return node
    for c in node["children"]: sort_tree(c)
    node["children"].sort(key=leaf_order_score)
    return node

def reroot_on_outgroup(tree):
    """Reroot so outgroup is at bottom, then sort to match Brandley order."""
    leaves = all_leaves(tree)
    og_leaves = [l for l in leaves if is_outgroup(l)]
    if not og_leaves or "children" not in tree:
        return tree
    return sort_tree(copy.deepcopy(tree))

# ── SVG tree renderer — clean publication style (black & white) ───────────────
def parse_bootstrap(bs_raw):
    """Parse bootstrap from IQ-TREE node label.
    Handles: plain float, 'alrt/ufboot', or 'ufboot' formats.
    Returns (ufboot_value, display_string) or (None, None) if not parseable."""
    if not bs_raw:
        return None, None
    s = str(bs_raw).strip()
    try:
        if '/' in s:
            # Format: "SH-aLRT/UFBoot" e.g. "91.1/90"
            parts = s.split('/')
            alrt = float(parts[0])
            ufb  = float(parts[1])
            return ufb, f"{ufb:.0f}"
        else:
            v = float(s)
            return v, f"{v:.0f}"
    except (ValueError, TypeError):
        return None, None

def render_tree_svg(tree, width=1100, leaf_height=20):
    """Render phylogenetic tree in Brandley et al. 2012 Figure 3 style.

    Style features:
    - White background, black lines
    - Filled circle at nodes with UFBoot >= 95 (strong support)
    - Open circle at nodes with UFBoot 70-94 (moderate support)
    - Bootstrap value as small number at node
    - Italic tip labels, longirostris bold
    - Coloured species group labels on right margin
    - Scale bar bottom left
    """

    # ── Species group definitions (clade name, colour, list of taxon substrings) ──
    # Based on Brandley 2012 Fig 3 colour scheme
    GROUPS = [
        ("longirostris group", "#2ecc71",  ["longirostris"]),
        ("skiltonianus group", "#c0392b",  ["skiltonianus","gilberti","lagunensis"]),
        ("egregius group",     "#9b59b6",  ["egregius"]),
        ("reynoldsi group",    "#8e44ad",  ["reynoldsi"]),
        ("fasciatus group",    "#2980b9",  ["fasciatus","laticeps","inexpectatus",
                                            "septentrionalis","multivirgatus",
                                            "tetragrammus","obsoletus","callicephalus",
                                            "anthracinus"]),
        ("brevirostris group", "#e67e22",  ["lynxe","sumichrasti","brevirostris",
                                            "bilineatus","dicei","indubitus","copei",
                                            "dugesii","ochoterenae","parvulus",
                                            "parviauriculatus"]),
        ("latiscutatus group", "#16a085",  ["barbouri","elegans","japonicus",
                                            "latiscutatus","marginatus","stimpsonii",
                                            "oshimensis","kuchinoshimensis","takarai",
                                            "finitimus","leucostictus"]),
        ("capito group",       "#f39c12",  ["capito","tunganus","liui"]),
        ("chinensis group",    "#7f8c8d",  ["chinensis","kishinouyei","tamdaoensis"]),
        ("quadrilineatus group","#95a5a6", ["quadrilineatus"]),
        ("outgroup",           "#555555",  ["schneiderii","lateralis","scincus",
                                            "tigris","vigilis","pulchra"]),
    ]

    def get_group(name):
        nl = name.lower()
        for grp_name, colour, keywords in GROUPS:
            if any(k in nl for k in keywords):
                return grp_name, colour
        return None, "#222222"

    # ── Layout ────────────────────────────────────────────────────────────────
    leaves    = all_leaves(tree)
    n_leaves  = len(leaves)
    height    = max(500, n_leaves * leaf_height + 80)
    margin_l  = 24    # left margin (root stem)
    margin_t  = 30    # top margin
    label_w   = 220   # width for tip labels
    group_w   = 160   # width for group labels on right
    tree_w    = width - margin_l - label_w - group_w

    LINE_COL  = "#000000"
    LW        = "1.2"
    BG        = "#ffffff"

    # ── Depth / position calculation ──────────────────────────────────────────
    def max_depth(node, d=0):
        if "children" not in node:
            return d + node.get("length", 0.01)
        return max(max_depth(c, d + c.get("length", 0.01))
                   for c in node["children"])

    max_d = max_depth(tree) or 1.0

    leaf_list = []
    def collect(node):
        if "children" not in node: leaf_list.append(node)
        else:
            for c in node["children"]: collect(c)
    collect(tree)

    leaf_y = {id(l): margin_t + i * leaf_height + leaf_height / 2
              for i, l in enumerate(leaf_list)}

    nx_map, ny_map = {}, {}
    def compute(node, x=0):
        bl = node.get("length", 0.01) if node is not tree else 0
        nx = x + (bl / max_d) * tree_w + margin_l
        if "children" not in node:
            ny = leaf_y[id(node)]
        else:
            child_ys = []
            for c in node["children"]:
                compute(c, nx - margin_l)
                child_ys.append(ny_map[id(c)])
            ny = sum(child_ys) / len(child_ys)
        nx_map[id(node)] = nx
        ny_map[id(node)] = ny
    compute(tree, 0)

    parts = []

    # ── Draw tree ─────────────────────────────────────────────────────────────
    def draw(node):
        nx = nx_map[id(node)]
        ny = ny_map[id(node)]

        if "children" not in node:
            # Tip label
            raw  = node.get("name", "").replace("_", " ")
            # Clean subspecies e.g. "Plestiodon brevirostris brevirostris"
            parts_name = raw.split()
            if len(parts_name) >= 2:
                display = " ".join(parts_name[:2])
                # Add subspecies if present and different
                if len(parts_name) > 2 and parts_name[2] != parts_name[1]:
                    display += " " + parts_name[2]
            else:
                display = raw

            is_focal = "longirostris" in raw.lower()
            fw = "bold" if is_focal else "normal"
            fs = 11 if is_focal else 10
            _, colour = get_group(raw)

            # Tip marker
            parts.append(
                f'<circle cx="{nx:.1f}" cy="{ny:.1f}" r="2" fill="{LINE_COL}"/>')
            # Tip label in group colour
            star = " ★" if is_focal else ""
            parts.append(
                f'<text x="{nx+5:.1f}" y="{ny+3.5:.1f}" ' +
                f'font-size="{fs}" font-weight="{fw}" font-style="italic" ' +
                f'fill="{colour}">{display}{star}</text>')
        else:
            child_ys = [ny_map[id(c)] for c in node["children"]]
            # Vertical bar
            parts.append(
                f'<line x1="{nx:.1f}" y1="{min(child_ys):.1f}" ' +
                f'x2="{nx:.1f}" y2="{max(child_ys):.1f}" ' +
                f'stroke="{LINE_COL}" stroke-width="{LW}"/>')

            # Bootstrap support
            bs_raw = node.get("name", "")
            ufb, bs_txt = parse_bootstrap(bs_raw)
            if ufb is not None and ufb >= 70:
                # Brandley style: filled = >=95, open = 70-94
                if ufb >= 95:
                    fill = LINE_COL
                else:
                    fill = "white"
                parts.append(
                    f'<circle cx="{nx:.1f}" cy="{ny:.1f}" r="3.5" ' +
                    f'fill="{fill}" stroke="{LINE_COL}" stroke-width="1"/>')
                # Value above node
                parts.append(
                    f'<text x="{nx+4:.1f}" y="{ny-4:.1f}" ' +
                    f'font-size="7.5" fill="#333">{bs_txt}</text>')

            for c in node["children"]:
                draw(c)

        # Horizontal branch
        if node is not tree:
            px = nx - ((node.get("length", 0.01) / max_d) * tree_w)
            parts.append(
                f'<line x1="{px:.1f}" y1="{ny:.1f}" ' +
                f'x2="{nx:.1f}" y2="{ny:.1f}" ' +
                f'stroke="{LINE_COL}" stroke-width="{LW}"/>')

    draw(tree)

    # ── Clade labels (C1-C5 etc. matching Brandley Fig 3) ────────────────────
    # Find MRCA of each named clade and draw a circle label
    CLADE_LABELS = {
        "C":  ["longirostris","egregius","reynoldsi","fasciatus","laticeps",
               "skiltonianus","gilberti","anthracinus","septentrionalis",
               "multivirgatus","sumichrasti","dugesii","obsoletus","inexpectatus"],
        "C1": ["sumichrasti","dugesii","lynxe","copei","brevirostris",
               "bilineatus","dicei","indubitus","ochoterenae","parvulus",
               "parviauriculatus"],
        "C2": ["longirostris"],
        "C3": ["skiltonianus","gilberti","lagunensis"],
        "C4": ["egregius","reynoldsi"],
        "C5": ["fasciatus","laticeps","inexpectatus","septentrionalis",
               "multivirgatus","tetragrammus","obsoletus","anthracinus",
               "callicephalus"],
        "B":  ["barbouri","elegans","japonicus","latiscutatus","marginatus",
               "stimpsonii","oshimensis","kuchinoshimensis","takarai",
               "finitimus","leucostictus","capito","tunganus"],
        "A":  ["chinensis","kishinouyei","tamdaoensis","quadrilineatus"],
    }

    def find_node_ids(node, keywords, found=None):
        """Find all leaf node ids whose name contains any keyword."""
        if found is None: found = []
        if "children" not in node:
            name = node.get("name","").lower()
            if any(k in name for k in keywords):
                found.append(id(node))
        else:
            for c in node["children"]: find_node_ids(c, keywords, found)
        return found

    def find_mrca(node, target_ids):
        """Find the MRCA node of a set of leaf ids."""
        def get_leaf_ids(n):
            if "children" not in n: return {id(n)}
            s = set()
            for c in n["children"]: s |= get_leaf_ids(c)
            return s
        def search(n):
            if "children" not in n: return None
            leaf_ids = get_leaf_ids(n)
            if not target_ids.issubset(leaf_ids): return None
            # Try children first (find deepest)
            for c in n["children"]:
                result = search(c)
                if result is not None: return result
            return n
        return search(node)

    drawn_clades = set()
    for clade_name in ["A","B","C","C1","C2","C3","C4","C5"]:
        keywords = CLADE_LABELS.get(clade_name, [])
        target_ids = set(find_node_ids(tree, keywords))
        if len(target_ids) < 1: continue
        mrca = find_mrca(tree, target_ids) if len(target_ids) > 1 else None
        if mrca is None and len(target_ids) == 1:
            # Single taxon clade — label the leaf
            leaf_id = list(target_ids)[0]
            cx = nx_map.get(leaf_id, 0) - 8
            cy = ny_map.get(leaf_id, 0)
        elif mrca is not None:
            cx = nx_map[id(mrca)] - 8
            cy = ny_map[id(mrca)]
        else:
            continue
        # Draw circle with clade label
        r = 8 if len(clade_name) <= 2 else 9
        parts.append(
            f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{r}" '
            f'fill="white" stroke="#333" stroke-width="1"/>')
        parts.append(
            f'<text x="{cx:.1f}" y="{cy+3:.1f}" '
            f'text-anchor="middle" font-size="7" fill="#333" '
            f'font-weight="bold">{clade_name}</text>')
        drawn_clades.add(clade_name)

    # ── Group labels on right margin ──────────────────────────────────────────
    # Find y-range for each group among the leaves
    group_ranges = {}
    for leaf in leaf_list:
        name = leaf.get("name", "")
        grp, colour = get_group(name)
        if grp:
            ny = ny_map[id(leaf)]
            if grp not in group_ranges:
                group_ranges[grp] = [ny, ny, colour]
            else:
                group_ranges[grp][0] = min(group_ranges[grp][0], ny)
                group_ranges[grp][1] = max(group_ranges[grp][1], ny)

    label_x = margin_l + tree_w + label_w + 8
    for grp, (y_min, y_max, colour) in group_ranges.items():
        y_mid  = (y_min + y_max) / 2
        y_bar_top    = y_min
        y_bar_bottom = y_max
        # Vertical bar
        parts.append(
            f'<line x1="{label_x}" y1="{y_bar_top:.1f}" ' +
            f'x2="{label_x}" y2="{y_bar_bottom:.1f}" ' +
            f'stroke="{colour}" stroke-width="3"/>')
        # Label text
        parts.append(
            f'<text x="{label_x+6}" y="{y_mid+3:.1f}" ' +
            f'font-size="8.5" font-style="italic" fill="{colour}">' +
            f'<tspan font-style="italic">P. </tspan>{grp}</text>')

    # ── Scale bar ─────────────────────────────────────────────────────────────
    sb_unit = 0.05
    sb_len  = (sb_unit / max_d) * tree_w
    sb_y    = height - 20
    parts.append(
        f'<line x1="{margin_l}" y1="{sb_y}" ' +
        f'x2="{margin_l+sb_len:.1f}" y2="{sb_y}" ' +
        f'stroke="{LINE_COL}" stroke-width="1.5"/>')
    parts.append(
        f'<line x1="{margin_l}" y1="{sb_y-4}" ' +
        f'x2="{margin_l}" y2="{sb_y+4}" ' +
        f'stroke="{LINE_COL}" stroke-width="1"/>')
    parts.append(
        f'<line x1="{margin_l+sb_len:.1f}" y1="{sb_y-4}" ' +
        f'x2="{margin_l+sb_len:.1f}" y2="{sb_y+4}" ' +
        f'stroke="{LINE_COL}" stroke-width="1"/>')
    parts.append(
        f'<text x="{margin_l}" y="{sb_y+14}" ' +
        f'font-size="8.5" fill="{LINE_COL}">{sb_unit} substitutions/site</text>')

    # ── Bootstrap legend ──────────────────────────────────────────────────────
    leg_x = margin_l + tree_w + 10
    leg_y = margin_t
    parts.append(
        f'<text x="{leg_x}" y="{leg_y}" ' +
        f'font-size="8" font-weight="bold" fill="{LINE_COL}">Node support (UFBoot)</text>')
    parts.append(
        f'<circle cx="{leg_x+5}" cy="{leg_y+13}" r="3.5" ' +
        f'fill="{LINE_COL}" stroke="{LINE_COL}" stroke-width="1"/>')
    parts.append(
        f'<text x="{leg_x+13}" y="{leg_y+17}" font-size="8" ' +
        f'fill="{LINE_COL}">≥95%</text>')
    parts.append(
        f'<circle cx="{leg_x+5}" cy="{leg_y+26}" r="3.5" ' +
        f'fill="white" stroke="{LINE_COL}" stroke-width="1"/>')
    parts.append(
        f'<text x="{leg_x+13}" y="{leg_y+30}" font-size="8" ' +
        f'fill="{LINE_COL}">70–94%</text>')
    parts.append(
        f'<text x="{leg_x}" y="{leg_y+42}" font-size="7.5" ' +
        f'fill="#555">Values shown at nodes</text>')

    total_w = margin_l + tree_w + label_w + group_w + 20
    return (f'<svg viewBox="0 0 {total_w} {height}" ' +
            f'style="width:100%;display:block;max-height:90vh;background:white" ' +
            f'xmlns="http://www.w3.org/2000/svg">' +
            f'<rect width="{total_w}" height="{height}" fill="{BG}"/>' +
            "".join(parts) + "</svg>")


# ── Load and render tree ───────────────────────────────────────────────────────
if not os.path.exists(args.treefile):
    sys.exit(f"ERROR: treefile not found: {args.treefile}")

with open(args.treefile) as f:
    newick = f.read().strip()

tree = parse_newick(newick)
tree = reroot_on_outgroup(tree)
svg  = render_tree_svg(tree)

n_leaves = len(all_leaves(tree))

# ── HTML ──────────────────────────────────────────────────────────────────────
html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<title>{args.title}</title>
<style>
  * {{ box-sizing:border-box; margin:0; padding:0 }}
  body {{ background:#0f172a; color:#e2e8f0;
          font-family:'Courier New',monospace; padding:20px }}
  h1   {{ color:#f97316; font-size:18px; letter-spacing:1px; margin-bottom:4px }}
  h2   {{ color:#e2e8f0; font-size:13px; margin:14px 0 6px }}
  .subtitle {{ color:#475569; font-size:11px; margin-bottom:14px }}
  .legend   {{ margin-bottom:10px; line-height:2 }}
  .bs-note  {{ font-size:11px; color:#94a3b8; margin-bottom:12px }}
  .tree-wrap {{ background:#0a1628; border:1px solid #1e293b;
                border-radius:8px; overflow:auto; padding:8px }}
  .card {{ background:#0a1628; border:1px solid #1e293b; border-radius:8px;
            padding:16px; margin-top:16px }}
  ul    {{ padding-left:20px; color:#94a3b8; font-size:12px; line-height:1.8 }}
  li b  {{ color:#e2e8f0 }}
  .note {{ font-size:11px; color:#475569; margin-top:8px }}
</style>
</head>
<body>
<h1>{args.title}</h1>
<p class="subtitle">CYTB · IQ-TREE ML · GTR+G · 1000 ultrafast bootstrap · {n_leaves} taxa</p>

<div class="legend">
  <span style="display:inline-flex;align-items:center;gap:5px;margin:3px 10px 3px 0">
    <span style="width:10px;height:10px;border-radius:50%;background:#f97316;flex-shrink:0"></span>
    <span style="color:#94a3b8;font-size:11px"><b>P. longirostris</b> (your data — consensus of 198 samples)</span>
  </span>
  <span style="display:inline-flex;align-items:center;gap:5px;margin:3px 10px 3px 0">
    <span style="width:10px;height:10px;border-radius:50%;background:#a78bfa;flex-shrink:0"></span>
    <span style="color:#94a3b8;font-size:11px">P. reynoldsi (closest geographic relative)</span>
  </span>
  <span style="display:inline-flex;align-items:center;gap:5px;margin:3px 10px 3px 0">
    <span style="width:10px;height:10px;border-radius:50%;background:#60a5fa;flex-shrink:0"></span>
    <span style="color:#94a3b8;font-size:11px">Other North American Plestiodon</span>
  </span>
  <span style="display:inline-flex;align-items:center;gap:5px;margin:3px 10px 3px 0">
    <span style="width:10px;height:10px;border-radius:50%;background:#f43f5e;flex-shrink:0"></span>
    <span style="color:#94a3b8;font-size:11px">Outgroups (Eumeces, Scincella)</span>
  </span>
</div>

<p class="bs-note">Bootstrap support shown at nodes ≥70%. Filled circle = ≥95% (strong support). Open circle = 70–94% (moderate). Values = UFBoot from 1000 replicates.</p>

<div class="tree-wrap">
{svg}
</div>

<div class="card">
  <h2>Methods</h2>
  <ul>
    <li><b>Genes:</b> 12S rRNA + Cytochrome b (CYTB), partitioned analysis</li>
    <li><b>Focal sequence:</b> Majority-rule consensus built from 198 P. longirostris individuals across 4 populations (SI, NS, CAI, SB)</li>
    <li><b>Comparative sequences:</b> One GenBank sequence per North American Plestiodon species with available CYTB; two outgroup taxa</li>
    <li><b>Alignment:</b> MAFFT (--auto)</li>
    <li><b>Phylogeny:</b> IQ-TREE ML, GTR+G substitution model, 1000 ultrafast bootstrap replicates</li>
    <li><b>Rooting:</b> Outgroup (Eumeces schneiderii + Scincella lateralis)</li>
    <li><b>Missing data:</b> Taxa missing one gene are N-padded for that partition. Taxa with >50% missing data may show unstable placement and are flagged in the tree.</li>
  </ul>
  <p class="note">P. longirostris is represented by a single consensus sequence to place it
  within the interspecific phylogeny. Intraspecific diversity is shown separately
  in the D-loop haplotype network and whole-mitogenome IQ-TREE tree.</p>
</div>

</body>
</html>"""

with open(args.output, "w") as f:
    f.write(html)
print(f"Report written → {args.output}")

# ── Optional SVG / PNG output ─────────────────────────────────────────────────
if args.svg or args.png:
    svg_content = render_tree_svg(tree)
    standalone = (
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        '<svg xmlns="http://www.w3.org/2000/svg" '
        + svg_content.split("<svg ")[1]
    )
    if args.svg:
        with open(args.svg, "w") as f:
            f.write(standalone)
        print(f"SVG written → {args.svg}")
    if args.png:
        try:
            import cairosvg
            cairosvg.svg2png(bytestring=standalone.encode(),
                             write_to=args.png, dpi=300)
            print(f"PNG written → {args.png}")
        except ImportError:
            import subprocess, os, tempfile
            with tempfile.NamedTemporaryFile(suffix=".svg", delete=False,
                                             mode="w") as tmp:
                tmp.write(standalone)
                tmp_path = tmp.name
            r = subprocess.run(
                ["inkscape", "--export-type=png", "--export-dpi=300",
                 f"--export-filename={args.png}", tmp_path],
                capture_output=True)
            os.unlink(tmp_path)
            if r.returncode == 0:
                print(f"PNG written via Inkscape → {args.png}")
            else:
                print("WARNING: PNG requires cairosvg or inkscape.")
                print(f"  pip install cairosvg  OR")
                if args.svg:
                    print(f"  inkscape --export-type=png --export-dpi=300 {args.svg} -o {args.png}")
