#!/usr/bin/env python3
"""
plot_mitogenome.py — Publication-quality circular mitogenome figure
====================================================================
Reads a MITOS2 GFF (preferred) or MitoZ GBF annotation and plots a
clean circular mitogenome map styled after standard vertebrate mito figures:
  - Narrow filled arc bands per gene, no arrowheads
  - Colour-coded by gene family
  - Clear radial labels (gene names)
  - tRNAs shown as small tick marks with abbreviated names
  - Inner scale ring with kb ticks
  - Legend bottom-right

Usage:
    python plot_mitogenome.py \
        --gff  path/to/mitos2/result.gff \
        --fasta path/to/consensus_mito.fa \
        --out  mitogenome_circular.png \
        --title "Plestiodon longirostris" \
        --dpi 300

    # Or with MitoZ GBF:
    python plot_mitogenome.py \
        --gbf  path/to/annotation.gbf \
        --out  mitogenome_circular.png \
        --title "Plestiodon longirostris" \
        --dpi 300
"""

import argparse
import math
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

# ── Colour palette ────────────────────────────────────────────────────────────
COLOURS = {
    "ND":   "#E8952A",   # NADH dehydrogenase — amber
    "COX":  "#2A9D8F",   # Cytochrome oxidase — teal
    "ATP":  "#7B5EA7",   # ATP synthase — purple
    "CYTB": "#C0392B",   # Cytochrome b — red
    "rRNA": "#2F6690",   # rRNA — steel blue
    "tRNA": "#F5CBA7",   # tRNA — pale peach (thin ticks)
    "DLOOP":"#95A5A6",   # Control region — grey
    "other":"#BDC3C7",
}

LEGEND_DEFS = [
    ("NADH dehydrogenase (ND1-6)",  COLOURS["ND"]),
    ("Cytochrome oxidase (COX1-3)", COLOURS["COX"]),
    ("ATP synthase (ATP6/8)",       COLOURS["ATP"]),
    ("Cytochrome b (CYTB)",         COLOURS["CYTB"]),
    ("Ribosomal RNA (12S/16S)",     COLOURS["rRNA"]),
    ("Transfer RNA (tRNA)",         COLOURS["tRNA"]),
    ("Control region / D-loop",     COLOURS["DLOOP"]),
]

def gene_colour(name, feat_type):
    n = name.strip().upper()
    if feat_type == "tRNA":  return COLOURS["tRNA"]
    if feat_type == "rRNA":  return COLOURS["rRNA"]
    if feat_type in ("misc_feature","D-loop","rep_origin"): return COLOURS["DLOOP"]
    if n.startswith("ND"):   return COLOURS["ND"]
    if n.startswith("CO"):   return COLOURS["COX"]
    if n.startswith("ATP"):  return COLOURS["ATP"]
    if "CYTB" in n or "COB" in n or "CYB" in n: return COLOURS["CYTB"]
    if "RRNA" in n or "RNR" in n or "12S" in n or "16S" in n: return COLOURS["rRNA"]
    return COLOURS["other"]

def short_name(name, feat_type):
    """Short display name for labels."""
    n = name.strip()
    if feat_type == "tRNA":
        # tRNA-Phe → Phe, trnA → trnA
        m = re.search(r'tRNA[-_]?([A-Za-z]{2,4})', n, re.IGNORECASE)
        if m: return m.group(1)
        m = re.search(r'trn([A-Za-z])', n, re.IGNORECASE)
        if m: return f"t{m.group(1).upper()}"
        return n[:4]
    if feat_type == "rRNA":
        if "12" in n: return "12S\nrRNA"
        if "16" in n: return "16S\nrRNA"
    return n

# ── GFF parser (MITOS2) ───────────────────────────────────────────────────────
def parse_gff(gff_path, genome_length=None):
    """Parse MITOS2 GFF3 format.

    MITOS2 uses non-standard feature types:
      gene            -> protein-coding genes (13 PCGs)
      tRNA            -> transfer RNAs
      rRNA            -> ribosomal RNAs
      ncRNA_gene      -> parent of tRNA/rRNA (skip, use tRNA/rRNA directly)
      exon            -> sub-features (skip)
      origin_of_replication -> D-loop / control region
      region          -> whole genome (skip)
    """
    features = []
    # Map MITOS2 types to display types
    TYPE_MAP = {
        "gene":                   "CDS",
        "tRNA":                   "tRNA",
        "rRNA":                   "rRNA",
        "origin_of_replication":  "D-loop",
    }
    SKIP = {"exon", "ncRNA_gene", "region", "##"}

    with open(gff_path) as f:
        for line in f:
            if line.startswith("#"): continue
            p = line.strip().split("\t")
            if len(p) < 9: continue
            raw_type = p[2]
            if raw_type in SKIP: continue
            display_type = TYPE_MAP.get(raw_type)
            if not display_type: continue

            start  = int(p[3]) - 1
            end    = int(p[4])
            strand = p[6]
            attrs  = p[8]

            # Extract gene name from attributes
            name = raw_type
            for kw in ["gene=", "Name=", "product=", "ID="]:
                m = re.search(kw + r'([^;]+)', attrs)
                if m:
                    name = m.group(1).strip()
                    # Remove anticodon suffix: trnQ(ttg) -> trnQ
                    name = re.sub(r'\([^)]+\)', '', name).strip()
                    # Remove "transcript_" prefix
                    name = re.sub(r'^transcript_', '', name, flags=re.I)
                    # Clean MITOS2 naming
                    name = re.sub(r'^nad(\d+l?)', lambda x: "ND"+x.group(1).upper(), name, flags=re.I)
                    name = re.sub(r'^cox(\d)', lambda x: "COX"+x.group(1), name, flags=re.I)
                    name = re.sub(r'^atp(\d+)', lambda x: "ATP"+x.group(1), name, flags=re.I)
                    name = re.sub(r'^cob$|^cytb$', "CYTB", name, flags=re.I)
                    break

            if genome_length is None or end > genome_length:
                genome_length = end

            features.append({
                "type":   display_type,
                "name":   name,
                "start":  start,
                "end":    end,
                "strand": strand,
                "length": end - start,
                "minus":  strand == "-",
            })

    return features, genome_length

# ── GBF parser (MitoZ) ───────────────────────────────────────────────────────
def parse_gbf(gbf_path):
    features = []
    genome_length = None
    WANTED = {"CDS","rRNA","tRNA","misc_feature","D-loop"}
    with open(gbf_path) as f:
        lines = f.readlines()
    for line in lines:
        m = re.match(r'^LOCUS\s+\S+\s+(\d+)\s+bp', line)
        if m: genome_length = int(m.group(1)); break
    feat_start = next((i+1 for i,l in enumerate(lines) if l.startswith("FEATURES")), None)
    if feat_start is None: raise ValueError("No FEATURES block")
    feat_end = next((i for i,l in enumerate(lines[feat_start:],feat_start)
                     if l.startswith("ORIGIN") or l.startswith("CONTIG")), len(lines))
    feature_lines = lines[feat_start:feat_end]
    current_type = current_location = None
    current_quals = {}
    def save():
        if not current_type or current_type not in WANTED or not current_location: return
        loc = current_location.replace(" ","")
        complement = "complement" in loc
        coords = re.findall(r'(\d+)\.\.(\d+)', loc)
        if not coords:
            single = re.findall(r'\d+', loc)
            if not single: return
            coords = [(single[0],single[0])]
        starts = [int(s) for s,e in coords]
        ends   = [int(e) for s,e in coords]
        start  = min(starts)-1; end = max(ends)
        strand = "-" if complement else "+"
        name = (current_quals.get("gene") or current_quals.get("product")
                or current_quals.get("note") or current_type)
        name = re.sub(r'\s+', ' ', name).strip()
        features.append({"type":current_type,"name":name,"start":start,
                          "end":end,"strand":strand,"length":end-start,
                          "minus":strand=="-"})
    i = 0
    while i < len(feature_lines):
        line = feature_lines[i]
        fm = re.match(r'^     (\S+)\s+(.+)$', line)
        if fm:
            save()
            current_type = fm.group(1)
            current_location = fm.group(2).strip()
            current_quals = {}
            while i+1 < len(feature_lines):
                nl = feature_lines[i+1]
                if re.match(r'^                     \S', nl) and not nl.strip().startswith('/'):
                    current_location += nl.strip(); i += 1
                else: break
        elif re.match(r'^                     /', line):
            qm = re.match(r'^                     /(\w+)="([^"]*)', line)
            if qm:
                key,val = qm.group(1), qm.group(2)
                while not line.rstrip().endswith('"'):
                    i += 1
                    if i >= len(feature_lines): break
                    line = feature_lines[i]
                    val += " " + line.strip().rstrip('"')
                current_quals[key] = val.strip()
        i += 1
    save()
    return features, genome_length

# ── Geometry helpers ──────────────────────────────────────────────────────────
def bp2rad(bp, genome_length):
    """Convert bp position to angle in radians (0=top, clockwise)."""
    return math.pi/2 - (bp/genome_length)*2*math.pi

def arc_polygon(start_bp, end_bp, genome_length, r_inner, r_outer, n=200):
    """Return (x,y) arrays for a filled annular arc."""
    a1 = bp2rad(start_bp, genome_length)
    a2 = bp2rad(end_bp,   genome_length)
    n  = max(8, int(n * abs(end_bp-start_bp) / genome_length))
    angles_fwd = np.linspace(a1, a2, n)
    angles_rev = np.linspace(a2, a1, n)
    ox = r_outer * np.cos(angles_fwd)
    oy = r_outer * np.sin(angles_fwd)
    ix = r_inner * np.cos(angles_rev)
    iy = r_inner * np.sin(angles_rev)
    return np.concatenate([ox,ix]), np.concatenate([oy,iy])

def draw_arc(ax, start, end, genome_length, r_in, r_out, colour, zorder=3):
    xs, ys = arc_polygon(start, end, genome_length, r_in, r_out)
    poly = plt.Polygon(list(zip(xs,ys)), closed=True,
                       facecolor=colour, edgecolor="white",
                       linewidth=0.4, zorder=zorder)
    ax.add_patch(poly)

def radial_label(ax, mid_bp, genome_length, r, text, fontsize,
                 bold=False, colour="#1a1a1a", tangential=False, flip=False):
    """Draw a label at radius r at position mid_bp.

    tangential=True  → text follows the arc curve (parallel to circle edge)
    tangential=False → text points radially outward (perpendicular to edge)
    """
    ang     = bp2rad(mid_bp, genome_length)
    ang_deg = math.degrees(ang)
    lx = r * math.cos(ang)
    ly = r * math.sin(ang)

    if tangential:
        # Normalise angle to -180..180 before computing rotation
        # bp2rad can return angles outside this range for features in the
        # lower half of the genome (bp > genome_length/2)
        ang_norm = ((ang_deg + 180) % 360) - 180
        rot = ang_norm - 90
        # If rotation would make text upside-down, flip 180
        if rot < -90 or rot > 90:
            rot += 180
        ha = "center"
        va = "bottom"
    else:
        # Radial: text points outward from circle centre
        if -90 <= ang_deg <= 90:
            rot = ang_deg
            ha  = "left"
        else:
            rot = ang_deg + 180
            ha  = "right"
        va = "center"

    ax.text(lx, ly, text, ha=ha, va=va,
            fontsize=fontsize, fontweight="bold" if bold else "normal",
            rotation=rot, rotation_mode="anchor",
            color=colour, zorder=6)

# ── Main plot ─────────────────────────────────────────────────────────────────
def plot(features, genome_length, title, out_path, dpi):

    # Separate feature types
    cds   = [f for f in features if f["type"] == "CDS"]
    rrna  = [f for f in features if f["type"] == "rRNA"]
    trna  = [f for f in features if f["type"] == "tRNA"]
    other = [f for f in features if f["type"] in
             ("misc_feature","D-loop","rep_origin")]

    print(f"  CDS: {len(cds)}  rRNA: {len(rrna)}  "
          f"tRNA: {len(trna)}  other: {len(other)}")

    fig, ax = plt.subplots(figsize=(14,14))
    ax.set_aspect("equal")
    lim = 2.7
    ax.set_xlim(-lim,lim); ax.set_ylim(-lim,lim)
    ax.axis("off")
    fig.patch.set_facecolor("white")

    # ── Radii ─────────────────────────────────────────────────────────────────
    # From outermost to innermost:
    #   CDS outer ring:  2.0 – 2.25
    #   rRNA outer ring: 2.0 – 2.25 (same band, different features)
    #   inner ring:      1.70 – 1.90  (tRNA ticks)
    #   control region:  1.45 – 1.60
    #   scale ring:      1.30

    R_CDS_OUT  = 2.25
    R_CDS_IN   = 1.95
    R_TRNA_OUT = 1.90
    R_TRNA_IN  = 1.78
    R_CTRL_OUT = 1.72
    R_CTRL_IN  = 1.58
    R_SCALE    = 1.45
    R_LABEL_CDS  = 2.38   # label radius for CDS
    R_LABEL_RRNA = 2.38
    R_LABEL_TRNA = 1.66
    R_LABEL_CTRL = 1.50

    # ── Backbone rings ────────────────────────────────────────────────────────
    for r, lw, col in [
        (R_CDS_OUT,  0.6, "#bbbbbb"),
        (R_CDS_IN,   0.4, "#cccccc"),
        (R_TRNA_IN,  0.4, "#cccccc"),
        (R_SCALE,    0.8, "#999999"),
    ]:
        ax.add_patch(plt.Circle((0,0), r, fill=False,
                                color=col, linewidth=lw, zorder=1))

    # ── CDS + rRNA arcs (outer band) ─────────────────────────────────────────
    for feat in cds + rrna:
        col   = gene_colour(feat["name"], feat["type"])
        draw_arc(ax, feat["start"], feat["end"], genome_length,
                 R_CDS_IN, R_CDS_OUT, col)
        # Label — only if feature is wide enough
        arc_frac = feat["length"] / genome_length
        if arc_frac > 0.015:
            sname = short_name(feat["name"], feat["type"])
            mid   = (feat["start"] + feat["end"]) / 2
            radial_label(ax, mid, genome_length, R_LABEL_CDS,
                         sname, fontsize=7.5, bold=True,
                         tangential=True, flip=feat.get("minus", False))

    # ── tRNA ticks (inner band) ───────────────────────────────────────────────
    for feat in trna:
        draw_arc(ax, feat["start"], feat["end"], genome_length,
                 R_TRNA_IN, R_TRNA_OUT, COLOURS["tRNA"])
        mid = (feat["start"] + feat["end"]) / 2
        sname = short_name(feat["name"], feat["type"])
        radial_label(ax, mid, genome_length, R_LABEL_TRNA,
                     sname, fontsize=5.5, colour="#555555",
                     tangential=True, flip=feat.get("minus", False))

    # ── Control region / D-loop / origins of replication ─────────────────────
    # MITOS2 annotates multiple overlapping OH origins within the D-loop.
    # Merge into one arc and plot in the outer ring with other major features.
    if other:
        dloop_start = min(f["start"] for f in other)
        dloop_end   = max(f["end"]   for f in other)
        draw_arc(ax, dloop_start, dloop_end, genome_length,
                 R_CDS_IN, R_CDS_OUT, COLOURS["DLOOP"])
        mid = (dloop_start + dloop_end) / 2
        radial_label(ax, mid, genome_length, R_LABEL_CDS,
                     "D-loop", fontsize=7.5, bold=True, tangential=True, flip=False)

    # ── Scale ring ticks ──────────────────────────────────────────────────────
    r_tick_in  = R_SCALE
    r_tick_out = R_SCALE + 0.06
    r_tick_lbl = R_SCALE + 0.13
    for bp in range(0, genome_length, 1000):
        ang  = bp2rad(bp, genome_length)
        major = (bp % 5000 == 0)
        r_out = r_tick_out + (0.04 if major else 0)
        ax.plot([r_tick_in*math.cos(ang), r_out*math.cos(ang)],
                [r_tick_in*math.sin(ang), r_out*math.sin(ang)],
                color="#555", lw=0.9 if major else 0.4, zorder=5)
        if major and bp > 0:
            ax.text(r_tick_lbl*math.cos(ang), r_tick_lbl*math.sin(ang),
                    f"{bp//1000} kb",
                    ha="center", va="center", fontsize=6, color="#444", zorder=6)

    # ── Centre text ───────────────────────────────────────────────────────────
    ax.text(0,  0.18, title, ha="center", va="center",
            fontsize=13, fontweight="bold", fontstyle="italic",
            color="#1a1a1a", zorder=10)
    ax.text(0, -0.18, f"mitochondrial genome\n{genome_length:,} bp",
            ha="center", va="center", fontsize=9, color="#555",
            style="italic", zorder=10, linespacing=1.6)

    # ── Legend ────────────────────────────────────────────────────────────────
    # Only show families actually present
    present_types = set()
    for f in features:
        t = f["type"]
        n = f["name"].upper()
        if t == "tRNA":   present_types.add("tRNA")
        elif t == "rRNA": present_types.add("rRNA")
        elif t in ("misc_feature","D-loop","rep_origin"):
            present_types.add("DLOOP")
        elif n.startswith("ND"):   present_types.add("ND")
        elif n.startswith("CO"):   present_types.add("COX")
        elif n.startswith("ATP"):  present_types.add("ATP")
        elif "CYTB" in n or "COB" in n: present_types.add("CYTB")

    legend_map = {
        "ND":"NADH dehydrogenase (ND1-6)",
        "COX":"Cytochrome oxidase (COX1-3)",
        "ATP":"ATP synthase (ATP6/8)",
        "CYTB":"Cytochrome b (CYTB)",
        "rRNA":"Ribosomal RNA (12S/16S)",
        "tRNA":"Transfer RNA (tRNA)",
        "DLOOP":"Control region / D-loop",
    }
    colour_map = {
        "ND":COLOURS["ND"],"COX":COLOURS["COX"],"ATP":COLOURS["ATP"],
        "CYTB":COLOURS["CYTB"],"rRNA":COLOURS["rRNA"],
        "tRNA":COLOURS["tRNA"],"DLOOP":COLOURS["DLOOP"],
    }

    handles = [
        mpatches.Patch(facecolor=colour_map[k], label=legend_map[k],
                       edgecolor="#aaa", linewidth=0.5)
        for k in ["ND","COX","ATP","CYTB","rRNA","tRNA","DLOOP"]
        if k in present_types
    ]
    ax.legend(handles=handles,
              loc="lower right", bbox_to_anchor=(1.28, 0.04),
              frameon=True, framealpha=0.97, edgecolor="#ccc",
              fontsize=9, title="Gene families", title_fontsize=9.5,
              handlelength=1.4, handleheight=1.1)

    plt.tight_layout(pad=0)
    plt.savefig(out_path, dpi=dpi, bbox_inches="tight",
                facecolor="white", edgecolor="none")
    plt.close()
    print(f"\nFigure saved → {out_path}")

# ── CLI ───────────────────────────────────────────────────────────────────────
if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--gff",   default=None, help="MITOS2 result.gff (preferred)")
    parser.add_argument("--gbf",   default=None, help="MitoZ .gbf file (fallback)")
    parser.add_argument("--fasta", default=None, help="Consensus FASTA (for genome length if GFF)")
    parser.add_argument("--out",   default="mitogenome_circular.png")
    parser.add_argument("--title", default="Plestiodon longirostris")
    parser.add_argument("--dpi",   type=int, default=300)
    args = parser.parse_args()

    if args.gff:
        # Try to get genome length from FASTA if provided
        genome_length = None
        if args.fasta:
            from Bio import SeqIO
            rec = next(SeqIO.parse(args.fasta, "fasta"))
            genome_length = len(rec.seq)
        features, gl = parse_gff(args.gff, genome_length)
        if gl: genome_length = gl
    elif args.gbf:
        features, genome_length = parse_gbf(args.gbf)
    else:
        sys.exit("ERROR: provide --gff or --gbf")

    if not features:
        sys.exit("ERROR: no features parsed")

    print(f"  Genome: {genome_length:,} bp  |  Features: {len(features)}")
    plot(features, genome_length, args.title, args.out, args.dpi)
