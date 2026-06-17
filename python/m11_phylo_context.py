#!/usr/bin/env python3
"""m11_phylo_context.py — Generate Brandley 2012 phylogenetic context HTML page."""
import sys

outfile = sys.argv[1]
species = sys.argv[2]

html = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<title>Phylogenetic Context — Plestiodon longirostris</title>
<style>
  * { box-sizing:border-box; margin:0; padding:0 }
  body { background:#0f172a; color:#e2e8f0;
         font-family:'Courier New',monospace; padding:24px; max-width:900px }
  h1   { color:#f97316; font-size:18px; letter-spacing:1px; margin-bottom:6px }
  h2   { color:#e2e8f0; font-size:14px; margin:20px 0 8px }
  p    { color:#94a3b8; font-size:12px; line-height:1.8; margin-bottom:10px }
  .card { background:#0a1628; border:1px solid #1e293b; border-radius:8px;
          padding:18px; margin-bottom:16px }
  .highlight { color:#f97316; font-style:italic }
  .ref  { color:#475569; font-size:11px; margin-top:8px; padding-top:8px;
          border-top:1px solid #1e293b }
  .clade-box { background:#1e293b; border-left:3px solid #f97316;
               padding:12px 16px; margin:12px 0; border-radius:0 6px 6px 0 }
  .clade-box b { color:#f97316 }
  ul { padding-left:20px; color:#94a3b8; font-size:12px; line-height:2 }
  li b { color:#e2e8f0 }
  .doi  { color:#3b82f6; font-size:11px }
</style>
</head>
<body>
<h1>Phylogenetic Context — <i>Plestiodon longirostris</i></h1>
<p style="color:#475569;font-size:11px;margin-bottom:16px">
  Interspecific placement from Brandley et al. (2012) · Intraspecific diversity from this study
</p>

<div class="card">
  <h2>Genus-level placement</h2>
  <p>
    <i class="highlight">Plestiodon longirostris</i> Cope, 1861 is a Bermudian endemic skink and
    the sole member of the <b>longirostris species group</b> (clade C2). Based on a nine-locus
    Bayesian phylogenetic analysis of 38 of 43 described <i>Plestiodon</i> species,
    Brandley et al. (2012) placed <i>P. longirostris</i> as a distinct early-diverging lineage
    within the exclusively North and Middle American clade (clade C), most likely sister to the
    western North American <i>skiltonianus</i> group (clade C3; PP = 0.87), though this
    relationship is not strongly supported.
  </p>
  <div class="clade-box">
    <b>Clade C (North &amp; Middle America + Bermuda)</b><br>
    &nbsp;&nbsp;├── C1: brevirostris group (central Mexican highlands)<br>
    &nbsp;&nbsp;├── <b style="color:#f97316">C2: longirostris group — <i>P. longirostris</i> (Bermuda) ★</b><br>
    &nbsp;&nbsp;├── C3: skiltonianus group (western North America)<br>
    &nbsp;&nbsp;├── C4: egregius + reynoldsi (Florida endemics)<br>
    &nbsp;&nbsp;└── C5: fasciatus group (large-bodied North American species)
  </div>
  <p>
    <i>P. longirostris</i> is described as representing "one of the oldest extant lineages
    of North American skinks", estimated to have diverged approximately 12–20 million years ago
    (Brandley et al. 2010, 2011), predating the formation of modern Bermuda (~1–2 Mya) by an
    order of magnitude. The island is described as "a life raft for an ancient lizard lineage"
    (Brandley et al. 2010).
  </p>
  <p class="ref">
    Brandley et al. (2010) <i>PLoS ONE</i> 5:e11375 ·
    Brandley et al. (2011) <i>Syst Biol</i> 60:3–15 ·
    Brandley et al. (2012) <i>Zool J Linn Soc</i> 165:163–189
    <span class="doi">doi:10.1111/j.1096-3642.2011.00801.x</span>
  </p>
</div>

<div class="card">
  <h2>What this study adds</h2>
  <p>
    Brandley et al. (2012) used only <b>two individuals</b> from Castle Island for
    <i>P. longirostris</i>. The present study characterises intraspecific mitochondrial
    diversity across <b>198 individuals</b> sampled from four Bermuda populations:
    Santo Island (SI), North Shore (NS), Castle Harbour Island (CAI), and Somerset Bridge (SB).
  </p>
  <ul>
    <li><b>Intraspecific phylogeny</b> — whole-mitogenome IQ-TREE ML tree of all 198 samples</li>
    <li><b>Population structure</b> — FST, AMOVA, π and Tajima's D per population</li>
    <li><b>Haplotype network</b> — D-loop TCS network showing population connectivity</li>
    <li><b>Demographic history</b> — Bayesian Skyline Plot (CYTB) using BEAST2</li>
    <li><b>Selection</b> — dN/dS (yn00 + codeml branch model) and McDonald-Kreitman test</li>
  </ul>
  <p style="margin-top:10px">
    This represents the first comprehensive population genomic characterisation of
    <i>P. longirostris</i>, a species of conservation concern restricted to Bermuda.
  </p>
</div>

<div class="card">
  <h2>Conservation context</h2>
  <p>
    <i>Plestiodon longirostris</i> is classified as <b>Endangered</b> on the IUCN Red List,
    with a restricted range limited to small islets and coastal areas of Bermuda.
    Its ~12–20 Myr divergence from mainland relatives makes it irreplaceable from
    an evolutionary perspective. Population-level mitogenomic data from this study
    provide a baseline for monitoring genetic diversity and connectivity among
    the four sampled populations.
  </p>
</div>

</body>
</html>"""

with open(outfile, "w") as f:
    f.write(html)
print(f"Phylogenetic context page → {outfile}")