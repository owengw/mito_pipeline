#!/usr/bin/env Rscript
# =============================================================================
# plot_placement_tree.R — Brandley-style placement tree
# =============================================================================
suppressPackageStartupMessages({
  library(ape)
  library(ggtree)
  library(ggplot2)
  library(dplyr)
  library(stringr)
  library(optparse)
})

option_list <- list(
  make_option("--treefile", type="character"),
  make_option("--output",   type="character", default="placement_tree.pdf"),
  make_option("--width",    type="numeric",   default=10),
  make_option("--height",   type="numeric",   default=18)
)
opt <- parse_args(OptionParser(option_list=option_list))

# ── Load tree ─────────────────────────────────────────────────────────────────
tree <- read.tree(opt$treefile)
cat("Tips:", length(tree$tip.label), "\n")
cat("First 5 tips:", paste(head(tree$tip.label, 5), collapse=", "), "\n")

# ── Root on Eumeces ───────────────────────────────────────────────────────────
og_candidates <- c("Eumeces_schneiderii","Eumeces schneiderii",
                   "Scincella_lateralis","Scincella lateralis")
og_use <- og_candidates[og_candidates %in% tree$tip.label][1]
if (!is.na(og_use)) {
  tree <- root(tree, outgroup=og_use, resolve.root=TRUE)
  cat("Rooted on:", og_use, "\n")
}
# Always trim to keep only 2 outgroups (Eumeces + Scincella)
KEEP_OG <- c("Eumeces_schneiderii","Scincella_lateralis")
og_pat  <- paste0("Eurylepis|Mesoscincus|Anniella|Basiliscus|Bipes|",
                   "Teratoscincus|Aspidoscelis|Broadleysaurus|Xantusia|",
                   "Typhlosaurus|Janetaescincus|Melanoseps|Chalcides|",
                   "Madascincus|Grandidierina|Paracontias|Ophiomorus|",
                   "Mochlus|Emoia|Trachylepis|Brachymeles|Scincopus|",
                   "Scincus|Bipes|Broadleysaurus")
all_og  <- tree$tip.label[grepl(og_pat, tree$tip.label, ignore.case=TRUE)]
to_drop <- all_og[!all_og %in% KEEP_OG]
if (length(to_drop) > 0) {
  cat("Dropping", length(to_drop), "extra outgroup taxa
")
  tree <- drop.tip(tree, to_drop)
  cat("Tips after trim:", length(tree$tip.label), "
")
}
tree <- ladderize(tree, right=FALSE)

# ── Bootstrap values ──────────────────────────────────────────────────────────
parse_bs <- function(x) {
  if (is.na(x) || x == "") return(NA_real_)
  s <- as.character(x)
  if (grepl("/", s)) as.numeric(str_split(s,"/")[[1]][2])
  else               suppressWarnings(as.numeric(s))
}
n_tips  <- length(tree$tip.label)
bs_vals <- sapply(tree$node.label, parse_bs)

# ── MRCA helper ───────────────────────────────────────────────────────────────
get_mrca <- function(phy, patterns) {
  tips <- phy$tip.label[Reduce("|", lapply(patterns, function(p)
    grepl(p, phy$tip.label, ignore.case=TRUE)))]
  if (length(tips)==0) return(NULL)
  if (length(tips)==1) return(which(phy$tip.label==tips[1]))
  getMRCA(phy, tips)
}

# ── Tip display labels ────────────────────────────────────────────────────────
tip_df <- data.frame(label=tree$tip.label, stringsAsFactors=FALSE)
tip_df$display <- tip_df$label %>%
  str_replace("^Plestiodon[_ ]","P. ") %>%
  str_replace("^Eumeces[_ ]","E. ") %>%
  str_replace("^Scincella[_ ]","S. ") %>%
  str_replace_all("_"," ")

# ── Group definitions ─────────────────────────────────────────────────────────
GROUPS <- list(
  list(name="longirostris group", col="#2ca25f",
       pats=c("longirostris")),
  list(name="skiltonianus group", col="#8856a7",
       pats=c("skiltonianus","gilberti","lagunensis")),
  list(name="egregius group",     col="#31a354",
       pats=c("egregius","reynoldsi")),
  list(name="fasciatus group",    col="#3182bd",
       pats=c("Plestiodon_fasciatus","Plestiodon_laticeps","Plestiodon_inexpectatus",
               "Plestiodon_obsoletus","Plestiodon_septentrionalis",
               "Plestiodon_multivirgatus","Plestiodon_tetragrammus",
               "Plestiodon_anthracinus","Plestiodon_callicephalus")),
  list(name="brevirostris group", col="#e6550d",
       pats=c("sumichrasti","lynxe","dugesii","copei","brevirostris",
               "bilineatus","dicei","indubitus","ochoterenae",
               "parvulus","parviauriculatus")),
  list(name="latiscutatus group", col="#756bb1",
       pats=c("Plestiodon_barbouri","Plestiodon_elegans","Plestiodon_japonicus",
               "Plestiodon_latiscutatus","Plestiodon_marginatus",
               "Plestiodon_stimpsonii","Plestiodon_oshimensis",
               "Plestiodon_kuchinoshimensis","Plestiodon_takarai",
               "Plestiodon_finitimus","Plestiodon_leucostictus")),
  list(name="capito group",       col="#bcbddc",
       pats=c("capito","tunganus","liui")),
  list(name="chinensis group",    col="#fdae6b",
       pats=c("chinensis","kishinouyei","tamdaoensis"))
  # quadrilineatus is a single tip - no group label needed
)

# ── Assign tip colour ─────────────────────────────────────────────────────────
tip_df$tipcolour <- "#666666"
for (g in GROUPS) {
  hits <- Reduce("|", lapply(g$pats, function(p)
    grepl(p, tip_df$label, ignore.case=TRUE)))
  tip_df$tipcolour[hits] <- g$col
}

# ── Build groupOTU for branch colouring ───────────────────────────────────────
grp_list <- lapply(GROUPS, function(g) {
  tree$tip.label[Reduce("|", lapply(g$pats, function(p)
    grepl(p, tree$tip.label, ignore.case=TRUE)))]
})
names(grp_list) <- sapply(GROUPS, function(g) g$name)
grp_list <- grp_list[sapply(grp_list, length) > 0]
cat("Groups found:", paste(names(grp_list), collapse=", "), "\n")

tree_g <- groupOTU(tree, grp_list, group_name="grp")
grp_levels <- levels(attr(tree_g, "grp"))
cat("Group levels:", paste(grp_levels, collapse=", "), "\n")

# Map group names to hex colours directly — avoids scale_color_manual issues
grp_col_map <- c("0"="#333333")
for (g in GROUPS) grp_col_map[g$name] <- g$col

# Convert factor to hex colour vector on the tree data
tree_g_df <- fortify(tree_g)
tree_g_df$branch_col <- ifelse(
  as.character(tree_g_df$grp) %in% names(grp_col_map),
  grp_col_map[as.character(tree_g_df$grp)],
  "#333333"
)

# ── ggtree — use branch_col directly as colour ────────────────────────────────
p <- ggtree(tree_g, aes(color=I(branch_col)), linewidth=0.55,
            data=tree_g_df) %<+% tip_df +
  geom_tiplab(aes(label=display,
               fontface=ifelse(grepl("longirostris", label), "bold.italic", "italic")),
              color="black", size=2.6, offset=0.0008)

# ── Bootstrap circles at internal nodes ───────────────────────────────────────
# Access tree data for node coordinates
p_data <- p$data
p_data$ufb <- sapply(p_data$label, parse_bs)
node_data  <- p_data[!p_data$isTip & !is.na(p_data$ufb) & p_data$ufb >= 70, ]

if (nrow(node_data) > 0) {
  p <- p +
    geom_point(data=node_data[node_data$ufb >= 95, ],
               aes(x=x, y=y), inherit.aes=FALSE,
               shape=21, size=2.5, fill="black", color="black") +
    geom_point(data=node_data[node_data$ufb >= 70 & node_data$ufb < 95, ],
               aes(x=x, y=y), inherit.aes=FALSE,
               shape=21, size=2.5, fill="white", color="black", stroke=0.8) +
    geom_text(data=node_data,
              aes(x=x, y=y, label=round(ufb)),
              inherit.aes=FALSE,
              size=2.3, color="#333333",
              hjust=1.8, vjust=-0.3)
  cat("Bootstrap circles drawn:", nrow(node_data), "nodes >= 70%\n")
} else {
  cat("WARNING: No bootstrap values found >= 70%\n")
  cat("Sample node labels:", paste(head(p_data$label[!p_data$isTip], 5), collapse=", "), "\n")
}

# ── Group labels on internal branches ─────────────────────────────────────────
for (g in GROUPS) {
  nd <- get_mrca(tree_g, g$pats)
  if (is.null(nd)) next
  nd_data <- p_data[p_data$node == nd, ]
  if (nrow(nd_data) == 0) next
  pa      <- nd_data$parent[1]
  pa_data <- p_data[p_data$node == pa, ]
  if (nrow(pa_data) == 0) next
  branch_x <- (nd_data$x[1] + pa_data$x[1]) / 2
  branch_y <- nd_data$y[1]
  # White background for legibility
  p <- p +
    annotate("label", x=branch_x, y=branch_y + 0.3,
             label=g$name, color=g$col,
             size=2.0, fontface="italic",
             vjust=0, hjust=0.5,
             linewidth=0, fill="white", alpha=0.85)
}

# ── Clade circle labels ────────────────────────────────────────────────────────
CLADES <- list(
  # C = North American clade (use most distant members to find MRCA)
  list(lbl="C",  col="#333333",
       pats=c("Plestiodon_longirostris","Plestiodon_sumichrasti",
              "Plestiodon_anthracinus","Plestiodon_multivirgatus")),
  list(lbl="C1", col="#e6550d",
       pats=c("sumichrasti","lynxe","dugesii","copei","brevirostris",
              "bilineatus","dicei","indubitus","ochoterenae","parvulus",
              "parviauriculatus")),
  list(lbl="C2", col="#2ca25f", pats=c("longirostris")),
  list(lbl="C3", col="#8856a7", pats=c("skiltonianus","gilberti","lagunensis")),
  list(lbl="C4", col="#31a354", pats=c("egregius","reynoldsi")),
  list(lbl="C5", col="#3182bd",
       pats=c("Plestiodon_fasciatus","Plestiodon_laticeps","Plestiodon_inexpectatus",
              "Plestiodon_obsoletus","Plestiodon_septentrionalis",
              "Plestiodon_multivirgatus","Plestiodon_tetragrammus",
              "Plestiodon_anthracinus","Plestiodon_callicephalus")),
  list(lbl="B",  col="#756bb1",
       pats=c("Plestiodon_barbouri","Plestiodon_elegans","Plestiodon_japonicus",
              "Plestiodon_latiscutatus","Plestiodon_marginatus",
              "Plestiodon_stimpsonii","Plestiodon_oshimensis",
              "Plestiodon_kuchinoshimensis","Plestiodon_takarai",
              "Plestiodon_finitimus","Plestiodon_leucostictus",
              "Plestiodon_capito","Plestiodon_tunganus")),
  list(lbl="B1", col="#bcbddc", pats=c("capito","tunganus","liui")),
  list(lbl="A",  col="#fdae6b",
       pats=c("Plestiodon_chinensis","Plestiodon_kishinouyei",
              "Plestiodon_tamdaoensis"))
)

# Clade label positioning
LARGE_CLADES   <- c("C", "B", "A")
# Y offsets to separate overlapping labels (C4 up, C5 down)
CLADE_Y_OFFSET <- c("C"=0,"C1"=0,"C2"=0,"C3"=0,
                     "C4"=-0.4,"C5"=-0.3,
                     "B"=0,"B1"=0,"A"=0)
CLADE_X_FRAC   <- c("C"=0.4,"C1"=0.4,"C2"=0.4,"C3"=0.4,
                     "C4"=0.4,"C5"=0.4,
                     "B"=0.5,"B1"=0.4,"A"=0.5)
# Absolute x override for C — place it well left of bootstrap value
CLADE_X_ABS    <- c("C"=0.16)

for (cl in CLADES) {
  nd <- get_mrca(tree_g, cl$pats)
  if (is.null(nd)) next
  nd_data <- p_data[p_data$node == nd, ]
  if (nrow(nd_data) == 0) next
  cx <- nd_data$x[1]
  cy <- nd_data$y[1]
  # Move onto stem branch
  pa_data <- p_data[p_data$node == nd_data$parent[1], ]
  if (nrow(pa_data) > 0) {
    if (cl$lbl %in% names(CLADE_X_ABS)) {
      cx <- CLADE_X_ABS[cl$lbl]
    } else {
      frac <- if (cl$lbl %in% names(CLADE_X_FRAC)) CLADE_X_FRAC[cl$lbl] else 0.4
      cx   <- cx + frac * (pa_data$x[1] - cx)
    }
  }
  y_off <- if (cl$lbl %in% names(CLADE_Y_OFFSET)) CLADE_Y_OFFSET[cl$lbl] else 0
  if (cl$lbl %in% c("C","C4","C5","B")) cat(sprintf("Clade %s: cx=%.3f cy=%.3f y_off=%.1f\n", cl$lbl, cx, cy, y_off))
  p <- p +
    annotate("point", x=cx, y=cy+y_off, shape=21, size=5.5,
             fill="white", color=cl$col, stroke=0.8) +
    annotate("text",  x=cx, y=cy+y_off, label=cl$lbl,
             size=2.2, color=cl$col, fontface="bold", vjust=0.5)
}

# ── Scale bar + theme ─────────────────────────────────────────────────────────
p <- p +
  geom_treescale(x=0, y=-2, width=0.05,
                 label="0.05 subs/site", fontsize=2.5) +
  theme_tree2() +
  theme(
    plot.margin      = margin(5, 30, 5, 5),
    legend.position  = "none",
    axis.text.x      = element_blank(),
    axis.ticks.x     = element_blank(),
    panel.background = element_rect(fill="white"),
    plot.background  = element_rect(fill="white")
  )

# ── Save ──────────────────────────────────────────────────────────────────────
ext <- tolower(tools::file_ext(opt$output))
if (ext=="pdf") {
  ggsave(opt$output, p, width=opt$width, height=opt$height,
         device="pdf", useDingbats=FALSE)
} else if (ext=="svg") {
  ggsave(opt$output, p, width=opt$width, height=opt$height, device="svg")
} else {
  ggsave(opt$output, p, width=opt$width, height=opt$height,
         dpi=300, bg="white")
}
cat(sprintf("Tree saved -> %s\n", opt$output))
