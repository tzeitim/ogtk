# %% [markdown]
# # 13 — Algorithmic infographic
#
# Self-contained visual explanation of the chimera-detection algorithm.
# Saved as `figures/algorithm_infographic.svg` and `.png`.

# %%
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle

FIG_OUT = Path(__file__).parent / "figures"
FIG_OUT.mkdir(parents=True, exist_ok=True)

COL_INTBC   = "#9467bd"
COL_META    = "#1f77b4"
COL_TRIPLET = "#d62728"
COL_REAL    = "#2ca02c"
COL_CHIMERA = "#ff7f0e"
COL_PANEL_BG = "#fafafa"
COL_PANEL_BORDER = "#bbbbbb"

# Layout in a 100 × 200 coordinate space.
fig = plt.figure(figsize=(10, 17))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 100)
ax.set_ylim(0, 200)
ax.axis("off")


def panel_box(y_top: float, height: float, title: str, title_color: str = "#1d39c4"):
    box = FancyBboxPatch(
        (3, y_top - height), 94, height,
        boxstyle="round,pad=0.5,rounding_size=1.5",
        facecolor=COL_PANEL_BG, edgecolor=COL_PANEL_BORDER, lw=1.2,
    )
    ax.add_patch(box)
    ax.text(5.5, y_top - 2.5, title, fontsize=12, fontweight="bold",
            color=title_color, ha="left", va="top")


def draw_cassette(y, x0=8, color_overrides=None):
    overrides = color_overrides or {}
    components = [
        ("intBC", COL_INTBC, 4),
        ("T", COL_TRIPLET, 1.5),
        ("META01", COL_META, 4),
        ("T", COL_TRIPLET, 1.5),
        ("META02", COL_META, 4),
        ("T", COL_TRIPLET, 1.5),
        ("META03", COL_META, 4),
        ("T", COL_TRIPLET, 1.5),
        ("META04", COL_META, 4),
        ("T", COL_TRIPLET, 1.5),
    ]
    x = x0
    for i, (label, col, w) in enumerate(components):
        col_use = overrides.get(i, col)
        ax.add_patch(Rectangle((x, y), w, 2.5, facecolor=col_use, edgecolor="black", lw=0.6))
        if (label.startswith("META") or label == "intBC") and col_use not in ("#cccccc", "#e0e0e0"):
            ax.text(x + w/2, y + 1.25, label, ha="center", va="center",
                    fontsize=7.5, color="white", fontweight="bold")
        x += w + 0.3


# ---------- TITLE ----------
ax.text(50, 196, "Chimera Detection in PEtracer Single-Cell Libraries",
        ha="center", va="center", fontsize=16, fontweight="bold")
ax.text(50, 192, "Algorithmic overview — Phase A",
        ha="center", va="center", fontsize=11, color="#555")


# ---------- PANEL 1 ----------
P1_TOP = 188
P1_H   = 50
panel_box(P1_TOP, P1_H, "1. The cassette and the chimera problem")

ax.text(8, 181, "Cassette structure (5mer):", fontsize=9.5, fontweight="bold", color="#333")
draw_cassette(176)
ax.text(50, 173.5,
        "intBC = integration barcode (one per cell-line integration)\n"
        "META* = edited target site;  T = triplet repeat (PCR template-switch + DNA-repair hotspot)",
        ha="center", va="top", fontsize=8.5, color="#555")

ax.text(8, 168, "Two reads of identical length, indistinguishable by length alone:",
        fontsize=9.5, fontweight="bold", color="#333")

# Real read: META02 deleted in vivo
ax.text(8, 164, "Real read", fontsize=9, color=COL_REAL, fontweight="bold")
ax.text(8, 161.7, "in-cell single-strand annealing\nacross META02 triplets", fontsize=7.5,
        color="#555", linespacing=1.1)
draw_cassette(159, x0=43, color_overrides={
    3: "#cccccc", 4: "#cccccc", 5: "#cccccc",   # triplet+META02+triplet greyed
})

# Chimera read: PCR template switch
ax.text(8, 154, "PCR chimera", fontsize=9, color=COL_CHIMERA, fontweight="bold")
ax.text(8, 151.7, "template switch at META02 triplet:\nintBC X start + intBC Y end", fontsize=7.5,
        color="#555", linespacing=1.1)
draw_cassette(149, x0=43, color_overrides={
    6: "#666666", 7: "#cc0000", 8: "#666666",   # META03/triplet/META04 from molecule Y
})

# Punchline
ax.add_patch(FancyBboxPatch((8, 142.5), 84, 4.2, boxstyle="round,pad=0.3", facecolor="#fff7e6", edgecolor="#a06000"))
ax.text(50, 144.6,
        "Length is uninformative.  We need sequence content + intBC-level reproducibility.",
        ha="center", va="center", fontsize=10, fontweight="bold", color="#a06000")


# ---------- PANEL 2 ----------
P2_TOP = 137
P2_H   = 38
panel_box(P2_TOP, P2_H, "2. Build a per-intBC validated reference  (one-time, from bulk libraries)",
          title_color="#7cb305")

ax.text(8, 131, "For each (intBC, transition, consensus_seq), count distinct UMIs in the bulks supporting it:",
        fontsize=9, color="#333")

table_y = 127
cols = ["intBC", "transition", "consensus_seq (de-Bruijn assembled)", "n_UMIs", "verdict"]
col_xs = [8, 22, 42, 70, 81]
for x, c in zip(col_xs, cols):
    ax.text(x, table_y, c, fontsize=8.5, fontweight="bold", color="#333")
ax.add_patch(Rectangle((6, table_y - 0.6), 88, 0.15, facecolor="#666"))

rows = [
    ("intBC-X", "META01 → META02", '"AGAAGCC...AAATCCT"',  "47", "✓ canonical (real)",        COL_REAL),
    ("intBC-X", "META01 → META03", '"AGAAGCC...skip-pat"', "38", "✓ skip (real biology)",     COL_REAL),
    ("intBC-X", "META02 → META04", '"random_chunk"',       "1",  "✗ singleton (chimera)",     COL_CHIMERA),
    ("intBC-Y", "META01 → META02", '"different_seq..."',   "23", "✓ canonical (real)",        COL_REAL),
]
for i, (a, b, c, d, e, col) in enumerate(rows):
    y = table_y - 2 - i * 1.7
    ax.text(col_xs[0], y, a, fontsize=8, color="#222")
    ax.text(col_xs[1], y, b, fontsize=8, color="#222")
    ax.text(col_xs[2], y, c, fontsize=7.6, color="#444", family="monospace")
    ax.text(col_xs[3], y, d, fontsize=8, color="#222")
    ax.text(col_xs[4], y, e, fontsize=8, color=col, fontweight="bold")

ax.add_patch(FancyBboxPatch((8, 109.5), 84, 4.2, boxstyle="round,pad=0.3",
                              facecolor="#fcffe6", edgecolor="#7cb305"))
ax.text(50, 111.6,
        "Filter: keep entries with ≥ 3 UMIs of the same intBC in the same library.",
        ha="center", va="center", fontsize=9.5, color="#5a8a00", fontweight="bold")

ax.text(50, 105,
        "Validated reference: 14,501 entries × 100 intBCs   "
        "(13,745 canonical + 756 reproducible biological skips)",
        ha="center", fontsize=9, fontweight="bold", color="#7cb305")


# ---------- PANEL 3 ----------
P3_TOP = 99
P3_H   = 32
panel_box(P3_TOP, P3_H, "3. Score each SC (cell, intBC) pair against the validated reference",
          title_color="#c41d7f")

ax.text(8, 93,
        "Pool reads at the (cell, intBC) level (since SC reads-per-UMI median = 1)\n"
        "and pick a consensus chain via the recommended graph_max_weight strategy\n"
        "(max-weighted path through META-state DAG; no Frankenstein chains; AUROC = 0.83).",
        fontsize=9, color="#333", linespacing=1.3, va="top")

# Formula
ax.text(50, 84.5,
        "validated_match_fraction (vmf)  =  (reads whose (intBC, transition, consensus_seq) ∈ ref)  /  total reads",
        ha="center", fontsize=9.5, color="#222", family="monospace")

# Two examples
ax.text(8, 82, "Examples:", fontsize=9.5, fontweight="bold", color="#333")

ax.add_patch(FancyBboxPatch((8, 73.5), 40, 6.5, boxstyle="round,pad=0.3",
                              facecolor="#e8f5e8", edgecolor=COL_REAL, lw=1.5))
ax.text(28, 78.8, "Cell α, intBC-X", ha="center", fontsize=9.5, fontweight="bold", color=COL_REAL)
ax.text(28, 76.7, "10 of 12 reads match reference", ha="center", fontsize=9, color="#222")
ax.text(28, 74.7, "vmf = 0.83  →  REAL", ha="center", fontsize=9.5, fontweight="bold", color=COL_REAL)

ax.add_patch(FancyBboxPatch((52, 73.5), 40, 6.5, boxstyle="round,pad=0.3",
                              facecolor="#fff0e0", edgecolor=COL_CHIMERA, lw=1.5))
ax.text(72, 78.8, "Cell β, intBC-X", ha="center", fontsize=9.5, fontweight="bold", color=COL_CHIMERA)
ax.text(72, 76.7, "1 of 8 reads matches reference", ha="center", fontsize=9, color="#222")
ax.text(72, 74.7, "vmf = 0.13  →  CHIMERA-SUSPECT", ha="center", fontsize=9.5, fontweight="bold", color=COL_CHIMERA)


# ---------- PANEL 4 ----------
P4_TOP = 65
P4_H   = 38
panel_box(P4_TOP, P4_H, "4. Validate against gold-standard truth and apply downstream",
          title_color="#531dab")

# Left: validation
ax.text(8, 58, "Independent gold standard", fontsize=10, fontweight="bold", color="#531dab")
ax.text(8, 55.5,
        "Each cell originated from one cell line.\n"
        "4T1 has 30 unique intBCs; F7 has 70.\n"
        "(cell, intBC) pairs where the intBC's\n"
        "cell line ≠ the cell's classified cell line\n"
        "= cross-line contamination (truth label).",
        fontsize=8.5, color="#444", linespacing=1.4, va="top")

ax.add_patch(FancyBboxPatch((8, 33.5), 40, 8, boxstyle="round,pad=0.3",
                              facecolor="#f9f0ff", edgecolor="#531dab", lw=1.5))
ax.text(28, 39, "Result on s3_3c (graph_max_weight)", ha="center", fontsize=9.5, fontweight="bold", color="#531dab")
ax.text(28, 37.2, "AUROC = 0.83  (vs 0.73 baseline)", ha="center", fontsize=9.5, fontweight="bold", color="#531dab")
ax.text(28, 35.4, "CONSISTENT mean vmf = 0.96", ha="center", fontsize=8.5, color="#531dab")
ax.text(28, 34.2, "INCONSISTENT mean vmf = 0.60", ha="center", fontsize=8.5, color="#531dab")

# Right: downstream
ax.text(52, 58, "Apply as a per-(cell, intBC) filter", fontsize=10, fontweight="bold", color="#c41d7f")
ax.text(52, 55.5,
        "Annotate alleles_pl with vmf,\n"
        "filter at vmf ≥ 0.3 (F1-optimal),\n"
        "feed cleaned table into Cassiopeia.",
        fontsize=8.5, color="#444", linespacing=1.4, va="top")

ax.add_patch(FancyBboxPatch((52, 33.5), 40, 8, boxstyle="round,pad=0.3",
                              facecolor="#fff0f6", edgecolor="#c41d7f", lw=1.5))
ax.text(72, 39, "Impact on s3_3c (vmf ≥ 0.3, graph_max_weight)", ha="center", fontsize=9, fontweight="bold", color="#c41d7f")
ax.text(72, 37.2, "94.8 % allele retention", ha="center", fontsize=8.5, color="#c41d7f")
ax.text(72, 35.7, "95.8 % cell retention", ha="center", fontsize=8.5, color="#c41d7f")
ax.text(72, 34.2, "median intBCs/cell:  4 → 3", ha="center", fontsize=8.5, color="#c41d7f")


# ---------- LEGEND ----------
P5_TOP = 25
P5_H   = 18
panel_box(P5_TOP, P5_H, "Legend", title_color="#666")

# Row 1
ax.add_patch(Rectangle((8, 17), 4, 2.5, facecolor=COL_INTBC, edgecolor="black", lw=0.5))
ax.text(13.5, 18.25, "intBC (integration barcode)", fontsize=9, va="center")
ax.add_patch(Rectangle((40, 17), 4, 2.5, facecolor=COL_META, edgecolor="black", lw=0.5))
ax.text(45.5, 18.25, "META (edited target site)", fontsize=9, va="center")
ax.add_patch(Rectangle((72, 17), 4, 2.5, facecolor=COL_TRIPLET, edgecolor="black", lw=0.5))
ax.text(77.5, 18.25, "triplet (chimera + repair hotspot)", fontsize=9, va="center")

# Row 2
ax.add_patch(Rectangle((8, 12), 4, 2.5, facecolor=COL_REAL, edgecolor="black", lw=0.5))
ax.text(13.5, 13.25, "real signal", fontsize=9, va="center", color=COL_REAL, fontweight="bold")
ax.add_patch(Rectangle((40, 12), 4, 2.5, facecolor=COL_CHIMERA, edgecolor="black", lw=0.5))
ax.text(45.5, 13.25, "chimera-suspect", fontsize=9, va="center", color=COL_CHIMERA, fontweight="bold")
ax.add_patch(Rectangle((72, 12), 4, 2.5, facecolor="#cccccc", edgecolor="black", lw=0.5))
ax.text(77.5, 13.25, "deleted / absent region", fontsize=9, va="center", color="#666")

# Footer
ax.text(50, 5.5,
        "analyses/bayes_chimera/  ·  see summary.md and PHASE_A_REPORT.md for full discussion",
        ha="center", va="center", fontsize=8.5, color="#888", style="italic")


fig.savefig(FIG_OUT / "algorithm_infographic.svg", bbox_inches="tight", facecolor="white")
fig.savefig(FIG_OUT / "algorithm_infographic.png", dpi=150, bbox_inches="tight", facecolor="white")
plt.close(fig)
print(f"wrote algorithm_infographic.svg + .png to {FIG_OUT}")
