#!/usr/bin/env python3

from pathlib import Path

from Bio import Phylo
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import cm
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from scipy.interpolate import RBFInterpolator


DIR = Path(__file__).resolve().parent

HOST_ORDER = [
    "sen", "eco", "cwk", "ecl", "kpn", "cfr", "sma",
    "eta", "pat", "pmir", "sone", "pfl", "ppu",
]

HOST_LABELS = {
    "sen": "Salmonella enterica",
    "eco": "Escherichia coli",
    "cwk": "Citrobacter werkmanii",
    "ecl": "Enterobacter cloacae",
    "kpn": "Klebsiella pneumoniae",
    "cfr": "Citrobacter freundii",
    "sma": "Serratia marcescens",
    "eta": "Edwardsiella tarda",
    "pat": "Pectobacterium atrosepticum",
    "pmir": "Proteus mirabilis",
    "sone": "Shewanella oneidensis",
    "pfl": "Pseudomonas fluorescens",
    "ppu": "Pseudomonas putida",
}

HIGHLIGHTS = {
    "amb": ("PRDamber (generalist)", "#D88400"),
    "obs": ("PRDobsidian (generalist)", "#20242B"),
    "cer": ("PRDcerulean (specialist)", "#2878B5"),
}


def plot_panel_a(ax, fig):
    df = pd.read_csv(DIR / "pOXA48_fitness.tsv", sep="\t").sort_values("phylo_coord")
    df["fitness"] = df["fitness_effect"] + 1.0
    tree = Phylo.read(DIR / "pOXA48_host_tree.nwk", "newick")

    coord_map = df.set_index("strain")["phylo_coord"].to_dict()
    species_map = df.set_index("strain")["species"].to_dict()

    spread = 2.2
    pad_y_min, pad_y_max = 0.55, 1.45
    x = df["phylo_coord"].to_numpy(float) * spread
    y = np.full(len(df), 1.0)
    z = df["fitness"].to_numpy(float)

    edge_x = np.linspace(x.min(), x.max(), 160)
    fit_pts = np.vstack([
        np.column_stack([x, y]),
        np.column_stack([edge_x, np.full(160, pad_y_min)]),
        np.column_stack([edge_x, np.full(160, pad_y_max)]),
    ])
    rbf = RBFInterpolator(
        fit_pts, np.concatenate([z - 1.0, np.zeros(320)]),
        kernel="thin_plate_spline", smoothing=0.001,
    )

    x_grid = np.linspace(x.min(), x.max(), 240)
    y_grid = np.linspace(pad_y_min, pad_y_max, 120)
    xg, yg = np.meshgrid(x_grid, y_grid)
    z_surf = rbf(np.column_stack([xg.ravel(), yg.ravel()])).reshape(xg.shape) + 1.0
    pt_surf = rbf(np.column_stack([x, y])) + 1.0

    zmin = float(np.nanmin([z.min(), z_surf.min()]))
    zmax = float(np.nanmax([z.max(), z_surf.max()]))
    zpad = max(0.035, (zmax - zmin) * 0.08)
    tree_z = zmin - zpad - 0.12

    neutral = float(np.clip((1.0 - zmin) / (zmax - zmin), 0.001, 0.999))
    cmap = LinearSegmentedColormap.from_list(
        "fitness_gyr",
        [
            (0.00, "#6BA193"),
            (max(0.001, neutral * 0.62), "#6BA193"),
            (neutral, "#F4E6B5"),
            (min(0.999, neutral + (1.0 - neutral) * 0.35), "#CA572B"),
            (1.00, "#CA572B"),
        ],
    )
    norm = Normalize(vmin=zmin, vmax=zmax)

    ax.plot_surface(xg, yg, z_surf, cmap=cmap, norm=norm, linewidth=0,
                    antialiased=True, shade=False, alpha=0.72)

    nudge = max(0.006, (zmax - zmin) * 0.018)
    ax.plot(x, y, pt_surf + nudge * 0.85, color="#202428", linewidth=0.75, alpha=0.85)
    ax.scatter(x, y, pt_surf + nudge * 0.72, c="white", s=46, linewidth=0, depthshade=False)
    ax.scatter(x, y, pt_surf + nudge, c=z, cmap=cmap, norm=norm, s=32,
               edgecolor="#202428", linewidth=0.45, depthshade=False)

    # Host phylogeny on bottom plane
    depths = tree.depths()
    max_depth = max(depths.values())
    tx, ty = {}, {}

    def set_pos(clade):
        if clade.is_terminal():
            tx[clade] = coord_map[clade.name] * spread
        else:
            for c in clade.clades:
                set_pos(c)
            tx[clade] = float(np.mean([tx[c] for c in clade.clades]))
        ty[clade] = pad_y_min + depths.get(clade, 0.0) / max_depth * 0.75

    set_pos(tree.root)

    def draw_branches(clade):
        for child in clade.clades:
            ax.plot([tx[child], tx[child]], [ty[clade], ty[child]], [tree_z, tree_z],
                    color="#202428", linewidth=0.58)
            ax.plot([tx[clade], tx[child]], [ty[clade], ty[clade]], [tree_z, tree_z],
                    color="#202428", linewidth=0.58)
            draw_branches(child)

    draw_branches(tree.root)
    tips = tree.get_terminals()
    fit_by_strain = df.set_index("strain")["fitness"].to_dict()
    ax.scatter([tx[t] for t in tips], [ty[t] for t in tips], [tree_z] * len(tips),
               s=7, c=[fit_by_strain[t.name] for t in tips], cmap=cmap, norm=norm,
               edgecolor="#202428", linewidth=0.25, depthshade=False)

    ticks, labels = [], []
    for sp, label in [("Klebsiella pneumoniae", "Klebsiella"), ("Escherichia coli", "Escherichia")]:
        strains = [s for s, val in species_map.items() if val == sp]
        ticks.append(float(np.mean([coord_map[s] for s in strains])) * spread)
        labels.append(label)

    ax.set_xlim(x_grid.min(), x_grid.max())
    ax.set_ylim(pad_y_min, pad_y_max)
    ax.set_zlim(tree_z - 0.015, zmax + zpad * 0.25)
    ax.set_xlabel("Intracellular environment", labelpad=14)
    ax.set_ylabel("")
    ax.set_zlabel("Fitness", labelpad=5)
    ax.set_yticks([])
    ax.set_xticks(ticks)
    ax.set_xticklabels(labels, rotation=13, ha="center", fontstyle="italic")
    ax.view_init(elev=27, azim=-61)
    ax.set_box_aspect((1.6, 0.55, 0.95))
    ax.zaxis._axinfo["juggled"] = (1, 2, 0)
    ax.xaxis.line.set_linewidth(0.45)
    ax.yaxis.line.set_linewidth(0.45)
    ax.zaxis.line.set_linewidth(1.15)
    ax.text2D(-0.04, 1.0, "(a)", transform=ax.transAxes, fontsize=10, fontweight="bold")

    mappable = cm.ScalarMappable(norm=norm, cmap=cmap)
    mappable.set_array(z)
    cbar = fig.colorbar(mappable, ax=ax, shrink=0.58, pad=0.05, aspect=18)
    cbar.ax.tick_params(labelsize=6, length=2)


def clade_height(clade, heights):
    if clade.is_terminal():
        heights[clade] = 0
    else:
        heights[clade] = 1 + max(clade_height(c, heights) for c in clade.clades)
    return heights[clade]


def plot_panel_b(ax_tree, ax):
    scores = pd.read_csv(DIR / "tectivirus_scores.tsv", sep="\t")
    scores = scores[(scores["phage"] != "-") & scores["strain"].isin(HOST_ORDER)].copy()
    scores["fitness"] = scores["las"].clip(lower=0) / 100.0
    mat = scores.pivot(index="phage", columns="strain", values="fitness").reindex(columns=HOST_ORDER)
    tree = Phylo.read(DIR / "tectivirus_16S.tree", "newick")

    tip_x = {h: i for i, h in enumerate(HOST_ORDER)}
    node_x, heights = {}, {}

    def set_x(clade):
        if clade.is_terminal():
            node_x[clade] = tip_x[clade.name]
        else:
            node_x[clade] = float(np.mean([set_x(c) for c in clade.clades]))
        return node_x[clade]

    set_x(tree.root)
    root_h = clade_height(tree.root, heights)

    def draw_clade(clade):
        if clade.is_terminal():
            return
        cx = [node_x[c] for c in clade.clades]
        ax_tree.plot([min(cx), max(cx)], [heights[clade], heights[clade]], color="#34393C", linewidth=0.62)
        for c in clade.clades:
            ax_tree.plot([node_x[c], node_x[c]], [heights[c], heights[clade]], color="#34393C", linewidth=0.62)
            draw_clade(c)

    draw_clade(tree.root)
    ax_tree.scatter(np.arange(13), np.zeros(13), s=5, color="#34393C", zorder=3)
    ax_tree.set_xlim(-0.35, 12.35)
    ax_tree.set_ylim(-0.2, root_h + 0.35)
    ax_tree.axis("off")

    x = np.arange(13)
    others = [p for p in mat.index if p not in HIGHLIGHTS]
    for p in others:
        ax.plot(x, mat.loc[p].to_numpy(), color="#AEB4B8", alpha=0.24, linewidth=0.48,
                marker="o", markersize=1.2, markeredgewidth=0, zorder=1)

    for p, (_, col) in HIGHLIGHTS.items():
        ax.plot(x, mat.loc[p].to_numpy(), color=col, linewidth=1.25, marker="o",
                markersize=2.8, markerfacecolor=col, markeredgecolor="white",
                markeredgewidth=0.35, zorder=3)

    ax.set_xlim(-0.35, 12.35)
    ax.set_ylim(0, 1)
    ax.set_yticks(np.arange(0, 1.01, 0.2))
    ax.set_ylabel("Fitness")
    ax.set_xlabel("Intracellular environment", labelpad=8)
    ax.set_xticks(x, [HOST_LABELS[h] for h in HOST_ORDER], rotation=43, ha="right", fontstyle="italic")
    for lbl in ax.get_xticklabels():
        lbl.set_rotation_mode("anchor")
    ax.grid(axis="y", color="#D8DCDE", linewidth=0.45, zorder=0)
    ax.tick_params(axis="x", length=0, pad=4)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    handles = [
        Line2D([0], [0], color=col, marker="o", linewidth=1.25, markersize=2.8,
               markeredgecolor="white", markeredgewidth=0.35, label=lbl)
        for lbl, col in HIGHLIGHTS.values()
    ]
    handles.append(
        Line2D([0], [0], color="#AEB4B8", alpha=0.65, marker="o", linewidth=0.65,
               markersize=2.2, markeredgewidth=0, label=f"Other phages (n={len(others)})")
    )
    leg = ax_tree.legend(handles=handles, title="MGE genotype", loc="upper left",
                         bbox_to_anchor=(0.0, 1.15), frameon=False, handlelength=2.1)
    leg._legend_box.align = "left"
    leg.get_title().set_fontweight("bold")
    ax_tree.text(-0.08, 1.15, "(b)", transform=ax_tree.transAxes, fontsize=10, fontweight="bold")


def main():
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.size": 7,
        "axes.labelsize": 8,
        "xtick.labelsize": 6.2,
        "ytick.labelsize": 6.5,
        "legend.fontsize": 6.2,
        "pdf.fonttype": 42,
    })

    fig = plt.figure(figsize=(13.0, 6.8))
    outer = fig.add_gridspec(1, 2, width_ratios=[1.08, 1.0], wspace=0.12,
                             left=0.045, right=0.975, bottom=0.23, top=0.93)
    ax_a = fig.add_subplot(outer[0, 0], projection="3d")
    plot_panel_a(ax_a, fig)

    right = outer[0, 1].subgridspec(2, 1, height_ratios=[1.35, 3.6], hspace=0.02)
    ax_tree = fig.add_subplot(right[0])
    ax_b = fig.add_subplot(right[1], sharex=ax_tree)
    plot_panel_b(ax_tree, ax_b)

    fig.savefig(DIR / "FigureI.pdf", bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
