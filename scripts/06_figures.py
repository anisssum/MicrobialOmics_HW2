"""Publication figures for the IncP-1 corridor analysis.

Fig1  the dataset: compartments, host genera, backbone tree with compartment ring
Fig2  corridors: lineage composition, compartment co-occurrence network, bridge scores vs null
Fig3  evidence per corridor: close-pair distances, host-genus jumps, timing, AMR cargo
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from Bio import Phylo

FIG = Path("results/figures"); FIG.mkdir(parents=True, exist_ok=True)
TAB = Path("results/tables")
TARGET = ["wastewater", "agricultural", "freshwater", "human"]
COL = {"wastewater": "#2a78d6", "agricultural": "#1baf7a",
       "freshwater": "#00b2c7", "human": "#eb6834"}
LAB = {"wastewater": "Wastewater", "agricultural": "Agricultural",
       "freshwater": "Freshwater", "human": "Human"}
INK, INK2, GRID = "#0b0b0b", "#52514e", "#d8d7d2"

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 9,
                     "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "legend.frameon": False, "pdf.fonttype": 42, "svg.fonttype": "none"})


def save(fig, name):
    fig.savefig(FIG / f"{name}.pdf", bbox_inches="tight")
    fig.savefig(FIG / f"{name}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


md = pd.read_csv(TAB / "tips_annotated.tsv", sep="\t", index_col=0, low_memory=False)
shared = pd.read_csv(TAB / "shared_genotypes.tsv", sep="\t")
corr = pd.read_csv(TAB / "corridor_tests.tsv", sep="\t")
corr = corr[corr.level == "genotype"]
br = pd.read_csv(TAB / "bridge_scores.tsv", sep="\t")
br = br[br.level == "genotype"]
pairs = pd.read_csv(TAB / "close_pairs.tsv", sep="\t")
sub = md[md.compartment.isin(TARGET)]

# ===================== FIGURE 1 =====================
tree = Phylo.read("data/backbone_tree.treefile", "newick")
tree.ladderize()
terms = tree.get_terminals()
depths = tree.depths()
ypos = {}


def sety(c):
    if c.is_terminal():
        ypos[c] = terms.index(c)
    else:
        ypos[c] = float(np.mean([sety(x) for x in c.clades]))
    return ypos[c]


sety(tree.root)
xmax = max(depths[t] for t in terms)


def draw_tree(ax, tr, yp, dp, lw=0.5, dot=2.0, min_clade=6):
    for c in tr.find_clades():
        x = dp[c]
        for ch in c.clades:
            ax.plot([x, x], [yp[c], yp[ch]], color="#3a3a38", lw=lw)
            ax.plot([x, dp[ch]], [yp[ch], yp[ch]], color="#3a3a38", lw=lw)
        if (not c.is_terminal() and c.confidence is not None and c.confidence >= 95
                and len(c.get_terminals()) > min_clade):
            ax.plot(x, yp[c], "o", ms=dot, color="#3a3a38")


# the tree needs vertical room: 162 tips get the full height of a tall figure
fig = plt.figure(figsize=(7.2, 8.8))
ax = fig.add_axes([0.02, 0.055, 0.56, 0.90])
draw_tree(ax, tree, ypos, depths)
for t in terms:
    e = md.compartment.get(t.name, "")
    if e in COL:
        ax.plot(xmax * 1.05, ypos[t], "s", ms=3.0, color=COL[e], mec="none")
ax.plot([0, 0.5], [-3.5, -3.5], color="#3a3a38", lw=0.9)
ax.text(0.25, -5.0, "0.5 subst./site", ha="center", va="bottom", fontsize=6.5, color=INK2)
ax.set_xlim(-0.02, xmax * 1.10); ax.set_ylim(len(terms) + 1, -7); ax.axis("off")
ax.set_title("A   IncP-1 backbone phylogeny", loc="left", fontweight="bold")
fig.legend(handles=[Patch(fc=COL[e], ec="none", label=LAB[e]) for e in TARGET],
           fontsize=7, loc="lower left", bbox_to_anchor=(0.04, 0.005), ncol=4,
           handlelength=0.9, columnspacing=1.4)

ax = fig.add_axes([0.70, 0.74, 0.28, 0.21])
v = sub.compartment.value_counts().reindex(TARGET).fillna(0)
ax.bar(range(4), v.values, color=[COL[e] for e in TARGET], width=0.7)
for i, n in enumerate(v.values):
    ax.text(i, n + 0.6, int(n), ha="center", fontsize=6.5)
ax.set_xticks(range(4)); ax.set_xticklabels([LAB[e] for e in TARGET], rotation=30,
                                            ha="right", fontsize=6.5)
ax.set_ylabel("Plasmids"); ax.set_ylim(0, v.max() * 1.22)
ax.set_title("B   Compartments", loc="left", fontweight="bold")

ax = fig.add_axes([0.70, 0.43, 0.28, 0.21])
top = sub.TAXONOMY_genus.value_counts().head(7)[::-1]
ax.barh(range(len(top)), top.values, color="#8a8986", height=0.7)
ax.set_yticks(range(len(top))); ax.set_yticklabels(top.index, fontstyle="italic", fontsize=6.5)
ax.set_xlabel("Plasmids")
ax.set_title("C   Bacterial hosts", loc="left", fontweight="bold")

ax = fig.add_axes([0.70, 0.08, 0.28, 0.24])
hp = (pd.crosstab(sub.TAXONOMY_genus, sub.compartment)
        .reindex(columns=TARGET, fill_value=0))
hp = hp.loc[hp.sum(axis=1).sort_values(ascending=False).head(9).index][::-1]
left = np.zeros(len(hp))
for e in TARGET:
    ax.barh(range(len(hp)), hp[e], left=left, color=COL[e], height=0.72,
            edgecolor="white", lw=0.5)
    left += hp[e].values
ax.set_yticks(range(len(hp)))
ax.set_yticklabels(hp.index, fontstyle="italic", fontsize=6.5)
ax.set_xlabel("Plasmids")
ax.set_title("D   Host genus by compartment", loc="left", fontweight="bold")
save(fig, "Fig1_dataset_phylogeny")

# ============ FIGURE 1b: the same tree collapsed to backbone genotypes ============
# One tip per backbone genotype (plasmids whose backbones differ by <= 0.005 subst./site),
# so the dense clusters of near-identical plasmids no longer collapse into a single line.
gt = Phylo.read("data/backbone_tree.treefile", "newick")
gt.ladderize()
order = [t.name for t in gt.get_terminals()]
geno = md.genotype.to_dict()
rep, seen = {}, set()
for name in order:
    g = geno.get(name)
    if g is not None and g not in seen:
        seen.add(g); rep[name] = g
for t in [t for t in gt.get_terminals() if t.name not in rep]:
    gt.prune(t)
gterms = gt.get_terminals()
gdep = gt.depths()
gy = {}


def setgy(c):
    if c.is_terminal():
        gy[c] = gterms.index(c)
    else:
        gy[c] = float(np.mean([setgy(x) for x in c.clades]))
    return gy[c]


setgy(gt.root)
comp = (md[md.compartment.isin(TARGET)].groupby(["genotype", "compartment"]).size()
          .unstack(fill_value=0).reindex(columns=TARGET, fill_value=0))
size = md.genotype.value_counts()

fig = plt.figure(figsize=(7.2, 5.4))
ax = fig.add_axes([0.02, 0.07, 0.42, 0.88])
draw_tree(ax, gt, gy, gdep, lw=0.7, dot=2.6, min_clade=3)
gxmax = max(gdep[t] for t in gterms)
for t in gterms:
    ax.plot([gdep[t], gxmax * 1.03], [gy[t], gy[t]], color="#d8d7d2", lw=0.4, zorder=0)
ax.plot([0, 0.5], [-1.6, -1.6], color="#3a3a38", lw=0.9)
ax.text(0.25, -2.4, "0.5 subst./site", ha="center", va="bottom", fontsize=6.5, color=INK2)
ax.set_xlim(-0.02, gxmax * 1.05); ax.set_ylim(len(gterms) + 0.5, -3.5); ax.axis("off")
ax.set_title("A   Backbone genotypes", loc="left", fontweight="bold")

ax2 = fig.add_axes([0.47, 0.07, 0.34, 0.88], sharey=ax)
maxn = int(size.max())
for t in gterms:
    g = rep[t.name]
    left = 0.0
    for e in TARGET:
        n = int(comp[e].get(g, 0))
        if n:
            ax2.barh(gy[t], n, left=left, height=0.62, color=COL[e], edgecolor="white", lw=0.4)
            left += n
    other = int(size[g]) - left
    if other > 0:
        ax2.barh(gy[t], other, left=left, height=0.62, color="#dedcd4", edgecolor="white", lw=0.4)
    ax2.text(size[g] + maxn * 0.03, gy[t], g, fontsize=5.6, va="center", color=INK2)
ax2.set_xlim(0, maxn * 1.22); ax2.set_ylim(len(gterms) + 0.5, -3.5)
ax2.set_xlabel("Plasmids in the genotype", fontsize=7)
ax2.tick_params(labelsize=6.5)
ax2.spines["left"].set_visible(False); ax2.tick_params(axis="y", length=0, labelleft=False)
ax2.set_title("B   Compartments of its plasmids", loc="left", fontweight="bold")
fig.legend(handles=[Patch(fc=COL[e], ec="none", label=LAB[e]) for e in TARGET]
                   + [Patch(fc="#dedcd4", ec="none", label="no compartment assigned")],
           fontsize=6.8, loc="upper right", bbox_to_anchor=(0.995, 0.955), handlelength=0.9)
save(fig, "Fig1b_genotype_tree")

# compact version of the full tree, used on the title slide (silhouette + compartment strip)
SL = Path("slides/assets"); SL.mkdir(parents=True, exist_ok=True)
figc = plt.figure(figsize=(3.7, 3.3))
axc = figc.add_axes([0.02, 0.10, 0.96, 0.88])
draw_tree(axc, tree, ypos, depths, lw=0.35, dot=1.6, min_clade=8)
for t in terms:
    e = md.compartment.get(t.name, "")
    if e in COL:
        axc.plot(xmax * 1.05, ypos[t], "s", ms=1.9, color=COL[e], mec="none")
axc.plot([0, 0.5], [-3.0, -3.0], color="#3a3a38", lw=0.8)
axc.text(0.25, -4.4, "0.5 subst./site", ha="center", va="bottom", fontsize=6, color=INK2)
axc.set_xlim(-0.02, xmax * 1.10); axc.set_ylim(len(terms) + 1, -6); axc.axis("off")
figc.legend(handles=[Patch(fc=COL[e], ec="none", label=LAB[e]) for e in TARGET],
            fontsize=6.4, loc="lower center", bbox_to_anchor=(0.5, -0.005), ncol=4,
            handlelength=0.8, columnspacing=1.0, handletextpad=0.4)
figc.savefig(SL / "tree_compact.png", dpi=300, bbox_inches="tight")
plt.close(figc)

# ===================== FIGURE 2 =====================
fig, axs = plt.subplots(1, 3, figsize=(7.4, 2.9),
                        gridspec_kw=dict(width_ratios=[1.45, 1.0, 1.0], wspace=0.6))

ax = axs[0]
sg = shared.sort_values(["n_compartments", "n_plasmids"], ascending=False)
mat = np.zeros((len(sg), 4))
for r, (_, row) in enumerate(sg.iterrows()):
    for e in str(row.compartments).split(","):
        mat[r, TARGET.index(e)] = 1
for r in range(len(sg)):
    for c in range(4):
        if mat[r, c]:
            ax.add_patch(plt.Rectangle((c - 0.42, r - 0.42), 0.84, 0.84,
                                       color=COL[TARGET[c]], lw=0))
        else:
            ax.add_patch(plt.Rectangle((c - 0.42, r - 0.42), 0.84, 0.84, fc="#f0efe9",
                                       ec="white", lw=0.6))
for r, (_, row) in enumerate(sg.iterrows()):
    ng = f"{row.n_host_genera} genera" if row.n_host_genera else "host n/a"
    ax.text(4.0, r, f"{row.n_plasmids} plasmids · {ng}",
            fontsize=6, va="center")
ax.set_xlim(-0.6, 7.2); ax.set_ylim(len(sg) - 0.4, -0.6)
ax.set_xticks(range(4)); ax.set_xticklabels([LAB[e] for e in TARGET], rotation=30,
                                            ha="right", fontsize=6.5)
ax.set_yticks(range(len(sg))); ax.set_yticklabels(sg.genotype, fontsize=6)
for sp in ax.spines.values():
    sp.set_visible(False)
ax.tick_params(length=0)
ax.set_title("A   Backbone genotypes shared\n     between compartments",
             loc="left", fontweight="bold")

ax = axs[1]
M = np.full((4, 4), np.nan)
for r in corr.itertuples():
    i, j = TARGET.index(r.env_a), TARGET.index(r.env_b)
    M[max(i, j), min(i, j)] = r.shared
im = ax.imshow(M, cmap="Blues", vmin=0, vmax=np.nanmax(M) * 1.15)
for i in range(4):
    for j in range(4):
        if not np.isnan(M[i, j]):
            ax.text(j, i, int(M[i, j]), ha="center", va="center", fontsize=8,
                    color="white" if M[i, j] >= np.nanmax(M) * 0.75 else INK)
ax.set_xticks(range(4)); ax.set_xticklabels([LAB[e] for e in TARGET], rotation=30,
                                            ha="right", fontsize=6.5)
ax.set_yticks(range(4)); ax.set_yticklabels([LAB[e] for e in TARGET], fontsize=6.5)
ax.set_xlim(-0.5, 2.5); ax.set_ylim(3.5, 0.5)
for sp in ax.spines.values():
    sp.set_visible(False)
ax.tick_params(length=0)
ax.set_title("B   Corridor strength", loc="left", fontweight="bold")
ax.text(0.5, -0.42, "shared backbone genotypes per\ncompartment pair; all six exist",
        transform=ax.transAxes, ha="center", va="top", fontsize=6, color=INK2)

ax = axs[2]
b = br.set_index("compartment").reindex(TARGET)
x = np.arange(4)
ax.bar(x, b.shared_groups, width=0.62, color=[COL[e] for e in TARGET])
for i, (o, n) in enumerate(zip(b.shared_groups, b.n_plasmids)):
    ax.text(i, o + 0.12, int(o), ha="center", fontsize=7)
ax.set_xticks(x); ax.set_xticklabels([LAB[e] for e in TARGET], rotation=30, ha="right",
                                     fontsize=6.5)
ax.set_ylabel("Shared genotypes the\ncompartment takes part in")
ax.set_ylim(0, b.shared_groups.max() * 1.3)
ax.set_title("C   Bridge score", loc="left", fontweight="bold")
ax.text(0.5, -0.42, "no corridor is significant against\na conditional null (all p > 0.08)",
        transform=ax.transAxes, ha="center", va="top", fontsize=6, color=INK2)
save(fig, "Fig2_corridors")

# ===================== FIGURE 3 =====================
fig, axs = plt.subplots(1, 3, figsize=(7.4, 2.6),
                        gridspec_kw=dict(width_ratios=[1.0, 1.0, 1.1], wspace=0.55))

ax = axs[0]
frac = pd.DataFrame({
    "cross-compartment": [pairs.loc[pairs.cross_env, "cross_genus"].mean(),
                          1 - pairs.loc[pairs.cross_env, "cross_genus"].mean()],
    "within compartment": [pairs.loc[~pairs.cross_env, "cross_genus"].mean(),
                           1 - pairs.loc[~pairs.cross_env, "cross_genus"].mean()]},
    index=["different host genus", "same host genus"])
bottom = np.zeros(2)
for lab_, c_ in zip(frac.index, ["#eb6834", "#c3c2b7"]):
    ax.bar(range(2), frac.loc[lab_], bottom=bottom, color=c_, width=0.58, label=lab_)
    for i, vv in enumerate(frac.loc[lab_]):
        if vv > 0.06:
            ax.text(i, bottom[i] + vv / 2, f"{vv:.0%}", ha="center", va="center", fontsize=6.5,
                    color="white" if c_ == "#eb6834" else INK)
    bottom += frac.loc[lab_].values
ax.set_xticks(range(2))
ax.set_xticklabels([f"cross-\ncompartment\n(n={int(pairs.cross_env.sum())})",
                    f"within\ncompartment\n(n={int((~pairs.cross_env).sum())})"], fontsize=6.3)
ax.set_ylim(0, 1); ax.set_ylabel("Near-identical backbone pairs")
ax.legend(fontsize=6, loc="upper center", bbox_to_anchor=(0.5, -0.28), handlelength=1)
ax.set_title("A   Host-genus jumps", loc="left", fontweight="bold")

ax = axs[1]
rng = np.random.default_rng(1)
inb = sub.genotype.isin(shared.genotype)
for i, (grp, lab_, c_) in enumerate([(sub[inb], "in a shared\ngenotype", "#eb6834"),
                                     (sub[~inb], "compartment-\nrestricted", "#8a8986")]):
    vv = grp.n_amr.values
    ax.scatter(i + rng.uniform(-0.2, 0.2, len(vv)), vv, s=8, color=c_, alpha=0.55, lw=0)
    ax.plot([i - 0.3, i + 0.3], [np.median(vv)] * 2, color=INK, lw=1.6)
    ax.text(i, 15.2, f"median {np.median(vv):.0f}\nn={len(vv)}", ha="center", fontsize=6.3)
ax.set_xticks([0, 1]); ax.set_xticklabels(["in a shared\ngenotype", "compartment-\nrestricted"],
                                          fontsize=6.3)
ax.set_xlim(-0.5, 1.5); ax.set_ylim(-0.6, 18)
ax.set_ylabel("Distinct AMR genes per plasmid")
ax.text(0.5, 0.60, "MWU p = 0.002", transform=ax.transAxes, ha="center", fontsize=6.5)
ax.set_title("B   Corridor plasmids carry\n     more resistance", loc="left", fontweight="bold")

ax = axs[2]
for i, e in enumerate(TARGET):
    vv = sub.loc[sub.compartment == e, "n_amr"].values
    ax.scatter(i + rng.uniform(-0.22, 0.22, len(vv)), vv, s=7, color=COL[e], alpha=0.55, lw=0)
    ax.plot([i - 0.3, i + 0.3], [np.median(vv)] * 2, color=INK, lw=1.5)
    ax.text(i, 15.2, f"{np.median(vv):.0f}", ha="center", fontsize=6.5)
ax.set_xticks(range(4)); ax.set_xticklabels([LAB[e] for e in TARGET], rotation=30, ha="right",
                                            fontsize=6.5)
ax.set_ylabel("Distinct AMR genes per plasmid"); ax.set_ylim(-0.6, 18)
ax.text(0.5, 0.60, "Kruskal-Wallis p = 0.027", transform=ax.transAxes, ha="center", fontsize=6.5)
ax.set_title("C   AMR cargo by compartment", loc="left", fontweight="bold")
save(fig, "Fig3_evidence")
print("figures written to", FIG)
