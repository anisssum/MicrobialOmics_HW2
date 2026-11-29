"""Which environments connect IncP-1 backbone lineages?

Two nested levels are used, both cut from the patristic distances of the nucleotide backbone
tree (31 concatenated core genes, 25,197 nt):

  genotype  : plasmids whose backbones differ by <= GENO_CUT substitutions per site
              (complete linkage). A genotype found in two compartments is direct evidence
              that the same element occurs in both.
  lineage   : average-linkage clusters at LIN_CUT. A lineage spans a deeper slice of the
              backbone phylogeny, so it reports older connections.

Because many records are replicates from a single study, every count is made over genotypes
or lineages, never over raw plasmid pairs, and the close-pair analysis is restricted to pairs
of plasmids from different BioSamples.

Tests (permutation of compartment labels over the tips of the tree, seed 42):
  T1 phylogenetic signal of compartment on the tree (Fitch parsimony)
  T2 corridor strength: compartment pairs sharing a genotype / a lineage, vs permutation
  T3 bridge score: how many shared genotypes and lineages each compartment takes part in
  T4 host jump: do shared genotypes also cross bacterial host genera?
  T5 direction in time, with the same permutation null
  Sensitivity of T2 and T3 to GENO_CUT and LIN_CUT.

Input : data/backbone_tree.treefile, data/backbone_patristic.tsv, data/incp1_meta.tsv,
        data/raw/plsdb/amr.tsv
Output: results/tables/*.tsv, results/stats.txt, results/summary.json
"""
import itertools, json
from pathlib import Path
import numpy as np
import pandas as pd
import networkx as nx
from scipy import stats
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
from Bio import Phylo

GENO_CUT, LIN_CUT, NPERM, SEED = 0.005, 0.05, 9999, 42
TARGET = ["wastewater", "agricultural", "freshwater", "human"]
TAB = Path("results/tables"); TAB.mkdir(parents=True, exist_ok=True)
Path("results").mkdir(exist_ok=True)
LOG = open("results/stats.txt", "w")


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s); LOG.write(s + "\n")


def pstr(p):
    return "p < 1e-4" if p < 1e-4 else f"p = {p:.4f}"


# ---------------------------------------------------------------- data
pat = pd.read_csv("data/backbone_patristic.tsv", sep="\t", index_col=0)
meta = pd.read_csv("data/incp1_meta.tsv", sep="\t", low_memory=False).set_index("NUCCORE_ACC")
tips = [t for t in pat.index if t in meta.index]
D = pat.loc[tips, tips].values
D = (D + D.T) / 2
np.fill_diagonal(D, 0)
md = meta.loc[tips].copy()
amr = pd.read_csv("data/raw/plsdb/amr.tsv", sep="\t")
md["n_amr"] = md.index.map(amr[amr.NUCCORE_ACC.isin(md.index)]
                           .groupby("NUCCORE_ACC").gene_symbol.nunique()).fillna(0)

v = squareform(D, checks=False)
md["genotype"] = ["G%03d" % i for i in fcluster(linkage(v, "complete"), GENO_CUT, "distance")]
md["lineage"] = ["L%03d" % i for i in fcluster(linkage(v, "average"), LIN_CUT, "distance")]
md.to_csv(TAB / "tips_annotated.tsv", sep="\t")

use = md.compartment.isin(TARGET)
sub = md[use]
say(f"# IncP-1 backbone tree: {len(tips)} tips, {len(sub)} with an assigned compartment")
say(md.compartment.value_counts().to_string())
say(f"\nbackbone genotypes (<= {GENO_CUT} subst./site): {md.genotype.nunique()} "
    f"({md.lineage.nunique()} lineages at {LIN_CUT})")
say("\nbacterial host genera (top 10):\n" + sub.TAXONOMY_genus.value_counts().head(10).to_string())
say("\nplasmid length (kb): " + sub.NUCCORE_Length.div(1000).describe().round(1).to_string()
    .replace("\n", "; "))

labels = sub.compartment.values
groups = {"genotype": sub.genotype.values, "lineage": sub.lineage.values}
code = {e: i for i, e in enumerate(TARGET)}


def corridor_stats(lab, grp):
    """compartment x compartment matrix of shared groups, and per-compartment bridge count"""
    m = np.zeros((4, 4))
    bridge = np.zeros(4)
    for g in np.unique(grp):
        envs = sorted(set(lab[grp == g]))
        if len(envs) < 2:
            continue
        for e in envs:
            bridge[code[e]] += 1
        for a, b in itertools.combinations(envs, 2):
            m[code[a], code[b]] += 1
            m[code[b], code[a]] += 1
    return m, bridge


rng = np.random.default_rng(SEED)
obs, null_m, null_b, obs_b = {}, {}, {}, {}
for lvl, grp in groups.items():
    o_m, o_b = corridor_stats(labels, grp)
    obs[lvl], obs_b[lvl] = o_m, o_b
    nm = np.zeros((NPERM, 4, 4)); nb = np.zeros((NPERM, 4))
    for k in range(NPERM):
        nm[k], nb[k] = corridor_stats(rng.permutation(labels), grp)
    null_m[lvl], null_b[lvl] = nm, nb

# ---------------------------------------------------------------- T2 corridors
rows = []
for lvl in groups:
    for i, j in itertools.combinations(range(4), 2):
        o, nul = obs[lvl][i, j], null_m[lvl][:, i, j]
        rows.append(dict(level=lvl, env_a=TARGET[i], env_b=TARGET[j], shared=int(o),
                         null_mean=nul.mean(), null_sd=nul.std(),
                         z=(o - nul.mean()) / (nul.std() + 1e-9),
                         p=(1 + (nul >= o).sum()) / (NPERM + 1)))
corr = pd.DataFrame(rows)
corr["q"] = corr.groupby("level").p.transform(lambda s: np.minimum(1, s * len(s)))

# conditional null: compartment is clustered on the tree (T1), so a full label shuffle is the
# wrong yardstick for ranking individual corridors. Here the number of multi-compartment groups
# and the number of compartments in each are kept as observed, and only which compartments they
# are is redrawn, weighted by how many plasmids each compartment contributes.
w = np.array([(labels == e).sum() for e in TARGET], float); w /= w.sum()
cond = []
for lvl, grp in groups.items():
    ks = [len(set(labels[grp == g])) for g in np.unique(grp) if len(set(labels[grp == g])) >= 2]
    nm = np.zeros((NPERM, 4, 4))
    for k_ in range(NPERM):
        for kk in ks:
            pick = rng.choice(4, size=kk, replace=False, p=w)
            for a, b in itertools.combinations(pick, 2):
                nm[k_, a, b] += 1; nm[k_, b, a] += 1
    for i, j in itertools.combinations(range(4), 2):
        o, nul = obs[lvl][i, j], nm[:, i, j]
        cond.append(dict(level=lvl, env_a=TARGET[i], env_b=TARGET[j], shared=int(o),
                         cond_null_mean=nul.mean(),
                         cond_z=(o - nul.mean()) / (nul.std() + 1e-9),
                         cond_p=(1 + (nul >= o).sum()) / (NPERM + 1)))
corr = corr.merge(pd.DataFrame(cond), on=["level", "env_a", "env_b", "shared"], how="left")
corr["cond_q"] = corr.groupby("level").cond_p.transform(lambda s: np.minimum(1, s * len(s)))
corr.to_csv(TAB / "corridor_tests.tsv", sep="\t", index=False)
say(f"\n## T2 corridors: compartment pairs sharing a backbone genotype / lineage")
for lvl in groups:
    say(f"\n[{lvl}]")
    say(corr[corr.level == lvl].drop(columns="level").sort_values("shared", ascending=False)
        .round(4).to_string(index=False))

# ---------------------------------------------------------------- T3 bridges
rows = []
for lvl in groups:
    for i, e in enumerate(TARGET):
        o, nul = obs_b[lvl][i], null_b[lvl][:, i]
        rows.append(dict(level=lvl, compartment=e, n_plasmids=int((labels == e).sum()),
                         shared_groups=int(o), null_mean=nul.mean(), null_sd=nul.std(),
                         z=(o - nul.mean()) / (nul.std() + 1e-9),
                         p=(1 + (nul >= o).sum()) / (NPERM + 1),
                         partners=int((obs[lvl][i] > 0).sum())))
br = pd.DataFrame(rows)
g = nx.Graph()
g.add_nodes_from(TARGET)
for r in corr[corr.level == "genotype"].itertuples():
    if r.shared > 0:
        g.add_edge(r.env_a, r.env_b)
br["partners_genotype"] = br.compartment.map(dict(g.degree()))
say(f"\n(the corridor network at the genotype level has {g.number_of_edges()} of 6 possible "
    f"edges; betweenness is 0 for every compartment because the network is complete, so "
    f"compartments are ranked by corridor strength instead)")
br.to_csv(TAB / "bridge_scores.tsv", sep="\t", index=False)
say("\n## T3 bridge score: shared groups each compartment takes part in")
say(br.round(3).to_string(index=False))

# ---------------------------------------------------------------- T1 signal
tree = Phylo.read("data/backbone_tree.treefile", "newick")
lab_of = sub.compartment.to_dict()


def parsimony(lab_map):
    score = 0

    def down(cl):
        nonlocal score
        if cl.is_terminal():
            v_ = lab_map.get(cl.name)
            return {v_} if v_ else None
        sets = [s for s in (down(c) for c in cl.clades) if s]
        if not sets:
            return None
        inter = set.intersection(*sets)
        if inter:
            return inter
        score += len(sets) - 1
        return set.union(*sets)

    down(tree.root)
    return score


obs_p = parsimony(lab_of)
names = list(sub.index)
null_p = np.array([parsimony(dict(zip(names, rng.permutation(sub.compartment.values))))
                   for _ in range(999)])
say("\n## T1 phylogenetic signal of compartment (Fitch parsimony; lower = more clustered)")
say(f"observed {obs_p} changes, permuted {null_p.mean():.1f} +- {null_p.std():.1f}, "
    f"p = {(1 + (null_p <= obs_p).sum()) / 1000:.4f}")

# ---------------------------------------------------------------- shared genotypes in detail
rowsg = []
for gname, d in sub.groupby("genotype"):
    envs = sorted(set(d.compartment))
    if len(envs) >= 2:
        rowsg.append(dict(genotype=gname, n_plasmids=len(d), compartments=",".join(envs),
                          n_compartments=len(envs),
                          host_genera=",".join(sorted(set(d.TAXONOMY_genus.dropna()))),
                          n_host_genera=d.TAXONOMY_genus.nunique(),
                          countries=",".join(sorted(set(d.country.dropna()))[:4]),
                          years=",".join(sorted({str(int(y)) for y in d.collection_year.dropna()})),
                          mean_amr=round(d.n_amr.mean(), 1),
                          examples=",".join(list(d.index)[:4])))
shared = pd.DataFrame(rowsg).sort_values(["n_compartments", "n_plasmids"], ascending=False)
shared.to_csv(TAB / "shared_genotypes.tsv", sep="\t", index=False)
say(f"\n## Backbone genotypes found in more than one compartment: {len(shared)}")
say(shared[["genotype", "n_plasmids", "compartments", "n_host_genera", "countries", "years"]]
    .to_string(index=False))

# ---------------------------------------------------------------- T4 host jumps
pairs = []
pos = {t: i for i, t in enumerate(tips)}
for a, b in itertools.combinations(sub.index, 2):
    if sub.BIOSAMPLE_UID.get(a) == sub.BIOSAMPLE_UID.get(b):
        continue
    d = D[pos[a], pos[b]]
    if d <= GENO_CUT:
        pairs.append(dict(a=a, b=b, dist=d, env_a=sub.compartment[a], env_b=sub.compartment[b],
                          genus_a=sub.TAXONOMY_genus.get(a), genus_b=sub.TAXONOMY_genus.get(b),
                          year_a=sub.collection_year.get(a), year_b=sub.collection_year.get(b),
                          country_a=sub.country.get(a), country_b=sub.country.get(b)))
pairs = pd.DataFrame(pairs)
pairs["cross_env"] = pairs.env_a != pairs.env_b
pairs["cross_genus"] = pairs.genus_a != pairs.genus_b
pairs.sort_values("dist").to_csv(TAB / "close_pairs.tsv", sep="\t", index=False)
cross, within = pairs[pairs.cross_env], pairs[~pairs.cross_env]
say(f"\n## T4 near-identical backbone pairs from different BioSamples: {len(pairs)} "
    f"({len(cross)} cross-compartment)")
if len(cross) and len(within):
    ct = pd.DataFrame({"cross_compartment": [int(cross.cross_genus.sum()),
                                             int((~cross.cross_genus).sum())],
                       "within_compartment": [int(within.cross_genus.sum()),
                                              int((~within.cross_genus).sum())]},
                      index=["different host genus", "same host genus"])
    odds, p = stats.fisher_exact(ct.values)
    say(ct.to_string())
    say(f"Fisher exact OR = {odds:.2f}, p = {p:.4g}; "
        f"{cross.cross_genus.mean():.0%} of cross-compartment pairs sit in a different host genus "
        f"vs {within.cross_genus.mean():.0%} within a compartment")

# ---------------------------------------------------------------- T5 direction
dated = cross.dropna(subset=["year_a", "year_b"])
dated = dated[dated.year_a != dated.year_b]
say(f"\n## T5 direction in time ({len(dated)} dated cross-compartment pairs)")
if len(dated) >= 5:
    first = np.where(dated.year_a < dated.year_b, dated.env_a, dated.env_b)
    second = np.where(dated.year_a < dated.year_b, dated.env_b, dated.env_a)
    dirn = pd.crosstab(pd.Series(first, name="earlier"), pd.Series(second, name="later"))
    dirn.to_csv(TAB / "temporal_direction.tsv", sep="\t")
    say(dirn.to_string())
    say("\nNote: compartments differ in when they were sampled, so the raw counts below are "
        "compared with a permutation null that keeps each plasmid's year and shuffles only "
        "the compartment labels.")
    yrs = sub.collection_year
    ia = dated.a.values, dated.b.values
    obs_first = np.array([(first == e).sum() for e in TARGET], float)
    null_first = np.zeros((2000, 4))
    lab_series = sub.compartment.copy()
    for k in range(2000):
        perm = pd.Series(rng.permutation(lab_series.values), index=lab_series.index)
        fa = np.where(dated.year_a.values < dated.year_b.values,
                      perm[ia[0]].values, perm[ia[1]].values)
        sa = np.where(dated.year_a.values < dated.year_b.values,
                      perm[ia[1]].values, perm[ia[0]].values)
        keep_ = fa != sa
        for i, e in enumerate(TARGET):
            null_first[k, i] = (fa[keep_] == e).sum()
    for i, e in enumerate(TARGET):
        a_, b_ = int((first == e).sum()), int((second == e).sum())
        if a_ + b_ >= 5:
            pb = stats.binomtest(a_, a_ + b_).pvalue
            pperm = (1 + (null_first[:, i] >= obs_first[i]).sum()) / 2001
            say(f"  {e}: earlier in {a_} pairs, later in {b_} "
                f"(binomial p = {pb:.3g}; permutation p = {pperm:.3f})")
    say("\nmedian collection year per compartment: " +
        sub.groupby("compartment").collection_year.median().dropna().astype(int).to_dict().__str__())

# ---------------------------------------------------------------- AMR cargo
say("\n## AMR cargo (distinct AMR genes per plasmid)")
say(sub.groupby("compartment").n_amr.agg(["count", "mean", "median", "max"]).round(2).to_string())
kw = stats.kruskal(*[sub.loc[sub.compartment == e, "n_amr"] for e in TARGET])
say(f"Kruskal-Wallis H = {kw.statistic:.1f}, {pstr(kw.pvalue)}")
in_shared = sub.genotype.isin(shared.genotype) if len(shared) else pd.Series(False, index=sub.index)
if in_shared.sum() >= 5:
    u = stats.mannwhitneyu(sub.loc[in_shared, "n_amr"], sub.loc[~in_shared, "n_amr"])
    say(f"plasmids in multi-compartment genotypes: median {sub.loc[in_shared, 'n_amr'].median():.0f} "
        f"AMR genes vs {sub.loc[~in_shared, 'n_amr'].median():.0f} elsewhere, MWU p = {u.pvalue:.3g}")

# ---------------------------------------------------------------- sensitivity
say("\n## Sensitivity of the corridor ranking to the clustering thresholds")
sens = []
for cut, how, lvl in [(0.001, "complete", "genotype"), (0.002, "complete", "genotype"),
                      (0.005, "complete", "genotype"), (0.01, "complete", "genotype"),
                      (0.02, "average", "lineage"), (0.05, "average", "lineage"),
                      (0.10, "average", "lineage")]:
    grp = pd.Series(fcluster(linkage(v, how), cut, "distance"), index=tips)[sub.index].values
    m, b = corridor_stats(labels, grp)
    for i, j in itertools.combinations(range(4), 2):
        sens.append(dict(cut=cut, level=lvl, pair=f"{TARGET[i]}-{TARGET[j]}", shared=int(m[i, j])))
    for i, e in enumerate(TARGET):
        sens.append(dict(cut=cut, level=lvl, pair=f"bridge:{e}", shared=int(b[i])))
sens = pd.DataFrame(sens)
sens.pivot_table(index="pair", columns="cut", values="shared").to_csv(TAB / "sensitivity.tsv", sep="\t")
say(sens.pivot_table(index="pair", columns="cut", values="shared").to_string())

json.dump(dict(n_tips=len(tips), n_classified=int(len(sub)), geno_cut=GENO_CUT, lin_cut=LIN_CUT,
               n_genotypes=int(md.genotype.nunique()), n_lineages=int(md.lineage.nunique()),
               n_shared_genotypes=int(len(shared)), n_close_pairs=int(len(pairs)),
               n_cross_pairs=int(len(cross))), open("results/summary.json", "w"), indent=1)
LOG.close()
