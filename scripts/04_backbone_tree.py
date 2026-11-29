"""Backbone core-gene phylogeny of the IncP-1 plasmids.

Study set: plasmids carrying at least HALF of the orthogroups of the IncP-1beta reference
plasmid R751 (NC_001735.4). This is the "IncP-1 backbone" criterion: the MOB-suite replicon
label IncP and the PlasmidFinder IncP1 hit are both broader than the IncP-1 group itself.

Core backbone OGs = single copy and present in >= MIN_PREV of the study set. Each is aligned
with MAFFT, trimmed with trimAl (-gappyout), concatenated, and a maximum-likelihood tree is
built with IQ-TREE (model chosen by ModelFinder, 1000 ultrafast bootstrap replicates).

Output: work/backbone/{core_ogs.txt,concat.faa,partitions.txt,tree.*}
        data/backbone_tree.treefile, data/backbone_patristic.tsv
"""
import subprocess, io, sys
from pathlib import Path
import numpy as np
import pandas as pd
from Bio import SeqIO, Phylo

MIN_PREV, MIN_BACKBONE_SHARE, MAX_GAP = 0.90, 0.50, 0.30
W = Path("work/backbone"); W.mkdir(parents=True, exist_ok=True)

meta = pd.read_csv("data/incp1_meta.tsv", sep="\t", low_memory=False)
keep = sorted(meta.loc[meta.r751_backbone_share >= MIN_BACKBONE_SHARE, "NUCCORE_ACC"])
prot = {r.id: str(r.seq) for r in SeqIO.parse("work/genes/proteins.faa", "fasta")}
og = pd.read_csv("work/og/orthogroups.tsv", sep="\t")
og["plasmid"] = og.gene.str.split("|").str[0]
og = og[og.plasmid.isin(keep)]

counts = og.groupby(["og", "plasmid"]).size().unstack(fill_value=0)
prev = (counts > 0).sum(axis=1) / len(keep)
# mostly single copy: at most 5% of the plasmids that carry the OG have more than one copy
dup_frac = (counts > 1).sum(axis=1) / (counts > 0).sum(axis=1)
core = sorted(prev[(prev >= MIN_PREV) & (dup_frac <= 0.05)].index)
Path(W / "core_ogs.txt").write_text("\n".join(core) + "\n")
print(f"{len(keep)} plasmids in the IncP-1 study set, {len(core)} core backbone OGs", file=sys.stderr)

# when a plasmid carries several copies of a core OG, keep the longest protein
lengths = {g: len(s) for g, s in prot.items()}
og = og.assign(aa=og.gene.map(lengths)).sort_values("aa", ascending=False)
gene_of = {(r.og, r.plasmid): r.gene for r in og.drop_duplicates(["og", "plasmid"]).itertuples()}
# codon-aware alignment: proteins are aligned, then the CDS are threaded back through the
# protein alignment. The tree is built from the nucleotides, because the backbone proteins are
# too conserved to separate recently exchanged plasmids.
cds = {r.id: str(r.seq).upper() for r in SeqIO.parse("work/genes/cds.fna", "fasta")}
blocks_aa, blocks_nt, parts, pos = {p: [] for p in keep}, {p: [] for p in keep}, [], 1
for o in core:
    fa = W / f"{o}.faa"
    with open(fa, "w") as fh:
        for p in keep:
            g = gene_of.get((o, p))
            if g:
                fh.write(f">{p}\n{prot[g]}\n")
    aln = subprocess.run(["mafft", "--auto", "--quiet", "--thread", "2", str(fa)],
                         capture_output=True, text=True).stdout
    (W / f"{o}.aln").write_text(aln)
    tr = subprocess.run(["trimal", "-in", str(W / f"{o}.aln"), "-gappyout", "-colnumbering"],
                        capture_output=True, text=True).stdout
    body, _, numbering = tr.partition("#ColumnsMap")
    kept_cols = [int(x) for x in numbering.replace("\t", " ").split(",") if x.strip().isdigit()]
    recs_aa = {r.id: str(r.seq).upper() for r in SeqIO.parse(io.StringIO(body), "fasta")}
    full = {r.id: str(r.seq).upper() for r in SeqIO.parse(io.StringIO(aln), "fasta")}
    L = len(next(iter(recs_aa.values())))
    for p in keep:
        blocks_aa[p].append(recs_aa.get(p, "-" * L))
        if p in full:
            nt, k, codons = cds[gene_of[(o, p)]], 0, []
            for a in full[p]:
                if a == "-":
                    codons.append("---")
                else:
                    codons.append((nt[3 * k:3 * k + 3] + "---")[:3]); k += 1
            blocks_nt[p].append("".join(codons[c] for c in kept_cols))
        else:
            blocks_nt[p].append("-" * (3 * L))
    parts.append(f"DNA, {o} = {pos}-{pos + 3 * L - 1}")
    pos += 3 * L

concat_aa = {p: "".join(v) for p, v in blocks_aa.items()}
concat_nt = {p: "".join(v) for p, v in blocks_nt.items()}
gapf = {p: s.count("-") / len(s) for p, s in concat_nt.items()}
tips = [p for p in keep if gapf[p] <= MAX_GAP]
with open(W / "concat.faa", "w") as fh:
    for p in tips:
        fh.write(f">{p}\n{concat_aa[p]}\n")
with open(W / "concat.fna", "w") as fh:
    for p in tips:
        fh.write(f">{p}\n{concat_nt[p]}\n")
Path(W / "partitions.txt").write_text("\n".join(parts) + "\n")
print(f"concatenated alignment: {len(tips)} tips x {pos - 1} nt "
      f"({len(keep) - len(tips)} dropped, >{MAX_GAP:.0%} gaps)", file=sys.stderr)

subprocess.run(["iqtree", "-s", str(W / "concat.fna"), "-m", "GTR+F+G4", "-fast", "-alrt", "1000",
                "-T", "2", "--prefix", str(W / "tree"), "-seed", "42", "-redo"],
               check=True, stdout=open(W / "iqtree.log", "w"), stderr=subprocess.STDOUT)

tree = Phylo.read(W / "tree.treefile", "newick")
tree.root_at_midpoint()
Phylo.write(tree, "data/backbone_tree.treefile", "newick")
terms = tree.get_terminals()
d = tree.distance
pat = pd.DataFrame([[0.0 if a is b else d(a, b) for b in terms] for a in terms],
                   index=[t.name for t in terms], columns=[t.name for t in terms])
pat.to_csv("data/backbone_patristic.tsv", sep="\t")
print(f"tree with {len(terms)} tips written")
