"""Gene calling, protein clustering, and the IncP-1 backbone core-gene set.

1. Prodigal (-p meta) calls genes on all IncP-1 plasmid sequences with identical settings,
   so presence/absence is not an artefact of how each record was annotated by its submitter.
2. MMseqs2 easy-cluster (40% identity, 80% bidirectional coverage) groups the proteins into
   orthogroups (OGs).
3. The backbone is defined as the OGs that are single-copy and present in at least MIN_PREV
   of the plasmids. These are the replication/transfer/stability genes shared by the whole
   IncP-1 group, as opposed to the accessory cargo (transposons, AMR cassettes).

Input : data/raw/ncbi/incp1_plasmids.fna
Output: work/genes/{proteins.faa,cds.fna,genes.tsv}, work/og/orthogroups.tsv,
        data/backbone_ogs.txt, data/plasmid_og_matrix.tsv
"""
import subprocess, collections, sys
from pathlib import Path
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq

MIN_PREV = 0.90
FNA = Path("data/raw/ncbi/incp1_plasmids.fna")
G = Path("work/genes"); G.mkdir(parents=True, exist_ok=True)
OG = Path("work/og"); OG.mkdir(parents=True, exist_ok=True)

# ---- 1. gene calling -------------------------------------------------------
if not (G / "proteins.faa").exists():
    clean = G / "input.fna"
    with open(clean, "w") as fh:
        for r in SeqIO.parse(FNA, "fasta"):
            fh.write(f">{r.id}\n{str(r.seq).upper()}\n")
    subprocess.run(["prodigal", "-i", str(clean), "-p", "meta", "-q",
                    "-a", str(G / "prodigal.faa"), "-d", str(G / "prodigal.fna"),
                    "-o", str(G / "prodigal.gff"), "-f", "gff"], check=True)
    faa, fna, rows = [], [], []
    cds = {r.id: r for r in SeqIO.parse(G / "prodigal.fna", "fasta")}
    for rec in SeqIO.parse(G / "prodigal.faa", "fasta"):
        plasmid, idx = rec.id.rsplit("_", 1)
        d = dict(kv.split("=", 1) for kv in rec.description.split(" # ")[-1].split(";") if "=" in kv)
        if d.get("partial", "00") != "00":
            continue
        aa = str(rec.seq).rstrip("*")
        if len(aa) < 50:
            continue
        gid = f"{plasmid}|g{int(idx):04d}"
        parts = rec.description.split(" # ")
        start, end, strand = int(parts[1]), int(parts[2]), int(parts[3])
        faa.append(f">{gid}\n{aa}\n")
        fna.append(f">{gid}\n{str(cds[rec.id].seq).upper()}\n")
        rows.append(f"{gid}\t{plasmid}\t{start}\t{end}\t{'+' if strand == 1 else '-'}\t{len(aa)}")
    (G / "proteins.faa").write_text("".join(faa))
    (G / "cds.fna").write_text("".join(fna))
    (G / "genes.tsv").write_text("gene\tplasmid\tstart\tend\tstrand\taa_len\n" + "\n".join(rows) + "\n")
    print(f"{len(rows)} genes on {len(set(r.split(chr(9))[1] for r in rows))} plasmids", file=sys.stderr)

# ---- 2. clustering ---------------------------------------------------------
if not (OG / "all_cluster.tsv").exists():
    subprocess.run(["mmseqs", "easy-cluster", str(G / "proteins.faa"), str(OG / "all"),
                    str(OG / "tmp"), "--min-seq-id", "0.4", "-c", "0.8", "--cov-mode", "0",
                    "-s", "7.5", "--threads", "2"], check=True,
                   stdout=open(OG / "mmseqs.log", "w"), stderr=subprocess.STDOUT)

cl = collections.defaultdict(list)
for line in open(OG / "all_cluster.tsv"):
    rep, mem = line.split()
    cl[rep].append(mem)
with open(OG / "orthogroups.tsv", "w") as fh:
    fh.write("og\tgene\n")
    for i, (_, mems) in enumerate(sorted(cl.items(), key=lambda x: -len(x[1]))):
        for mm in mems:
            fh.write(f"OG{i:05d}\t{mm}\n")

og = pd.read_csv(OG / "orthogroups.tsv", sep="\t")
og["plasmid"] = og.gene.str.split("|").str[0]
plasmids = sorted(og.plasmid.unique())
counts = og.groupby(["og", "plasmid"]).size().unstack(fill_value=0)
prev = (counts > 0).sum(axis=1) / len(plasmids)
single = (counts.where(counts > 0).max(axis=1) == 1)
backbone = sorted(prev[(prev >= MIN_PREV) & single].index)
Path("data/backbone_ogs.txt").write_text("\n".join(backbone) + "\n")
counts.to_csv("data/plasmid_og_matrix.tsv", sep="\t")
print(f"{len(plasmids)} plasmids, {counts.shape[0]} orthogroups, {len(backbone)} backbone OGs "
      f"(single copy, prevalence >= {MIN_PREV})")
print("prevalence of backbone OGs:", round(prev[backbone].min(), 3), "-", round(prev[backbone].max(), 3))
