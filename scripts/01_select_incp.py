"""Select IncP-1 plasmids from PLSDB 2024_05_31_v2.
IncP-1 = PlasmidFinder 'IncP1' hit OR MOB-suite replicon type 'IncP' (MOB-typer IncP = IncP-1 rep (trfA) family).
Output: data/incp1_accessions.txt, data/incp1_meta_raw.tsv"""
import pandas as pd, re
R = "data/raw/plsdb/"
pf = pd.read_csv(R + "plasmidfinder.csv")
ty = pd.read_csv(R + "typing.csv")
pf_ids = set(pf[pf.typing.str.contains("IncP1", na=False)].NUCCORE_ACC)
mob_ids = set(ty[ty["rep_type(s)"].fillna("").apply(lambda s: "IncP" in s.split(","))].NUCCORE_ACC)
ids = pf_ids | mob_ids
nc = pd.read_csv(R + "nuccore.csv")
bs = pd.read_csv(R + "biosample.csv", low_memory=False)
tx = pd.read_csv(R + "taxonomy.csv")
m = nc[nc.NUCCORE_ACC.isin(ids)].merge(bs, on="BIOSAMPLE_UID", how="left").merge(tx, on="TAXONOMY_UID", how="left") \
      .merge(ty, on="NUCCORE_ACC", how="left")
m["in_plasmidfinder"] = m.NUCCORE_ACC.isin(pf_ids); m["in_mob"] = m.NUCCORE_ACC.isin(mob_ids)
m.to_csv("data/incp1_meta_raw.tsv", sep="\t", index=False)
open("data/incp1_accessions.txt", "w").write("\n".join(sorted(ids)) + "\n")
print(len(ids), "plasmids;", len(pf_ids), "PlasmidFinder IncP1;", len(mob_ids), "MOB IncP;", len(pf_ids & mob_ids), "both")
print("biosamples:", m.BIOSAMPLE_UID.nunique())
