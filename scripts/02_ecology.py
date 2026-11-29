"""Assign every IncP-1 plasmid to an ecological compartment.

Evidence, in order of priority:
  0. laboratory strains and lab stocks are flagged and excluded (they have no ecology);
  1. the GenBank source qualifiers of the record itself (isolation_source, host, note),
     which are far more complete than the BioSample attributes for older environmental records;
  2. the eukaryotic host PLSDB inferred for the sample (ECOSYSTEM_taxid) plus the NCBI taxonomy
     division of that host (data/ref/host_taxid_division.tsv);
  3. a keyword search over PLSDB ecosystem tags and the BioSample attributes from NCBI.

Compartments
  wastewater   : sewage, WWTP influent/effluent, activated sludge, anaerobic digesters, drainage
  agricultural : soil, manure, slurry, compost, farm animals, crops, plant surfaces, retail meat
  freshwater   : rivers, lakes, ponds, groundwater, drinking and surface water, their sediments
  human        : clinical specimens and human body sites
  other_host   : other animals/insects not part of farming (kept apart, not a target compartment)
  lab          : laboratory strains and stocks
  unassigned   : no usable ecological information

Input : data/incp1_meta_raw.tsv, data/raw/ncbi/{biosample_attrs,gb_context_all}.tsv,
        data/ref/host_taxid_division.tsv
Output: data/incp1_meta.tsv
"""
import re
import pandas as pd

m = pd.read_csv("data/incp1_meta_raw.tsv", sep="\t", low_memory=False)
at = pd.read_csv("data/raw/ncbi/biosample_attrs.tsv", sep="\t")
gb = pd.read_csv("data/raw/ncbi/gb_context_all.tsv", sep="\t")
tx = pd.read_csv("data/ref/host_taxid_division.tsv", sep="\t")

m = m.merge(at.drop(columns=["BIOSAMPLE_ACC"], errors="ignore"), on="BIOSAMPLE_UID", how="left")
m = m.merge(gb.rename(columns={"organism": "gb_organism", "definition": "gb_definition",
                               "features": "gb_features", "ref_titles": "gb_titles"}),
            on="NUCCORE_ACC", how="left")
m = m.merge(tx.rename(columns={"taxid": "ECOSYSTEM_taxid", "name": "host_name",
                               "division": "host_division"}), on="ECOSYSTEM_taxid", how="left")

# text layers, most specific first
m["gb_text"] = (m.gb_features.fillna("") + " | " + m.gb_definition.fillna("")
                + " | " + m.gb_titles.fillna("")).str.lower()
BS_COLS = ["ECOSYSTEM_tags", "ECOSYSTEM_query", "isolation_source", "host", "env_broad_scale",
           "env_local_scale", "env_medium", "sample_type", "BIOSAMPLE_title"]
m["bs_text"] = m[[c for c in BS_COLS if c in m]].fillna("").agg(" | ".join, axis=1).str.lower()
m["eco_text"] = (m.gb_text + " | " + m.bs_text)

LAB = r"laboratory (stock|strain)|lab stock|\blab strain\b|transconjugant|j53/|cv601|donor strain"
KEYWORDS = [
    ("wastewater", r"wastewater|waste water|sewage|sewer|activated sludge|\bsludge\b|wwtp|"
                   r"treatment plant|effluent|influent|septic|anaerobic (granule|digest)|drainage"),
    ("agricultural", r"\bsoil\b|paddy|manure|slurry|compost|\bfarm\b|livestock|poultry|swine|\bpig\b|"
                     r"piglet|cattle|bovine|\bcow\b|calf|chicken|broiler|turkey|sheep|goat|dairy|barn|"
                     r"agricultur|\bcrop\b|rhizosphere|phyllosphere|\bleaf\b|leaves|leaf spot|"
                     r"lettuce|strawberry|tomato|maize|wheat|\bmeat\b|pork|beef|retail|greenhouse|orchard"),
    ("freshwater", r"freshwater|fresh water|\briver\b|\blake\b|\bpond\b|\bstream\b|groundwater|"
                   r"drinking water|tap water|surface water|estuar|\bcreek\b|\bcanal\b|reservoir|"
                   r"river sediment|lake sediment|aquatic"),
    ("human", r"homo sapiens|\bhuman\b|patient|clinical|hospital|urine|urinary|urogenital|urethra|"
              r"\bblood\b|sputum|stool|fecal|feces|faec|rectal|wound|trachea|bronch|\bpus\b|\bswab\b|"
              r"catheter|\bcsf\b|abscess|nasal|throat|perineal|vagina|\blung\b|skin/soft tissue|"
              r"respiratory tract|bloodstream"),
]
PLANT_DIV = {"eudicots", "monocots"}
FARM_ANIMAL = {9823, 9825, 9031, 9940, 8839, 9913, 9903}
OTHER_HOST_DIV = {"flies", "true bugs", "bivalves", "crustaceans", "carnivores", "placentals",
                  "ray-finned fishes", "birds", "chordates", "vertebrates"}


def first_match(text):
    for name, pat in KEYWORDS:
        if re.search(pat, text):
            return name
    return None


def classify(row):
    if re.search(LAB, row.eco_text):
        return "lab", "lab_flag"
    hit = first_match(row.gb_text)                       # 1. GenBank source qualifiers
    if hit:
        return hit, "genbank"
    tid, div = row.ECOSYSTEM_taxid, row.host_division    # 2. inferred eukaryotic host
    if tid == 9606:
        return "human", "host_taxid"
    if isinstance(div, str):
        if div in PLANT_DIV or tid in FARM_ANIMAL:
            return "agricultural", "host_taxid"
        if div == "metagenomes" and "sludge" in str(row.host_name):
            return "wastewater", "host_taxid"
        if div in OTHER_HOST_DIV:
            return "other_host", "host_taxid"
    hit = first_match(row.bs_text)                       # 3. BioSample / PLSDB tags
    if hit:
        return hit, "biosample"
    return "unassigned", "none"


res = m.apply(classify, axis=1, result_type="expand")
m["compartment"], m["compartment_evidence"] = res[0], res[1]

year = m.gb_features.fillna("").str.extract(r"collection_date:([^;]+)")[0]
year = year.fillna(m.get("collection_date", pd.Series(index=m.index, dtype=object)).astype(str))
m["collection_year"] = pd.to_numeric(year.str.extract(r"((?:19|20)\d{2})")[0], errors="coerce")
m["record_year"] = pd.to_numeric(m.NUCCORE_CreateDate.astype(str).str[:4], errors="coerce")
m["country"] = m.gb_features.fillna("").str.extract(r"geo_loc_name:([^;:]+)")[0].str.strip()
share = pd.read_csv("data/r751_backbone_share.tsv", sep="\t", index_col=0).iloc[:, 0]
m["r751_backbone_share"] = m.NUCCORE_ACC.map(share)

m.to_csv("data/incp1_meta.tsv", sep="\t", index=False)
print(m.compartment.value_counts().to_string())
print()
print(pd.crosstab(m.compartment, m.compartment_evidence).to_string())
core = m[m.r751_backbone_share >= 0.5]
print(f"\nIncP-1 core set (>= 50% of R751 backbone OGs): {len(core)}")
print(core.compartment.value_counts().to_string())
print("\ncollection year, core set:")
print(core.groupby("compartment").collection_year.agg(["count", "min", "median", "max"]).to_string())
