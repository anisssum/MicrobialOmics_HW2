"""Download everything the pipeline needs (run once; needs internet).

  1. PLSDB 2024_05_31_v2 metadata tables from figshare (article 27252609)
  2. the plasmid sequences of data/accessions.txt from NCBI nuccore
  3. the GenBank source qualifiers of those records (isolation_source, host, collection_date …)
  4. the BioSample attributes of their samples

Snapshot analysed in the project: PLSDB 2024_05_31_v2, NCBI retrieved 29 Nov 2026.
NCBI asks for an e-mail address in the User-Agent; set NCBI_EMAIL before running.
"""
import json, os, time, urllib.parse, urllib.request
from pathlib import Path

E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
FIG = "https://ndownloader.figshare.com/files/"
PLSDB_FILES = {"nuccore.csv": "49859742", "biosample.csv": "49859712", "typing.csv": "49859745",
               "taxonomy.csv": "49859727", "ecopaths.csv": "49859736", "amr.tsv": "49859748",
               "plasmidfinder.csv": "51520805", "README.md": "51520847"}
RAW = Path("data/raw"); (RAW / "plsdb").mkdir(parents=True, exist_ok=True)
(RAW / "ncbi").mkdir(parents=True, exist_ok=True)
UA = {"User-Agent": f"incp1-corridors/1.0 ({os.environ.get('NCBI_EMAIL', 'anonymous')})"}


def get(url, data=None, tries=4):
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers=UA,
                                         data=urllib.parse.urlencode(data).encode() if data else None)
            return urllib.request.urlopen(req, timeout=600).read()
        except Exception:
            time.sleep(3 * (i + 1))
    raise RuntimeError(url)


for name, fid in PLSDB_FILES.items():
    out = RAW / "plsdb" / name
    if not out.exists():
        out.write_bytes(get(FIG + fid))
        print("plsdb:", name)

accs = Path("data/accessions.txt").read_text().split()
fna = RAW / "ncbi" / "incp1_plasmids.fna"
if not fna.exists():
    with open(fna, "wb") as fh:
        for i in range(0, len(accs), 50):
            fh.write(get(E + "efetch.fcgi", dict(db="nuccore", rettype="fasta", retmode="text",
                                                 id=",".join(accs[i:i + 50]))))
            time.sleep(0.4)
    print("sequences:", len(accs))

gb = RAW / "ncbi" / "gb_context_all.tsv"
if not gb.exists():
    import re
    rows = []
    for i in range(0, len(accs), 20):
        txt = get(E + "efetch.fcgi", dict(db="nuccore", rettype="gb", retmode="text",
                                          id=",".join(accs[i:i + 20]))).decode()
        for rec in txt.split("\n//\n"):
            if not rec.strip():
                continue
            acc = (re.search(r"VERSION\s+(\S+)", rec) or [None, ""])[1]
            defn = (re.search(r"DEFINITION\s+([\s\S]*?)\nACCESSION", rec) or [None, ""])[1]
            src = (re.search(r"\s+ORGANISM\s+(.*)", rec) or [None, ""])[1]
            titles = " ~ ".join(m.group(1) for m in
                                re.finditer(r"\n\s{2}TITLE\s+([\s\S]*?)\n\s{2}JOURNAL", rec))
            feats = "; ".join(f"{m.group(1)}:{m.group(2)}" for m in re.finditer(
                r'/(isolation_source|host|note|lab_host|collection_date|country|geo_loc_name|'
                r'strain|plasmid)="([^"]{0,200})"', rec))[:2000]
            rows.append("\t".join(" ".join(str(x).split()) for x in
                                  (acc, src, defn, feats, titles)))
        time.sleep(0.4)
    gb.write_text("NUCCORE_ACC\torganism\tdefinition\tfeatures\tref_titles\n" + "\n".join(rows) + "\n")
    print("genbank context:", len(rows))

bs = RAW / "ncbi" / "biosample_attrs.tsv"
if not bs.exists():
    import csv, re
    import pandas as pd
    uids = sorted(set(pd.read_csv(RAW / "plsdb" / "nuccore.csv")
                      .query("NUCCORE_ACC in @accs").BIOSAMPLE_UID.dropna().astype(int)))
    rows = []
    for i in range(0, len(uids), 100):
        j = json.loads(get(E + "esummary.fcgi", dict(db="biosample", retmode="json",
                                                     id=",".join(map(str, uids[i:i + 100])))))
        for u in j["result"]["uids"]:
            r = j["result"][u]
            sd = r.get("sampledata", "")
            def q(n):
                m = re.search(rf'attribute_name="{n}"[^>]*>([^<]*)<', sd)
                return m.group(1) if m else ""
            rows.append("\t".join(" ".join(str(x).split()) for x in
                                  (u, r.get("accession", ""), q("collection_date"),
                                   q("isolation_source"), q("host"), q("geo_loc_name"),
                                   q("env_broad_scale"), q("env_local_scale"), q("env_medium"),
                                   q("sample_type"))))
        time.sleep(0.4)
    bs.write_text("BIOSAMPLE_UID\tBIOSAMPLE_ACC\tcollection_date\tisolation_source\thost\t"
                  "geo_loc_name\tenv_broad_scale\tenv_local_scale\tenv_medium\tsample_type\n"
                  + "\n".join(rows) + "\n")
    print("biosample attributes:", len(rows))
print("done")
