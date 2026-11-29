# Microbial genetic corridors: do IncP-1 plasmid backbones connect wastewater, farms, fresh water and people?

*Microbial Omics (ITMO, 2026), metagenomics mini-project. Author: Anna Chesnokova*

## Question

Mobile genetic elements move resistance genes between ecosystems, but it is hard to say **which
environments actually connect** the evolutionary histories of those elements. This project asks
that question for one element class, **IncP-1 plasmids** — broad-host-range conjugative plasmids
that replicate in most Proteobacteria and are the classic vehicles of environmental antibiotic
resistance.

Rather than tracking individual AMR genes, which move between plasmids on transposons, the
analysis follows the **plasmid backbone** (replication, transfer and stability genes). Two
plasmids with a near-identical backbone found in two different environments are evidence that
those two environments exchange elements.

* **H0 (isolated compartments).** Each environment keeps its own IncP-1 lineages. Backbone
  phylogeny and ecology are coupled, and the same backbone is not found in two compartments
  more often than chance.
* **H1 (corridors).** Some compartments — wastewater is the usual suspect — repeatedly share
  backbones with the others and so act as bridges between otherwise separate populations.

## Why PLSDB rather than raw metagenomes

The brief suggests recovering longer genomic neighbourhoods from metagenomes. That is not
possible here: assembling even a handful of wastewater metagenomes needs tens of CPU-hours and
hundreds of GB, and this analysis ran on 2 cores. The project therefore uses
[PLSDB 2024_05_31_v2](https://ccb-microbe.cs.uni-saarland.de/plsdb2025/), which solves the same
problem from the other end:

* its plasmids are **complete, circular sequences**, so the whole genomic neighbourhood is
  already assembled — exactly what short-read metagenome assemblies usually fail to deliver;
* every record carries curated **ecosystem, host and location metadata**, which is what the
  corridor question needs;
* it ships **MOB-suite replicon typing, PlasmidFinder replicons and AMRFinderPlus/RGI calls**,
  so the element class can be defined reproducibly.

The cost is a sampling bias towards culturable hosts and clinical isolates. That bias is the
main limitation of the study and is treated as such throughout.

## Data

| Source | What was taken |
|---|---|
| PLSDB 2024_05_31_v2 (figshare 27252609) | `nuccore`, `biosample`, `taxonomy`, `typing` (MOB-suite), `plasmidfinder`, `amr` (AMRFinderPlus), `ecopaths` |
| NCBI nuccore | the 681 plasmid sequences, and the GenBank source qualifiers (`isolation_source`, `host`, `collection_date`, `geo_loc_name`) |
| NCBI biosample / taxonomy | BioSample attributes and the taxonomy division of each inferred eukaryotic host |

**How the dataset narrows.** Four numbers appear below and they are four nested sets:

| step | plasmids | why |
|---|---|---|
| IncP replicon in PLSDB | **681** | MOB-suite `IncP` or PlasmidFinder `IncP1`; this label is broader than IncP-1 |
| carry ≥ 50 % of the R751 backbone | **167** | the actual IncP-1 study set |
| tips of the backbone tree | **162** | 5 more dropped: > 30 % gaps in the concatenated core-gene alignment |
| with an ecological compartment | **111** | the rest are lab strains or records with no usable metadata |

The 681 are used for gene calling and orthogroup clustering, the 167 define the element class,
the tree and every test run on the 162, and the corridor statistics on the 111.

**Element class.** 681 plasmids with a MOB-suite `IncP` replicon or a PlasmidFinder `IncP1` hit.
This label is broader than the IncP-1 group itself, so the study set is narrowed to the
**167 plasmids that carry at least half of the orthogroups of the IncP-1β reference plasmid
R751** (NC_001735.4). Their size distribution (median 58 kb, range 37–197 kb) and their host
range (*Pseudomonas*, *Xanthomonas*, *Escherichia*, *Delftia*, *Burkholderia*, *Achromobacter*…)
match the IncP-1 group as described in the literature.

**Compartments** are assigned by `scripts/02_ecology.py` from GenBank source qualifiers first,
then the inferred eukaryotic host, then BioSample attributes: wastewater, agricultural,
freshwater, human, plus `other_host`, `lab` and `unassigned`, which are excluded from the tests.
111 of the 162 tips of the tree carry a compartment.

## Pipeline

```
PLSDB metadata + 681 IncP-1-type plasmid sequences
  └─ 01 select the element class (MOB IncP / PlasmidFinder IncP1)
  └─ 02 compartment assignment from GenBank + BioSample + host taxonomy
  └─ 03 Prodigal (-p meta) → MMseqs2 (40 % id, 80 % cov) → 11,087 orthogroups
        → IncP-1 study set = ≥ 50 % of the R751 backbone orthogroups
  └─ 04 31 core backbone orthogroups (≥ 90 % prevalence, mostly single copy)
        → MAFFT → trimAl → codon-aware concatenation (25,197 nt)
        → 5 plasmids dropped (> 30 % gaps) → 162 tips
        → IQ-TREE (GTR+F+G4, SH-aLRT 1000) → backbone tree, patristic distances
  └─ 05 genotypes (≤ 0.005 subst./site) and lineages (≤ 0.05); corridor and bridge tests
        against 9,999 label permutations and a conditional null; host jumps; timing; AMR
  └─ 06 figures
```

## Results

![Fig. 1](results/figures/Fig1_dataset_phylogeny.png)

**Fig. 1.** The dataset. (A) Maximum-likelihood backbone phylogeny of 162 IncP-1 plasmids, built
from 31 concatenated core backbone genes (25,197 nt, GTR+F+G4); dots mark nodes with SH-aLRT ≥ 95
and the strip on the right gives the compartment. (B, C) Compartment and host-genus composition.
(D) Host genus by compartment: the same genera occur in several compartments, and single
compartments hold several genera.

![Fig. 1b](results/figures/Fig1b_genotype_tree.png)

**Fig. 1b.** The same tree collapsed to one tip per backbone genotype (plasmids whose backbones
differ by ≤ 0.005 substitutions per site), so that the clusters of near-identical plasmids are
legible. (A) Genotype phylogeny. (B) How many plasmids each genotype contains and which
compartments they come from; grey is "no compartment assigned". The seven bars with two or more
colours are the corridors analysed below.

### 1. Compartments are not randomly placed on the backbone phylogeny

Fitch parsimony of the compartment character on the backbone tree needs **42 changes, against
56.4 ± 2.6 expected** when the labels are shuffled over the tips (p = 0.001, 999 permutations).
Most IncP-1 backbone lineages therefore stay inside one compartment: ecology and backbone
ancestry are coupled. This is the part of **H0 that survives**.

![Fig. 2](results/figures/Fig2_corridors.png)

**Fig. 2.** Corridors. (A) The seven backbone genotypes found in more than one compartment.
(B) Shared genotypes per compartment pair. (C) How many shared genotypes each compartment takes
part in.

### 2. All four compartments are nevertheless connected, and the connections are old and global

Seven of the 43 backbone genotypes (16 %) occur in more than one compartment, and **all six
possible corridors exist**. Two genotypes span **all four compartments**:

| genotype | plasmids | compartments | host genera | countries | years |
|---|---|---|---|---|---|
| G022 | 27 | all four | 9 | Argentina, Australia, Canada, China … | 1985–2021 |
| G024 | 16 | all four | 6 | Brazil, China, Japan, Norway | 2007–2018 |
| G008 | 17 | wastewater, agricultural, freshwater | 1 | Croatia, Germany, Japan, Portugal | 1986–2016 |

The same backbone therefore turns up on several continents, across four decades, and in up to
nine different bacterial genera.

### 3. These are plasmid movements, not the spread of one bacterial clone

Of the 325 near-identical backbone pairs that cross a compartment and come from different
BioSamples, **97 % sit in a different bacterial host genus** (93 % within a compartment;
Fisher exact OR = 2.28, p = 0.083). A shared backbone is not simply the same strain sampled twice.

### 4. Wastewater and agriculture are the leading bridges — but the evidence is not significant

Wastewater and agriculture each take part in 6 of the 7 shared genotypes, against 4 for
freshwater and for the human compartment, and wastewater–agriculture is the strongest single
corridor at every clustering threshold tested (3 genotype cuts and 3 lineage cuts,
`results/tables/sensitivity.tsv`). Against a conditional null that keeps the number of
multi-compartment genotypes and only redraws which compartments they involve, **no corridor
reaches significance** (best: wastewater–agriculture at the lineage level, p = 0.085).
With only seven shared genotypes the study has too little power to single out one bridge.
This is the **negative half of the result**.

![Fig. 3](results/figures/Fig3_evidence.png)

**Fig. 3.** (A) Cross-compartment pairs almost always change host genus. (B) Plasmids whose
backbone is shared between compartments carry far more resistance genes. (C) AMR cargo by
compartment.

### 5. The corridor backbones are the resistance-carrying ones

Plasmids belonging to a multi-compartment genotype carry a **median of 5 distinct AMR genes,
against 0 for compartment-restricted plasmids** (Mann–Whitney p = 0.002). Across compartments,
wastewater plasmids carry the most resistance (median 6; Kruskal–Wallis p = 0.027). The
backbones that cross ecological boundaries are exactly the ones loaded with resistance.

### 6. Direction in time is not resolved

Among 66 dated cross-compartment pairs, wastewater is the earlier member 24 times and the later
member 12 times (binomial p = 0.065; permutation p = 0.077). The compartments differ strongly in
when they were sampled (median collection year: agricultural 2006, freshwater 2009, wastewater
2016, human 2019), so this cannot be separated from sampling history. **No directional claim is
made.**

## Conclusion

IncP-1 backbones are ecologically structured, yet a small set of them — 16 % of the backbone
genotypes — is shared across wastewater, agricultural, freshwater and human samples, in
different host genera, on different continents and across decades, and these shared backbones
carry most of the resistance cargo. Wastewater and agriculture look like the bridges, but with
the public plasmid record the difference between them and the other compartments is not
statistically supported. Resolving which environment is the bridge needs temporally and
spatially matched sampling of the four compartments, not more records of the same kind.

All numbers quoted here are in [`results/stats.txt`](results/stats.txt).

## Reproduce

```bash
git clone <this repo> && cd <repo>
conda env create -f environment.yml && conda activate incp1-corridors
bash run_all.sh      # downloads the data, then runs 01–06 (~40 min on 2 cores)
```

* `data/accessions.txt` fixes the 681 plasmid records; `data/raw_checksums.md5` records the
  exact PLSDB snapshot that was analysed (figshare 27252609, downloaded 29 Nov 2026).
* Raw data (~120 MB) are not in git. `scripts/00_download.py` fetches everything again.
* All random steps use seed 42 (9,999 permutations for the corridor tests, 999 for parsimony).
* Versions: Prodigal 2.6.3, MMseqs2, DIAMOND, MAFFT 7.5, trimAl 1.4, IQ-TREE 3, Biopython,
  pandas, SciPy, statsmodels, networkx, matplotlib — pinned in `environment.yml`.

```
data/accessions.txt            the element class, as a list of accessions
data/ref/                      host taxid → NCBI division table
scripts/00_download.py … 06_figures.py
results/figures/               Fig1–Fig3 (vector PDF + 300 dpi PNG)
results/tables/                shared genotypes, corridor and bridge tests, pairs, sensitivity
results/stats.txt              every number quoted above
slides/                        5-minute presentation
```

## Limitations

* **Sampling, not biology, limits the answer.** PLSDB is dominated by clinical and culturable
  isolates; wastewater and freshwater are thinly sampled (31 and 18 plasmids). The corridor
  counts are small for that reason, not because corridors are rare.
* **Compartment labels are text-mined** from GenBank and BioSample fields. They were assigned by
  explicit rules (`scripts/02_ecology.py`) rather than by hand, but a record described only as
  "soil" may come from a farm or from a forest.
* **Backbone genotype ≠ identical plasmid.** Two plasmids with the same backbone can carry
  completely different cargo; the corridor claim is about the backbone, not the whole element.
* **No direction of transfer.** Collection dates are sparse and confounded with sampling era.
* **One element class.** IncP-1 is the broadest-host-range group there is, so these corridors
  are an upper bound rather than a typical picture.

## Method reuse

The design follows Asadullin *et al.* 2025, *J. Insect Sci.* 25:ieaf093
([PMC12726919](https://pmc.ncbi.nlm.nih.gov/articles/PMC12726919/)), which asked the same
question for the hive–plant microbiota: define discrete environments, find the units shared
between them, test the sharing against permutation nulls, and read the transmission structure
off the resulting network. Here the shared unit is a plasmid backbone genotype instead of a
zOTU, and the phylogeny replaces the 16S amplicon.
