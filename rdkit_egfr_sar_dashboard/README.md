# RDKit EGFR SAR Dashboard

An end-to-end small-molecule data pipeline built on public data: ChEMBL bioactivity records → a cleaned
compound table → one congeneric series → computed properties → an R-group SAR table → a Streamlit
dashboard a chemist could actually read.

The subject is **EGFR** (ChEMBL target `CHEMBL203`) and a 51-compound **4-anilinoquinazoline** series —
the chemotype of gefitinib and erlotinib. Potencies span 4.92–10.60 pIC50 — a factor of 480,000.

The project exists to learn cheminformatics and the RDKit API properly, so the notebooks are written to be
read: each one opens with the chemistry concept in plain words, shows its work, and closes with a
"decisions and trade-offs" cell recording what was chosen and what was given up.

![SAR at the aniline-meta position](docs/img/03_sar_by_substituent.png)

## Quickstart

```bash
python3.11 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt

streamlit run app.py          # the dashboard — processed data is committed, so this works immediately
```

All processed data is committed, so the app and notebooks 03–05 run without any network access. To
rebuild the pipeline from scratch, run the notebooks in order: `01_fetch` → `02_clean` → `03_series` →
`04_properties` → `05_sar_table`. Only `01_fetch` needs the network, and it skips the download when
`data/raw/egfr_ic50_raw.parquet` is already present.

> **RDKit is pinned to `2026.3.6`.** Version `2026.9.2` raises `bad any cast` on Murcko scaffold
> perception, which breaks notebook 03.

## Pipeline

Each notebook writes parquet; the next one reads it. Nothing is passed in memory, so any stage can be
rerun on its own, and the app depends only on files.

```
ChEMBL web API
      │
  01_fetch ──────▶ data/raw/egfr_ic50_raw.parquet          24,925 IC50 rows
      │
  02_clean ──────▶ data/processed/egfr_compounds.parquet    9,197 compounds
      │                            activities_clean.parquet
  03_series ─────▶ data/processed/series.parquet               51 compounds, one assay
      │
  04_properties ─▶ data/processed/series_props.parquet      + MW, logP, TPSA, QED, LE, LipE, alerts
      │
  05_sar_table ──▶ data/processed/sar_table.parquet         core + R1…R9 + potency
      │                            mmp_pairs.parquet          112 matched pairs
      │                            rgroup_core.json           core, labels, settings
      ▼
   app.py  (Streamlit — reads parquet only, never calls ChEMBL)
```

| Notebook | What it does |
|---|---|
| `01_fetch` | Pulls EGFR IC50 binding-assay records with `chembl_webresource_client`; caches the raw pull and a `fetch_log.json` for provenance. |
| `02_clean` | Filters to exact `=` values in nM, converts to pIC50, standardizes structures (largest fragment, uncharge, canonical SMILES), and merges replicate measurements by median with a noisy flag. |
| `03_series` | Finds the dominant chemotype by Bemis-Murcko scaffold clustering, collects it by substructure query, and restricts to a single source document so the assay is constant. |
| `04_properties` | Computes MW, cLogP, TPSA, HBD/HBA, rotatable bonds, QED, ligand efficiency and LipE; flags Rule-of-Five violations and PAINS/Brenk structural alerts. |
| `05_sar_table` | Decomposes every compound into core + R-groups, prunes uninformative positions, builds the SAR table, and finds matched molecular pairs and activity cliffs. |
| `rdkit_basics/R1–R4` | Standalone RDKit warm-ups: molecules and salts; SMARTS, scaffolds and MCS; fingerprints and similarity; descriptors, filters and R-group decomposition. |

## Results

**The series is not a lipophilicity artifact.** pIC50 correlates with logP at r = 0.26, which is what makes
the substituent effects worth reading at all.

![pIC50 vs logP](docs/img/02_pic50_vs_logp.png)

**Substituent effects at the aniline-meta position (R3)** are large and consistent. Across the 16 matched
pairs that swap H for a halogen there, the halogen is worth a median **+1.6 log units** (mean +1.8), and
the trend survives stratification by R2 (Cl − Br = +1.2 within R2 = OMe, +2.3 within R2 = NH₂). At
quinazoline-6 (R2), NO₂ is clearly the worst group tested (5.62, n=4), while the best well-supported
groups are NH₂ (8.42, n=6) and OMe (8.33, n=16); a single OPr compound scores higher still (9.77) but
rests on one measurement.

**57 of 112 matched molecular pairs are activity cliffs** — a single substituent change worth ≥ 1 log
unit. That is a steep SAR, and it is the argument for a tool that puts pairs side by side.

![R2 x R3 grid](docs/img/04_sar_grid.png)

The grid above is the honest version: each cell shows the **best real compound** at that combination, with
`n=` where a cell holds more than one. Only 29 of 78 cells are filled, and 21 of those hold exactly one
compound — the sparsity is the most important thing on the chart.

## Design decisions

The decisions that shaped the result, and what each one cost:

| Decision | Why | Trade-off |
|---|---|---|
| Median across replicate measurements, with min/max and a noisy flag retained | Gefitinib's EGFR pIC50 spans five log units across 46 ChEMBL papers — the compound didn't change, the assays did | A single number still hides disagreement unless the flag is surfaced |
| Restrict the series to one source document | Keeps the assay constant, so substituent effects are comparable | 51 compounds instead of several hundred |
| Exact scaffold to *find* the chemotype, substructure query to *collect* it | Murcko splits the series: gefitinib's morpholine is a ring, so the scaffold keeps it | Two steps instead of one |
| Permissive R-group decomposition, then prune on signal | Strict mode rejects 8 of 51 compounds; permissive mode invents columns R4–R9 for unlabelled substitution | Requires an explicit pruning rule and a reason for it |
| Prune by effect size, not by tidiness | The obvious rule (drop positions with ≤ 2 distinct values) deleted the single most informative compound in the series and **fabricated** a matched pair between molecules differing at two positions | Keeps 8 of 9 positions, so the table is wider |
| **Never aggregate over distinct molecules** | A pivot cell holding several compounds holds different molecules, not replicates. The R2×R3 mean pools 30 of 51 compounds, and its worst cell averages molecules 4.27 log units apart | 3-D structure must be shown by faceting or conditioning, which is harder to read than one flat grid |
| Show structural alerts with their reason, never as a filter | The Brenk filter flags "aniline" on ten compounds — but the aniline NH is the hinge-binding group of the entire chemotype | The user has to read a tooltip instead of trusting a checkbox |
| App reads parquet only, never the API | An API outage cannot take the tool down (ChEMBL returned 500s during development) | Data is only as fresh as the last notebook run |
| Radar axes picked by measured independence, not by the familiar profile | The conventional potency/selectivity/safety/stability/permeability/solubility hexagon needs four properties this data does not contain, and the obvious substitutes (LE, LipE, QED) are recombinations of each other | Six axes that are honest but unfamiliar, and no comparison to the profiles chemists are used to reading |
| Evidence on an absolute scale while every other axis is a percentile | Percentile ranks over a series where 40 of 51 compounds have one measurement would place unconfirmed potencies mid-axis | One axis follows a different rule from the other five, which has to be explained in the UI |

The pruning decision is the one worth dwelling on. Dropping "boring" columns before analysis looked like
tidying; it silently changed the data. The fix — keep any position whose compounds deviate ≥ 1 log unit
from their look-alikes — raised the Free-Wilson model fit from R² 0.687 to **0.877** (RMSE 0.74 → 0.46),
entirely from five columns that each contain one or two compounds.

## Dashboard

```bash
streamlit run app.py
```

Four tabs over the same filtered selection: **Structures** (paged grid, warning marks on
single-measurement potencies), **SAR table** (typed columns and a configurable R-group grid), **Property
plots** (pIC50 vs any property with live Pearson r, plus LE and LipE), **Compound detail** (structure,
all measurements across papers, R-groups, alerts with reasons, modelled dose-response curves, a
six-axis profile radar, and Tanimoto nearest neighbours).

The grid offers *best*, *worst*, *count* and *spread* per cell — **deliberately no mean**, for the reason
in the table above. Every cell holding more than one compound is annotated with its count, and a "show
every compound" view plots one mark per molecule with nothing aggregated.

**Dose-response curves** compare up to eight compounds on one axis. ChEMBL stores a fitted IC50 per
measurement and never the underlying concentration points, so these curves are drawn from pIC50 with a
Hill slope of 1 and a 0–100% range. The midpoint is real; the shape is an assumption, and the chart says
so.

**The profile radar** carries six axes chosen by correlation rather than convention: potency, leanness
(heavy atoms), polarity control (TPSA), donor economy (HBD), evidence (measurement count) and structural
novelty (1 − mean Tanimoto to the series). The worst correlation between any two is 0.53. LE, LipE and
QED are excluded because they are recombinations of axes already present — LE and LipE correlate with
pIC50 at 0.86 and 0.89 in this series, so separate spokes would draw one fact three times. Ranks are
percentiles over the filtered view; **evidence** alone uses an absolute log scale, because 40 of the 51
compounds carry a single measurement and a percentile would tie that whole block mid-axis, reading as
middling confidence for numbers nobody has reproduced.

<!-- Screenshot: save as docs/img/app_sar_table.png -->
![Dashboard — SAR table tab](docs/img/app_sar_table.png)

## Data provenance

| | |
|---|---|
| Source | ChEMBL web services, release **ChEMBL_37**, fetched **2026-11-20** |
| Target | `CHEMBL203` — EGFR, *Homo sapiens* |
| Query | `standard_type = IC50`, `assay_type = B` (binding) → 24,925 rows |
| Series | `CHEMBL1129291` (source document), assay `CHEMBL680017`, 51 compounds |
| Core | 4-anilinoquinazoline, `c1ccc(Nc2ncnc3ccccc23)cc1` |

The cleaning funnel is recorded step by step in `data/processed/clean_log.json`, and the series selection
in `series_core.json`. `data/raw/pages/` (the API pagination cache, ~47 MB) is excluded from the repo;
notebook 01 regenerates it.

## Limitations

- **One assay, one paper.** Clean comparisons, but the conclusions do not generalize beyond this series.
- **Thin cells.** Several substituent positions rest on one or two compounds. The numbers are questions for
  a chemist, not findings.
- **Computed, not measured.** logP, TPSA and QED are predictions from the molecular graph.
- **Dose-response curves are modelled.** ChEMBL holds no raw concentration points for these compounds.
  The curves show where each IC50 sits, not how steeply the compound actually responds.
- **No selectivity, safety or metabolic stability.** Notebook 01 fetches a single target, so there is
  nothing to compute selectivity against, and the download contains no tox or ADME assays. The `variant`
  column covers EGFR resistance mutants, which is a different question. Structural alerts are not a
  safety score, for the reason in the decisions table.
- **Radar ranks are relative to the current filter.** A value of 1.00 means best among the compounds the
  sidebar has left on screen, not good in absolute terms.
- **GitHub does not render Plotly.** Interactive figures in `05_sar_table.ipynb` appear blank in GitHub's
  notebook preview; run the notebook, or see the exported PNGs in `docs/img/`.
- **Free-Wilson is in-sample.** R² 0.877 is a fit, not a validated prediction, and the model cannot
  represent interactions between positions.

## Repository map

```
01_fetch.ipynb … 05_sar_table.ipynb   the pipeline, in order
rdkit_basics/R1–R4                    standalone RDKit warm-ups
app.py                                Streamlit dashboard
learning_notes.md                     concepts, decisions, and an RDKit API reference by functionality
READING_PLAN.md                       background reading mapped to each notebook
requirements.txt                      pinned dependencies
data/raw/                             the ChEMBL pull + fetch log
data/processed/                       parquet handed between notebooks; what the app reads
docs/img/                             exported figures
```

`learning_notes.md` is the long-form companion: what each concept means, why each decision was made, and
an appendix cataloguing every RDKit class and method used here, grouped by purpose with input and output
types.

## Data licence

Bioactivity data is from [ChEMBL](https://www.ebi.ac.uk/chembl/), released by EMBL-EBI under
[CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/).
