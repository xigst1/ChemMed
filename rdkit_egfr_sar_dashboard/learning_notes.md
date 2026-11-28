
# 01_fetch

- gefitinib, erlotinib, afatinib, osimertinib: famous EGFR drugs, all kinase inhibitors

- ChEMBL: is a public database of bioactivity data, from journal papers
## Molecular similarity: Morgan fingerprints + Tanimoto

### How to read these scores
- Experiment: compared the 8 most-measured EGFR drugs to ATP (CHEMBL14249).
  - Morgan (ECFP4) Tanimoto ≈ 0.08–0.12; MACCS Tanimoto ≈ 0.45–0.55
- **Morgan ≈ 0.1 = structurally unrelated.** Rough guide for Morgan/ECFP4: > 0.4 often a close analogue, < 0.2 unrelated. For comparison: gefitinib vs erlotinib (same quinazoline core) = **0.41**.
- **MACCS scores run higher** (166 coarse yes/no keys such as "has aromatic N?"). Scores from different fingerprints can't be compared; always say which fingerprint you used.
- **Low similarity ≠ different binding.** The drugs imitate ATP's adenine hinge hydrogen bonds with different rings (quinazoline, pyrimidine). Fingerprints compare atoms and bonds, not binding shape → bioisosteres (Patrick Ch 13).

### Where this is used in practice
Yes. Fingerprints + Tanimoto is an everyday comp-chem tool:

| Use | Example |
|---|---|
| Similarity search | "Show me everything in our collection like this hit" |
| Nearest neighbours | Compound page in a dashboard listing its closest analogues |
| Clustering / series | Grouping compounds into chemical families (notebook 03) |
| Activity cliffs | Very similar compounds (Tanimoto > 0.8) with very different potency |
| ML applicability domain | Is a new compound similar to the training data, or is the prediction a guess? |
| Duplicates / registration | Spotting near-identical compounds and salt forms |

For a data pipeline / dashboard role, I'd build the plumbing: a similarity search endpoint (`GET /search?smiles=...`), a "similar compounds" panel, a clustering step, and "similar to" edges in the graph (Project 3).

In practice, similarity is used to compare compounds *within a project*, not drugs vs. the natural substrate.

### How deep to go
**Know well:**
- Morgan fingerprint (ECFP4) = small atom neighbourhoods (radius 2) encoded as bits; the default choice
- Tanimoto = shared bits / bits in either, 0–1; rough Morgan thresholds above
- Scores depend on the fingerprint; don't compare Morgan with MACCS
- Similar structure usually → similar activity, but not always (activity cliffs)

**Recognise only:** MACCS keys (older, coarse, legacy), atom-pair / topological / count fingerprints, similarity measures other than Tanimoto.

**Skip for now:** bit-collision details, fingerprint parameter tuning, 3D shape similarity.

**How I'd explain this:** "I compared EGFR drugs to ATP with Morgan fingerprints and got ~0.1. They bind the same pocket but look different in 2D, because they imitate adenine's hinge hydrogen bonds with different rings. So in a dashboard I'd use similarity for finding analogues within a series, not as a stand-in for binding mode."

### Where to read more
Patrick's book covers fingerprints and Tanimoto only lightly (it's a med-chem book, not a cheminformatics one). Chapter numbers are from the 6th edition; match by title.
- **Ch 17 Computers in medicinal chemistry:** sections on database searching, similarity and pharmacophore searching. Closest to this topic.
- **Ch 13 Drug design: optimizing target interactions:** bioisosteres, i.e. why different-looking groups can bind the same way (explains the ATP result).
- **Ch 12 Drug discovery: finding a lead:** using known ligands and natural substrates as starting points for leads.
- **Outside the book** (better coverage of the fingerprint side):
  - RDKit "Getting Started in Python", section *Fingerprinting and Molecular Similarity*: https://www.rdkit.org/docs/GettingStartedInPython.html (source in the repo: `rdkit/rdkit` → `Docs/Book/GettingStartedInPython.rst`). Most useful parts: Morgan Fingerprints, MACCS Keys, Explaining bits from fingerprints, Similarity maps
  - TeachOpenCADD talktorial on compound similarity (ligand-based screening)

# 02_clean

## Key concepts

### pIC50
- **pIC50 = −log10(IC50 in mol/L) = 9 − log10(IC50 in nM)**. Higher = more potent.
- 10 µM → 5 (weak) · 1 µM → 6 · 100 nM → 7 (good) · 10 nM → 8 · 1 nM → 9 (very potent)
- **1 log unit = 10-fold.** A gain of 0.5 ≈ 3× more potent.
- **Average on the log scale, not in nM.** The mean of 1 nM and 1000 nM is ~500 nM (dominated by the weak value); the mean pIC50 is 7.5 (≈ 32 nM).
- Assay noise is roughly constant on the log scale (often ±0.3–0.5 units), which is another reason to work in pIC50.
- **pChEMBL value** = ChEMBL's own −log10(molar) number, computed only for clean, exact (`=`) values in convertible units.

### Censored values
- `>10,000 nM` means "tested up to 10 µM, no effect" — a bound, not a number. ~6,400 of 25k EGFR rows.
- Can't go into a median, but they are real information about **inactive** compounds → could be kept as labels for a classification model, or shown as "inactive" in a dashboard.
- Most common thresholds in this dataset: 10,000 nM (938 rows), 1,000 nM, 100,000 nM.

### Structure standardization (why salts matter)
- Drugs are often sold as **salts** (gefitinib hydrochloride) for solubility. In SMILES a salt is separate pieces joined by `.`.
- RDKit `rdMolStandardize`: `Cleanup` → `LargestFragmentChooser` (drops counter-ions) → `Uncharger` (neutralizes `[NH+]` etc.) → canonical SMILES.
- In the EGFR data this merged 40 compounds that were the same molecule written as different salt or charge forms.
- Not handled here: **tautomers** (same molecule, H in a different place). RDKit has `TautomerEnumerator` but it's slow.
- Real registration systems do all of this: canonical structure, salt forms, parent vs. batch.

### Replicates and assay variability
- ~80% of EGFR compounds were measured only once. Of those measured more than once, **37% disagree by more than 10-fold**.
- **Gefitinib's wild-type pIC50 spans 4.6 to 10.0 across 46 papers.** The compound didn't change — the assays did (ATP concentration, enzyme construct, detection method).
- Use the **median**, not the mean: robust to one outlier assay.
- → Strongest argument for building SAR from **one paper / one assay series** rather than pooling everything (decision for notebook 03).

### Cleaning funnel (this dataset)
24,925 raw → 16,084 clean measurements → 12,271 wild-type rows → **9,197 wild-type compounds**.
Biggest cuts: non-exact relations (6,441), potential duplicates (2,022), mutant/undefined variants (3,813).

## Pipeline lessons (the data-engineering half)
- **Record what each filter removed.** A funnel table answers "why did this record disappear?" — the question a researcher actually asks.
- **Check your own arithmetic against a reference column.** Our pIC50 matched pChEMBL 100%; the value of the check is that it fails loudly if the formula is wrong (try `8 −` instead of `9 −`).
- **Range checks even when nothing fails.** pIC50 outside 3–12 is a unit or typing error; none here, but the next data load may differ.
- **Standardize once per unique structure**, not per row (10,381 unique SMILES vs 16k rows).
- **Keep both tables:** one row per measurement (with assay + document IDs for provenance) *and* one row per compound. The dashboard needs both.
- **Flag, don't silently drop.** Noisy compounds get a `noisy` column rather than being removed — the chemist decides.

## Related book chapters
Patrick, *An Introduction to Medicinal Chemistry*. Chapter numbers are from the 6th edition — match by title.
- **Ch 7 Enzymes as drug targets** — the core chapter for this notebook. Competitive inhibition, **IC50 vs Ki**, Km. Explains why IC50 is not a constant of the compound.
  - Cheng–Prusoff: IC50 = Ki(1 + [ATP]/Km). More ATP in the assay → higher IC50 → the compound looks weaker. EGFR's ATP Km ≈ 17 µM (ChEMBL); inside cells ATP is 1–5 mM, which is why cell assays give weaker numbers than biochemical ones.
- **Ch 12 Drug discovery: finding a lead** — the bioassay sections: in vitro vs in vivo, HTS, what counts as a "hit", why assays differ.
- **Ch 11 Pharmacokinetics / Ch 14 Optimizing access to the target** — the salts sections: why a salt form is chosen, and why it doesn't change the active molecule. (Mostly for notebook 04.)
- **Ch 3 Enzymes: structure and function** — skim if Ch 7's Km/Ki discussion needs background.

## Decisions & trade-offs
| Decision | Why | Trade-off |
|---|---|---|
| Exact `=` values only | Can't median a bound | Lose ~6,400 inactive compounds; could keep as labels |
| Median pIC50 per compound | Robust to one outlier assay | Hides that the spread exists → keep min/max/std columns |
| Wild type only in the compound table | Mixing variants blurs SAR | Mutant data kept in `activities_clean.parquet` |
| Drop `potential_duplicate = 1` | Same number re-reported in another paper would count twice | May drop genuine independent repeats |
| Pool across assays | More data | Less comparable numbers (the gefitinib spread) |

**How I'd explain this:** "Gefitinib's EGFR pIC50 ranges over five log units across 46 ChEMBL papers. The compound didn't change — the assays did. So when I built the compound table I used the median but kept min/max and a noisy flag, and for SAR I'd work within one assay series rather than pool everything."

## Questions to ask a chemist
- When two assays disagree by 10×, which do you trust, and how does your team record that?
- How does your registration system handle salts, tautomers and stereoisomers?
- Do you show censored values (">10 µM") in SAR tables, or hide them?
- Would you ever pool potency across assays, or always compare within one?

# 03_series

## Key concepts

### Scaffold, series, chemotype
- **Scaffold / core** = the shared skeleton. **Bemis-Murcko scaffold** is the recipe: keep all ring systems + the linkers joining them, discard everything hanging off the outside.
- **Generic scaffold** = same shape with every atom turned to carbon and every bond to single. Groups cores that differ only in which heteroatom sits where.
- **Compound series (congeneric series)** = compounds on one core differing only in substituents (R-groups). This is how chemists work: make the core once, vary R-groups one at a time.
- **Chemotype** = looser word for "compounds of this structural family".

### Why one series, not all 9,197 compounds
- **SAR only means something within a series.** "Adding Cl here gains 1 log unit" is a claim about one core. Comparing unrelated chemotypes tells a chemist nothing actionable.
- An SAR table needs a shared core to have columns at all.
- Size target: **30–150 compounds, 2+ log units of spread.** Too few → no pattern; too many → unreadable table.

### Three ways to define a series
| Method | Trade-off |
|---|---|
| **Exact Murcko scaffold** | Strict; splits a real series whenever a substituent happens to contain a ring |
| **Substructure query** (core SMARTS) | Inclusive, but mixes chemotypes that merely contain the core |
| **MCS** (maximum common substructure) | Data-driven, but needs a candidate set to start from and is slow on thousands of molecules |

### The Murcko failure mode (important, concrete)
The top EGFR cluster is **4-anilinoquinazoline** `c1ccc(Nc2ncnc3ccccc23)cc1` — 567 compounds, 6.4 log units. That's the gefitinib/erlotinib chemotype, the most-studied EGFR series in the literature.

But of the four EGFR drugs, **only erlotinib lands in that cluster**:
- erlotinib's extra groups are *chains* → discarded → scaffold = bare core ✓
- gefitinib's morpholine is a *ring* → kept in the scaffold → different cluster ✗
- same for afatinib (tetrahydrofuran) and lapatinib (furan)

Exact scaffold: 567 compounds. Substructure query on the same core: **2,154**. ~4× more.

**Conclusion:** exact Murcko is too strict, substructure query alone is too loose (2,000+ compounds, dozens of papers, dozens of assays — the pooling problem from 02). The fix: **substructure query, then restrict to one document**, so every potency comes from one assay protocol.

### The chosen series
`CHEMBL1129291` (1996) — 51 anilinoquinazolines, **one assay** (`CHEMBL680017`: inhibition of PLCγ1 peptide phosphorylation by EGFR from A431 cell vesicles), pIC50 **4.92 to 10.60**. 1990s papers are ideal for learning because that era published systematic R-group studies.

MCS over the 51 compounds returned 17 atoms = exactly the assumed anilinoquinazoline core. Good: the assumption and the data agree.

### A real data-quality catch
The most potent compound in the paper (`CHEMBL29197`, pIC50 10.60 ≈ 25 pM) has a median of **7.55 across ~19 later measurements**. Three orders of magnitude.

Neither number is simply "wrong" — the 1996 assay used membrane vesicles and a peptide substrate, and absolute values from that era often don't reproduce on modern platforms. The **ranking within the paper** is still meaningful, which is why keeping the series internally consistent matters. But: don't build an SAR story on one extreme value. Kept `pIC50_all_papers` in the table to make this checkable.

## Pipeline lessons
- **Rank clusters on two axes** (size *and* potency spread). A cluster of 100 equally-potent compounds teaches nothing.
- **Always draw the candidates.** Numbers can't tell you whether a core is chemically sensible.
- Most scaffolds are singletons (median cluster size = 1; only 55 of 3,390 have ≥20 compounds). Normal for a public dataset.
- **Record the series definition as data** (`series_core.json`: core SMILES, MCS SMARTS, source document, assay IDs, selection rule) so notebook 05 and the dashboard decompose against the same definition.

## Related book chapters
Patrick, 6th ed. — match by title.
- **Ch 12 Drug discovery: finding a lead** — lead compounds, how a series starts from a hit.
- **Ch 13 Drug design: optimizing target interactions**, first half — SAR, the role of each functional group in binding, **pharmacophore**. The conceptual core of this notebook and the next.
- **Ch 17 Computers in medicinal chemistry** — database/substructure searching, which is the tooling side of series selection.

## Decisions & trade-offs
| Decision | Why | Trade-off |
|---|---|---|
| Substructure query + one document | Comparable assay numbers | Fewer compounds (51 vs 2,154) |
| Paper's own pIC50, not all-papers median | Internally consistent ranking | Less data per compound |
| 1996 paper | Systematic R-group study, 5.7 log spread, single assay | Old assay; absolute values don't transfer |

**How I'd explain this:** "The biggest EGFR scaffold cluster is 4-anilinoquinazoline, but only erlotinib of the four marketed drugs falls into it — gefitinib's morpholine is a ring, so Murcko keeps it and splits the series. So I used the exact scaffold to *find* the chemotype, a substructure query to *collect* it, and one source document to keep the assay constant."

## Questions to ask a chemist
- How do you define a series in practice: by core, by project, or by who synthesized it?
- Would you accept a series assembled across papers, or insist on one assay?
- Is the Murcko scaffold how your tools group compounds, or do you use something else?

---

# 04_properties

## Key concepts

### The properties and what they proxy for
A drug has to **dissolve**, **cross membranes**, **survive metabolism** and **bind**. These cheap calculations proxy the first three.

| Property | Meaning | Rough oral-drug target |
|---|---|---|
| MW | molecular weight | ≤ 500 |
| **logP** (cLogP) | oil-vs-water preference; higher = greasier | 1–5 |
| TPSA | polar surface area (N, O + their H) | ≤ 140 Å² |
| HBD / HBA | H-bond donors / acceptors | ≤ 5 / ≤ 10 |
| RotB | flexibility | ≤ 10 |
| Aromatic rings | flat greasy rings | ≤ 3–4 |

**logP is the one to understand.** Greasier → crosses membranes better and usually binds pockets tighter, but dissolves worse, hits unintended proteins, and is cleared faster. Most late-stage failures trace back to compounds being too greasy.

### Rule of Five and its limits
Poor oral absorption is likely when **more than one** of these breaks: MW > 500, logP > 5, HBD > 5, HBA > 10.
- A **statistical observation** about orally absorbed drugs, not a law.
- Says nothing about **potency**, nothing about **injected** drugs.
- Kinase inhibitors routinely sit at the edge (lapatinib breaks two and is approved).
- Treat a violation as a prompt to look, not a reason to reject.

### Efficiency metrics — potency per unit of cost
Easy to gain potency by making a molecule bigger and greasier; that's borrowed potency, repaid later in solubility and safety. Efficiency divides potency by the cost.
- **LE (ligand efficiency)** = 1.37 × pIC50 / heavy atoms — binding energy per atom. ≥ 0.3 is healthy.
- **LipE / LLE (lipophilic efficiency)** = pIC50 − logP — potency beyond what greasiness buys. ≥ 5 often quoted.

**Why it matters: the most potent compound is often not the best starting point.** In this series the most potent (`CHEMBL29197`, pIC50 10.60, LE 0.66) differs from the best LE (`CHEMBL328955`, pIC50 9.60 but only 19 heavy atoms, LE 0.69) — a smaller compound giving up 1 log unit of potency while being more efficient, i.e. more room to optimize.

### Is potency just lipophilicity? (the key question)
Correlations with pIC50 in this series: logP **0.26**, MW 0.25, HBD 0.15, heavy atoms 0.12, RotB 0.11, TPSA −0.29. **All weak.**

Good news: potency here comes from **specific interactions**, not bulk greasiness. Rough reading for a set of ~50: above |0.5| is a real trend, below |0.3| is noise. If logP had correlated at 0.7, the "SAR" in notebook 05 would largely be a lipophilicity artifact.

### Structural alerts: the aniline lesson
PAINS + Brenk flagged **aniline on 10 compounds** — but the core of this series *is* an anilinoquinazoline, and the aniline NH is the group that hydrogen-bonds to the kinase hinge. **The filter is flagging the pharmacophore itself.**

Brenk's list was built to clean screening libraries, where anilines are a liability (metabolic activation, toxicity). In an optimized kinase series the same group is the reason the compound works. So: **show the flag with its reason, never filter silently** — otherwise the tool hides the best compounds and chemists stop trusting it.
(Nitro groups, also flagged here on ~9 compounds, are a fairer hit — genuinely disfavoured in modern drugs, and a sign of the paper's 1996 vintage.)

### This series' property profile
51 compounds: MW 236–444 (mean 339), logP 2.96–6.49 (mean 4.00), TPSA 38–110, HBD 0–3, heavy atoms 18–28, QED 0.36–0.80.
**49 of 51 have zero Ro5 violations; 100% pass.** Expected — they're close relatives from one core, and small by modern standards.

## Pipeline lessons
- **Computed ≠ measured.** cLogP is a *prediction*; measured logD can differ by a unit or more. Record which tool computed which property (our RDKit values vs. ChEMBL's ALogP differ slightly for the same molecule).
- **Flag, don't filter.** Ro5 and alerts become columns, not row deletions.
- **Compare the series against the full dataset** to know whether it's typical or unusual.
- Drop RDKit `mol` objects before writing parquet — they aren't serializable.

## Related book chapters
Patrick, 6th ed. — match by title.
- **Ch 11 Pharmacokinetics and related topics** — absorption, distribution, metabolism; why logP and solubility matter. Core chapter.
- **Ch 14 Drug design: optimizing access to the target** — **Lipinski's Rule of Five**, polarity, H-bond counts, solubility vs permeability, salts and prodrugs. The other core chapter.
- **Ch 18 QSAR** — where logP/electronic parameters (Hansch) came from; the historical root of using calculated properties to explain potency. Directly relevant to the "is potency just logP?" question.
- **Ch 12** — the sections on screening artifacts, for context on PAINS-style alerts.

## Decisions & trade-offs
| Decision | Why | Trade-off |
|---|---|---|
| RDKit cLogP | Fast, free, reproducible | It's a prediction; measured logD differs |
| Ro5 as a flag, not a filter | Many kinase drugs break it | Have to explain the column to users |
| Included LE and LipE | Potency alone is misleading | Two more columns chemists may not use |
| Alerts shown with reasons | Filters can hide the pharmacophore | Noisier table |

**How I'd explain this:** "In the series I picked, pIC50 correlates with logP at only 0.26, so the potency isn't just lipophilicity — that's what makes the R-group SAR worth reading. And the Brenk filter flags 'aniline' on ten compounds, but the aniline NH is the hinge-binding group of the whole chemotype. That's why I'd surface alerts with their reason in a dashboard rather than filter on them."

## Questions to ask a chemist
- Which property predictions does your team trust, and which do you measure instead?
- Do you use LE / LipE in practice, and at what stage of a project?
- Which properties belong on a compound page by default?
- How do you want structural alerts surfaced — flag, filter, or score?

# 05_sar_table

## Key concepts

### Core + R-groups = the SAR table
- Cut every molecule in a series into the **core** (shared skeleton, holds it in the binding site) and the
  **R-groups** (variable substituents at numbered positions).
- A compound then becomes a row: `(R1, R2, R3) → pIC50`. **This is the native data structure of medicinal
  chemistry** — each row is a molecule someone spent a week making, and the columns are the design decisions.
- Needs the earlier notebooks to mean anything: one assay (02) so potencies are comparable, one genuine core (03)
  so the columns exist.

### Labeling the core
- `RGroupDecompose` needs attachment points written as labeled dummy atoms: `[*:1]`, `[*:2]`, `[*:3]`.
- Our core: `[*:3]c1cccc(Nc2ncnc3cc([*:2])c([*:1])cc23)c1`
  - **R1 = quinazoline-7**, **R2 = quinazoline-6** (where gefitinib/erlotinib carry alkoxy chains)
  - **R3 = aniline meta** (where gefitinib has Cl, erlotinib an alkyne)
- **Gotcha:** `*` read from **SMILES** is a real dummy atom, not a wildcard. So `HasSubstructMatch(labeled_core)`
  returns **0/51** while the unlabeled core returns 51/51. `*` is only a wildcard in **SMARTS**. Use the plain core
  for containment checks; hand the labeled core to `RGroupDecompose`, which knows what labeled dummies mean.

### The one option that matters: `onlyMatchAtRGroups`
| Mode | Result on our series | Cost |
|---|---|---|
| `False` (default, permissive) | **9 R columns, 0 unmatched** | 6 junk columns where one stray compound had a substituent |
| `True` (strict) | **3 R columns, 8 unmatched** | loses 16% of the series — real compounds from the same paper |

Same molecules, same core, two very different tables. **We chose permissive + prune afterwards**, because the junk
columns tell you *what you failed to anticipate*, whereas strict mode silently deletes the compounds that would
have told you. Deleting rows to make a table tidy is how you end up reporting SAR for a subset you didn't choose.

### Pruning: the rule I got wrong first, and the fix
**Naive rule (wrong):** keep a position with **more than 2 distinct values** → keeps only R1, R2, R3.
It confuses *how often a position varies* with *how much the variation matters*, and it cost me real results.

**Two-stage rule (right):**
1. **Broad positions** — >2 distinct values. These become grid axes. → R1, R2, R3
2. **Informative minor positions** — group compounds by the broad positions, take each group's median, and keep a
   minor position if its compounds deviate **≥1 log unit** from their look-alikes. → R4, R5, R6, R8, R9

Keeps 8 of 9 positions instead of 3. Only R7 is dropped (deviation 0.64).

**What stage 2 rescued:**

| Position | What it is | n | Effect |
|---|---|---|---|
| **R6** | methyl **on the aniline NH** | 1 | **−3.8 log** |
| R5 | amino at quinazoline-2 | 1 | −4.3 log |
| R8 / R9 | extra halogen on the aniline | 1 / 2 | up to −3.7 |
| R4 | extra methoxy at quinazoline-5 | 2 | −1.1 |

**R6 is the best chemistry in the dataset.** Methylating the aniline NH — one carbon, nothing else changed — costs
3.8 log units (6,000-fold). That NH is the hinge-binding H-bond donor from notebook 04, the one Brenk flags as a
liability. Remove its hydrogen, lose the H-bond, lose the potency. **Direct experimental confirmation of the
pharmacophore**, and the naive rule deletes it for appearing once.

**General lesson (not a chemistry one):** a filter tuned for tidiness throws away your most informative data
points, because the most informative point is by definition unusual. Tune filters on whether signal survives.

**Quantified with Free-Wilson** (additive model, in-sample):
```
broad only (R1-R3)     27 params   R2 = 0.687   RMSE = 0.74 log units
all kept positions     32 params   R2 = 0.877   RMSE = 0.46 log units
```
Five extra columns, nearly all single compounds, and unexplained variance **more than halves**. Not noise.

- Look-alike rows: **8 with the naive rule → 1 with the two-stage rule.** Those 8 were never duplicates.
- Separate **grid axes** (broad) from **flag columns** (minor) so the table stays readable without hiding data.

### Reading substituent SMILES (attachment is where the `[*]` was)
`H` = nothing · `CO` = **methoxy −OCH₃** (attaches through the O) · `CCO`/`CCCO`/`CCCCO` = ethoxy/propoxy/butoxy ·
`O` = −OH · `N` = **amino −NH₂** · `CN` = NHMe · `CN(C)` = NMe₂ · `O=[N+]([O-])` = **nitro −NO₂** ·
`CC(=O)N` = acetamido · `FC(F)(F)` = −CF₃ · `F Cl Br I` = halogens

### The actual SAR found (real results, from 51 compounds / one assay)

**1. R3 (aniline) wants a halogen.** Cl 8.40 > I 8.26 > CF₃ 8.11 > Br 7.82 > F 7.40 > **H 6.77**.
Nothing → halogen is worth **~1.5 log units = 30× potency** from a single atom. This is the SAR that produced
**gefitinib** (3-chloro-4-fluoroaniline) and **erlotinib** (3-ethynylaniline) — rediscovered from public data.

**2. Nitro is catastrophic; electronics matter more than size here.** At R2: NO₂ **5.62** (worst of any group)
vs NH₂ **8.42** and OMe **8.33** (best). Same position, similar size, opposite electronics — nitro is strongly
**electron-withdrawing**, amino/methoxy are electron-**donating**. Three log units apart. The pocket cares about
the electron density of that ring; this is an *electronic* SAR, the kind Hansch's QSAR was invented to quantify.

**3. A size limit.** OMe 8.5 → OPr 9.8 → OBu 7.0 at the same pair of positions. Longer helps, then abruptly stops:
the chain has run out of pocket. *Caveat: OPr and OBu are one compound each — a hypothesis, not a result.*

**4. One compound breaks the data model.** A **methylenedioxy bridge** fused across positions 6 and 7 = one
substituent occupying two attachment points, which shows up as a leftover `[*:2]` in the R1 column. R-group
decomposition assumes substituents are independent; fused rings violate that. No clean fix — drop it, give it its
own table, or display it and let the chemist see why it looks odd. **Flag it, don't hide it** (same conclusion as
the aniline alert in 04).

### The SAR grid and its holes
- Pivot R2 × R3 = 13 × 6 = 78 cells, only **29 filled (37%)**, and the holes form an **L**:
  three R2 rows (OMe, NH₂, NO₂) filled across every R3; every other R2 row has data only at R3 = Br.
- That is a **synthetic strategy visible in the data**: fix R3 = Br, walk R2 through everything; then take the best
  three R2 groups and walk R3. One position at a time, because each compound is weeks of work.
- Nobody ever makes the full matrix — 13 × 6 would be 78 molecules and the paper has 51.
- **The empty cells are the useful output.** A hole between two good cells is literally a suggestion of what to make
  next. That is the "so what" of an SAR dashboard.

### Matched molecular pairs and activity cliffs
- **MMP** = two compounds identical except at one position → the potency difference is attributable to that single
  change. The cleanest causal statement cheminformatics can make without a crystal structure.
- **Activity cliff** = an MMP with > 1 log unit difference.
- In this series: **112 single-point pairs, 57 (51%) are cliffs.** A single substituent swap moves potency >10-fold
  about half the time.
- Cliffs matter twice over: they're where the real SAR information is, **and** they're what break ML models, which
  assume similar molecules have similar activity.
- Cliff counts by position: R3 23, R2 17, R1 10, then the minor positions.
- **"Identical except one position" is only true if the table has every position.** This is why the pruning rule
  matters more than readability.

### ⚠️ Pruning columns *fabricates* matched pairs
With three columns the counts look better — 169 pairs, 93 cliffs — and some of them are **fiction**. The apparent
champion was `CHEMBL29197` (10.60) vs `CHEMBL96627` (5.86), billed as "OMe → H at R2, **4.74 log units**":

```
CHEMBL29197   COc1cc2ncnc(Nc3cccc(Br)c3)c2cc1OC    R2=OMe  R4=H
CHEMBL96627   COc1ccc2ncnc(Nc3cccc(Br)c3)c2c1OC    R2=H    R4=OMe
```

They differ at **R2 and R4**. The methoxy was never deleted — it **moved** from quinazoline-6 to quinazoline-5.
The real finding ("this methoxy is highly position-sensitive") is more interesting than the fake one, but the fake
one is what a three-column table reports, with total confidence and no warning.

### ⚠️ And check provenance on whatever tops the list
Several of the biggest real cliffs still involve `CHEMBL29197` — **10.60 in this paper vs 7.55 median across ~19
later measurements**. If the lower number is right, every cliff anchored on it shrinks by ~3 log units.

The provenance kept in 02 and the cross-check in 03 are what let me notice the headline result leans on one
suspect measurement. Without them I'd have written "a methoxy at the 6-position is worth 50,000-fold" on a slide —
wrong **twice over**, once from the pruning and once from the measurement.
**Rule: never let a single measurement be the whole story** — show `n_measurements` and `pIC50_all_papers` next to
any potency a claim rests on.

### Marginal means are confounded by synthesis order
The per-position means are **marginal**: each substituent is averaged over whatever company it happens to keep, and
the company is not random. Br at R3 was made with everything including the bad R2 groups; Cl was only ever made
alongside the three R2 groups already known to be good.

Stratified (holding R2 fixed), Cl still beats Br — by 1.2 log within R2=OMe and 2.3 within R2=NH₂. The marginal
mean actually *understated* it. But that only became knowable by checking. **Habit: stratify before believing a
marginal mean.**

### ⚠️ Never average over molecules (the pivot-table mistake)
My first grid was `pivot_table(index="R2", columns="R3", aggfunc="mean")`. **That is wrong**, and not subtly:
`mean` treats compounds sharing a cell as *replicates*. They are not replicates — they are distinct molecules
someone synthesised separately, differing at a position the grid doesn't show.

How much it pools:

| groupby | groups | compounds pooled | worst within-group spread |
|---|---|---|---|
| `R2, R3` (the 2-key pivot) | 29 | **30 of 51** | **4.27 log** |
| `R1, R2, R3` | 43 | 11 | **still 4.27 log** |
| all 8 kept positions | 50 | 2 | **0.64 log** |

1. The 2-key pivot pools **30 of 51** compounds; its worst cell averages molecules ~20,000-fold apart. That cell's
   number describes no compound that exists.
2. **Adding R1 does not fix it** — the worst spread is unchanged, because it lives in the *minor* positions. "Just
   add the missing dimension" is the intuitive fix and it fails.
3. With every position as a key there is **nothing left to aggregate**: 50 groups for 51 compounds.

> **Average over measurements, never over molecules.**

The only legitimate averaging in this project was notebook 02's median across repeated *measurements of the same
structure* — there the things averaged genuinely were replicates. Once you are in SAR-land every row is one
molecule, and aggregation is a category error dressed up as a visualization choice.

Neat property: the one remaining pooled pair spans 0.64 log — exactly the R7 deviation that fell below the 1.0
pruning threshold. **The pruning threshold bounds the worst error aggregation can introduce.**

### What to draw instead
- **Strip plot, one mark per compound** — the honest default. A cell with six molecules looks like six molecules.
- **Heatmap of the *best* compound per cell** (`aggfunc="max"`), annotated with `n`. The best compound in a cell is
  a real molecule with a real measurement; an average is not. "The best analogue with OMe here and Cl there scores
  9.5" is a true sentence.
- **Facet on the third position** — condition rather than collapse. Cells get sparser; that is the honest cost.
  (Conditioning on R1=OMe takes the grid from 37% filled to 67% — the sparsity was partly the other dimension.)
- Whatever the cell shows, **print its `n` and its spread**. Mean within-cell spread here is 1.98 log units.

**Before concluding your features interact, check that your features are complete.** Unexplained variance from a
missing variable looks exactly like an interaction between the variables you do have.

## Pipeline lessons
- **Prune, don't delete.** Drop near-constant *columns*, never the compounds — and record what was dropped
  (`dropped_columns` in `rgroup_core.json`) so the UI can disclose it.
- **Always print counts next to means.** Several substituents appear once; assay noise is ±0.3 log units.
- **Save the definition, not just the data.** `rgroup_core.json` carries the labeled core, which columns are
  R-groups, the position names and the substituent→name map, so the dashboard labels its own UI instead of guessing.
- **Expect sparsity.** A UI that assumes a dense matrix will look broken on real SAR.
- `aggfunc="mean"` silently averages multi-compound cells — show `count` too, or a cell backed by one compound
  looks like a cell backed by six.

## Related book chapters
Patrick, 6th ed. — match by title.
- **Ch 13 Drug design: optimizing target interactions** — *the* chapter for this notebook. SAR, what each
  functional group does in binding, H-bond donors/acceptors, the role of halogens, pharmacophore. Read the whole
  thing now; 03 only needed the first half.
- **Ch 18 QSAR** — Hansch analysis, the σ (electronic) and π (lipophilic) substituent constants. This is the formal
  version of finding "nitro bad, amino good at R2". Explains *why* electron-withdrawing vs donating is a real axis.
- **Ch 12 Drug discovery: finding a lead** — the lead-optimization sections: analogue synthesis, varying one group
  at a time, why the SAR grid is L-shaped.
- **Ch 17 Computers in medicinal chemistry** — the SAR/QSAR tooling side.
- **Ch 8 (receptors) / Ch 10 (kinases, if present)** — optional, for why the hinge NH and the back pocket matter.

## Decisions & trade-offs
| Decision | Why | Trade-off |
|---|---|---|
| Hand-labeled 3 positions after reading raw SMILES | Positions match the chemistry (and the marketed drugs) | Manual; needs redoing per series |
| Permissive decomposition + prune | Keeps all 51 compounds | Wider table (8 of 9 positions) |
| Pruned on **signal**, not tidiness | Naive rule deleted the N-methyl compound and faked a 4.74-log pair | Needs a threshold to justify (1 log unit) |
| Grid axes vs flag columns | Readable grid without hiding data | Two kinds of column to explain |
| Means reported with counts | Several groups appear once | Busier output |
| Kept `n_measurements`, `pIC50_all_papers` | Lets the dashboard mark single-measurement potencies | Two more columns |
| ~~`aggfunc="mean"` in the grid~~ → **`max`, count, spread, or no aggregation** | A cell's compounds are different molecules, not replicates | One number per cell is sometimes still wanted; `max` gives it without lying |

**How I'd explain this:** "In that series, 57 of 112 matched molecular pairs are activity cliffs — a single substituent
swap moves potency more than 10-fold over half the time. And the biggest cliff turned out to rest on one 1996
measurement that disagrees with nineteen later ones by three log units, which is why I carried `n_measurements` and
the all-papers median all the way through to the dashboard. Reporting the cliff without that provenance would have
been a 50,000-fold claim built on a single data point."

**The pruning bug, and what it taught me:** "My first pruning
rule kept R-group positions that varied across many compounds and dropped the rest. It looked sensible and it was
wrong twice. It deleted the single most informative compound in the series — methylating the aniline NH costs 3.8
log units, which is direct evidence that NH is the hinge-binding donor — and because 'differs at exactly one
position' is only true if the table has every position, it also fabricated a 4.7-log activity cliff between two
compounds that actually differ at two positions. The fix was to prune on signal instead of tidiness: keep a
position if its compounds sit more than a log unit from their look-alikes. Fitting an additive model confirmed it,
R² went from 0.69 to 0.88. The general version is that a filter tuned for tidy output throws away your most
informative data, because the informative point is by definition the unusual one."

**The R-group result, stated plainly:** "Going from H to a halogen at the aniline meta position is worth
about 1.5 log units — and that's the position where gefitinib has a chlorine and erlotinib an alkyne. You can
recover a real piece of two marketed drugs' SAR from ChEMBL with 50 compounds and an R-group decomposition."

## Questions to ask a chemist
- Do you want all compounds with extra columns, or clean columns with compounds missing? (the
  `onlyMatchAtRGroups` trade-off)
- Which position should be rows and which columns in the default grid view?
- Should empty grid cells be left blank, or highlighted as "not yet made"?
- Is 1 log unit the right cliff threshold for your projects?
- How do you handle a substituent fused across two attachment points?

---

# 06_dashboard (app.py)

## Key concepts

### What the dashboard is for
Not "show the data" — **answer a chemist's next question in one click**. The four tabs each answer one:
1. **Structures** — "what do these look like?" (nothing replaces seeing the molecules)
2. **SAR table** — "what does changing this group do?" + the grid + activity cliffs
3. **Property plots** — "is this potency real, or just lipophilicity?"
4. **Compound detail** — "should I trust this number, and what's near it?"

### Design decisions worth defending
- **The app never calls ChEMBL.** It reads only the parquet files from notebooks 02–05. A dashboard that depends on
  a live API is a dashboard that's broken when the API is (we hit ChEMBL 500s in notebook 01).
- **`@st.cache_data`** on loading and on fingerprint generation — Streamlit reruns the whole script on every
  widget change, so uncached work means recomputing 51 fingerprints per click.
- **Flag, never filter.** Structural alerts are shown with their reason; Ro5 is a *column plus an optional*
  toggle, not a hard filter. The chemist decides.
- **Data quality is a first-class UI element**, not a footnote: ⚠ on single-measurement compounds in the grid, a
  delta vs the all-papers median on the detail page, an explicit warning box when the two disagree by >1 log unit,
  and a sidebar toggle to hide single measurements entirely.
- **A provenance expander in the sidebar** — ChEMBL release, target, source document, the exact labeled core, the
  decomposition settings, and *which positions are hidden*. If a user can't tell where a number came from, they
  won't use the tool twice.
- **Condition, don't only marginalize.** The SAR grid has a "Third position" selector: average over it (the default,
  with a caption saying so) or pick a value and see the grid for that slice only. Every cell caption reports how
  many cells rest on a single compound and how wide the widest cell is, so averaging is never silent.
- **An expander explaining why the grid offers 3 axes but the table has 8 columns**, listing the minor-position
  compounds. The honest answer to "why is this column almost all H?" is in the UI, not in my head.
- **Empty state handled**: filters that match nothing give an explanatory message, not a stack trace.

### Streamlit mechanics learned
- Script reruns top-to-bottom on every interaction; state lives in widgets, not variables.
- `st.column_config` gives typed columns — `NumberColumn(format=...)`, `ProgressColumn` for the Tanimoto bars, and
  `help=` tooltips, which is where the "what is LE?" explanation belongs.
- `use_container_width` is deprecated → use `width="stretch"`.
- RDKit images go in via `Draw.MolsToGridImage(..., returnPNG=True)` → `st.image`.
- **Testable without a browser:** `streamlit.testing.v1.AppTest` runs the script and reports exceptions, so the
  app can be smoke-tested like any other code.

## Pipeline lessons
- **The dashboard is the easy part if the pipeline is honest.** Every interesting thing on the page
  (the cliff table, the ⚠ flags, the sparsity caption, the alert explanations) exists because a decision was
  recorded in notebooks 02–05 rather than applied silently.
- **Ship the caveats in the UI.** Every trade-off from the notebooks became a tooltip, a caption or a warning box.
- Notebook → `parquet` + `json` → app is a clean seam: the app has no chemistry logic beyond drawing and
  fingerprints.

## Related book chapters
No new chemistry here — this is the engineering half. If anything, re-skim **Ch 13** and **Ch 14** while clicking
through the app and check that the numbers in each tab make chemical sense to you.

## Decisions & trade-offs
| Decision | Why | Trade-off |
|---|---|---|
| Read parquet only, never the API | Reproducible, fast, can't break | Data is as fresh as the last notebook run |
| Ro5 / alerts as flags + optional toggles | Many kinase drugs break Ro5; alerts flag the pharmacophore | More UI to explain |
| `Draw.MolsToGridImage` instead of mols2grid | One fewer dependency, works with `st.image` | No in-grid selection or checkboxes |
| Paged structure grid | 51 molecules render fine; thousands wouldn't | Extra widget |
| Pre-computed MMPs in notebook 05 | 112 pairs is instant; a large series wouldn't be | Must rerun 05 to refresh |

**How I'd explain this:** "The dashboard reads only parquet files — it never calls ChEMBL, because an API outage
shouldn't take the tool down, and I hit ChEMBL 500s while building the fetch step. Everything the chemist needs to
distrust a number is on the page: measurement count, the median across all papers, a warning when they disagree,
and a provenance panel with the exact core and decomposition settings. The alerts are shown with their reason
rather than filtered, because in this series the filter flags the aniline NH that binds the hinge."

## Questions to ask a chemist
- Which tab would you actually open first? (That one should be the default.)
- What would make you stop trusting this tool?
- Do you want to export a filtered set, and in what format?
- Should the app propose the next compound to make, or is suggesting that overstepping?

---

# Appendix: RDKit API reference (everything used in this project)

Every class and function below appears somewhere in `rdkit_basics/R1`–`R4`, notebooks `01`–`05` or `app.py`.
Grouped by what it's *for*, not by which module it lives in. "Mol" means `rdkit.Chem.rdchem.Mol`.

RDKit's import layout is historical and inconsistent: some things live in `rdkit.Chem` (the grab-bag),
some in named submodules (`Descriptors`, `Crippen`, `Lipinski`), and the newer, faster C++ wrappers are in
`rd*`-prefixed modules (`rdMolDescriptors`, `rdFMCS`, `rdFingerprintGenerator`, `rdRGroupDecomposition`).
There's no rule — look it up.

## 1. Reading and writing molecules

A Mol is RDKit's in-memory molecular graph: atoms, bonds, charges, aromaticity flags. It is *not* a string,
and it's not picklable into parquet — which is why every notebook stores SMILES and rebuilds Mols on load.

| Call | Input → Output | Purpose |
|---|---|---|
| `Chem.MolFromSmiles(smi)` | `str` → `Mol` or **`None`** | Parse SMILES. **Returns `None` on failure, doesn't raise** — always check. Sanitizes (perceives aromaticity, valences). |
| `Chem.MolFromSmarts(sma)` | `str` → `Mol` (query mol) or `None` | Parse a SMARTS *pattern*. The result is a query, only usable for matching — not a real molecule. |
| `Chem.MolToSmiles(mol)` | `Mol` → `str` | Canonical SMILES. Two identical molecules always give the same string → safe as a dedup/merge key (notebook 02). |
| `Chem.MolToInchiKey(mol)` | `Mol` → `str` | 27-char hash of the structure. The cross-database identifier; use it when talking to non-RDKit systems. |
| `Chem.MolToMolBlock(mol)` | `Mol` → `str` | MDL molfile text (atom/bond table with coordinates). What SD files are made of. |
| `Chem.AddHs(mol)` | `Mol` → `Mol` (new) | Make implicit hydrogens explicit. Needed for 3-D work; inflates atom counts otherwise. |
| `Chem.GetMolFrags(mol, asMols=True)` | `Mol` → `tuple[Mol, ...]` | Split disconnected components. With `asMols=False` you get tuples of atom indices instead. Used to see salts. |
| `RDLogger.DisableLog("rdApp.*")` | `str` → `None` | Silence RDKit's C++ warning stream. Used before bulk parsing so 10k rows don't print 10k warnings. |

**Gotcha learned the hard way:** `*` in a SMILES string is a *real dummy atom*; `*` in SMARTS is a wildcard.
So `mol.HasSubstructMatch(Chem.MolFromSmiles("[*:1]c1ccc..."))` matched 0 of 51 compounds — the labelled core
has to be built for decomposition, and substructure *containment* checks need the unlabelled core (notebook 05).

## 2. Standardization (notebook 02)

These are classes, not functions — you instantiate once and reuse. Each returns a **new** Mol; none mutates in place.

| Call | Input → Output | Purpose |
|---|---|---|
| `rdMolStandardize.Cleanup(mol)` | `Mol` → `Mol` | Normalize funny-drawn groups (nitro, azide), re-sanitize, remove Hs, disconnect metals. The sensible first step. |
| `rdMolStandardize.LargestFragmentChooser()` | — → chooser object | Then `chooser.choose(mol)` → `Mol`. Keeps the biggest fragment = **strips the salt counter-ion**. |
| `rdMolStandardize.Uncharger()` | — → uncharger object | Then `uncharger.uncharge(mol)` → `Mol`. Neutralizes charges where chemically reasonable, so the HCl salt and the free base become one compound. |

## 3. Substructure matching (notebooks 03, 05; R2, R4)

Methods **on the Mol object**, taking a query Mol (usually from SMARTS).

| Call | Input → Output | Purpose |
|---|---|---|
| `mol.HasSubstructMatch(query)` | `Mol` → `bool` | "Does this molecule contain that pattern?" The core filter for series membership and alert flagging. |
| `mol.GetSubstructMatch(query)` | `Mol` → `tuple[int, ...]` | Atom indices of the **first** match; empty tuple if none. Index *i* of the tuple = query atom *i*. |
| `mol.GetSubstructMatches(query)` | `Mol` → `tuple[tuple[int, ...], ...]` | **All** matches. Symmetric patterns return several — count them, don't assume one. |

This is subgraph isomorphism — NP-complete in general, which is why it's orders of magnitude slower than a
regex over SMILES text, and why big databases pre-compute fingerprint screens first.

## 4. Scaffolds and maximum common substructure (notebook 03; R2)

| Call | Input → Output | Purpose |
|---|---|---|
| `MurckoScaffold.GetScaffoldForMol(mol)` | `Mol` → `Mol` | Bemis-Murcko scaffold: strip side chains, keep ring systems + the linkers between them. Grouping key for "same chemotype". |
| `MurckoScaffold.MakeScaffoldGeneric(scaffold)` | `Mol` → `Mol` | Flatten every atom to carbon and every bond to single. A *looser* grouping — merges quinazoline with quinoline. |
| `rdFMCS.FindMCS(mols, timeout=60, completeRingsOnly=True)` | `list[Mol]` → `MCSResult` | Largest substructure common to **all** the molecules. Exponential, hence `timeout`. |

`MCSResult` attributes: `.smartsString` (`str`), `.numAtoms` / `.numBonds` (`int`), `.queryMol` (`Mol`, ready
to match with), `.canceled` (`bool` — **check it**; a timeout returns a partial answer, not an error).

**Why `.smartsString` prints as `[#6]1:&@[#6]...`:** `completeRingsOnly=True` implies `ringMatchesRingOnly=True`,
so every bond is annotated with whether it's in a ring (`:&@` = aromatic AND ring, `-&!@` = single AND not-ring).
It's a precise query, not a human-readable one. Render it with `Chem.MolFromSmarts(mcs.smartsString)`.

## 5. R-group decomposition (notebook 05; R4)

| Call | Input → Output | Purpose |
|---|---|---|
| `rgd.RGroupDecompositionParameters()` | — → params object | Settings. The one that matters: `params.onlyMatchAtRGroups = True/False`. |
| `rgd.RGroupDecompose(cores, mols, asSmiles=True, asRows=False)` | `list[Mol]`, `list[Mol]` → `(dict[str, list[str]], list[int])` | Split each molecule into core + substituents at the labelled attachment points. |

- **Cores** carry labelled dummies: `[*:1]`, `[*:2]`, `[*:3]`, built with `Chem.MolFromSmiles`.
- Returns a **2-tuple**: the decomposition, plus a list of **indices of molecules that didn't match**. Positional
  indices into the input list — not DataFrame labels. Always report that second element.
- `asRows=False` → `{"Core": [...], "R1": [...], ...}`, i.e. column-oriented, straight into a DataFrame.
  `asRows=True` → one dict per molecule.
- `asSmiles=True` → substituents as SMILES strings (`"CO"`, `"[H]"`); `False` → Mols.
- `onlyMatchAtRGroups=True` is strict: a molecule with substitution anywhere you didn't label is **rejected**
  (3 columns / 8 unmatched here). `False` is permissive: RDKit *invents* extra columns R4…R9 for the
  substitutions you forgot (9 columns / 0 unmatched). This project takes permissive, then prunes on signal.
- `"[H]"` is how an unsubstituted position is reported — not an empty string, not `None`.

- `Chem.ReplaceCore(mol, core)` — `Mol`, `Mol` → `Mol`. The low-level cousin: deletes the core and returns just
  the side chains as one disconnected Mol, with dummy atoms marking where each attached. Combine with
  `Chem.GetMolFrags(..., asMols=True)` to list them individually (R2). No labels, no table — use
  `RGroupDecompose` when you want aligned columns.

## 6. Descriptors and drug-likeness (notebook 04; R4)

All take one `Mol` and return a plain Python number. All are *calculated from the graph* — no experiment involved,
so logP here is a prediction, not a measurement.

| Call | Output | Purpose |
|---|---|---|
| `Descriptors.MolWt(mol)` | `float` | Average molecular weight, Da. |
| `Crippen.MolLogP(mol)` | `float` | Predicted octanol/water logP (Wildman-Crippen atom contributions). Lipophilicity. |
| `rdMolDescriptors.CalcTPSA(mol)` | `float` | Topological polar surface area, Å². Proxy for permeability; > ~140 rarely gets into cells. |
| `rdMolDescriptors.CalcNumAromaticRings(mol)` | `int` | Aromatic ring count. High counts correlate with poor solubility. |
| `Lipinski.NumHDonors(mol)` | `int` | H-bond donors (Ro5 limit 5). |
| `Lipinski.NumHAcceptors(mol)` | `int` | H-bond acceptors (Ro5 limit 10). |
| `Lipinski.NumRotatableBonds(mol)` | `int` | Flexibility. Veber's rules, not Lipinski's (limit 10). |
| `mol.GetNumHeavyAtoms()` | `int` | Non-hydrogen atom count. The denominator of ligand efficiency. |
| `mol.GetNumAtoms()` | `int` | Atoms in the graph (no implicit Hs unless you called `AddHs`). |
| `QED.qed(mol)` | `float` 0–1 | Quantitative Estimate of Drug-likeness: 8 descriptors each mapped through a desirability curve, combined as a weighted geometric mean. One number instead of a pass/fail. |
| `Descriptors.CalcMolDescriptors(mol)` | `dict[str, float]` | **All ~210 descriptors at once.** Handy for exploring, and the standard starting feature set for a QSAR model. |

## 7. Structural alerts (notebook 04; R4)

| Call | Input → Output | Purpose |
|---|---|---|
| `FilterCatalogParams()` | — → params | Container for which alert sets to load. |
| `params.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)` | enum → `bool` | Add a published alert set. Also `BRENK`, `NIH`, `ZINC`, `CHEMBL`. |
| `FilterCatalog(params)` | params → catalog | The compiled matcher. Build once, reuse. |
| `catalog.GetMatches(mol)` | `Mol` → `tuple[FilterCatalogEntry, ...]` | Which alerts fired, so you can show the reason. Empty tuple = clean. (`catalog.HasMatch(mol)` → `bool` exists too; this project never uses it, on purpose — see below.) |
| `entry.GetDescription()` | — → `str` | Human-readable rule name, e.g. `"aniline"`. |

Always surface `GetDescription()`, never just the boolean — in this series the alert fires on the aniline NH
that makes the hinge hydrogen bond. A silent filter would have deleted the pharmacophore.

## 8. Fingerprints and similarity (R3; `app.py`)

The modern API is **generator-based**: build a generator once with its settings, then call it per molecule.
(The old `AllChem.GetMorganFingerprintAsBitVect` still works but is deprecated.)

| Call | Input → Output | Purpose |
|---|---|---|
| `rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)` | — → generator | Morgan / ECFP. `radius=2` = ECFP4 (diameter 4). The default choice for similarity. |
| `rdFingerprintGenerator.GetRDKitFPGenerator(fpSize=2048)` | — → generator | Path-based (linear fragments) rather than circular neighbourhoods. |
| `rdFingerprintGenerator.GetAtomPairGenerator(fpSize=2048)` | — → generator | Atom pairs + topological distance. Better for very small molecules. |
| `gen.GetFingerprint(mol)` | `Mol` → `ExplicitBitVect` | The fingerprint: a fixed-length bit vector. |
| `MACCSkeys.GenMACCSKeys(mol)` | `Mol` → `ExplicitBitVect` (167 bits) | 166 hand-written yes/no questions. Legacy, coarse, scores run much higher than Morgan. |
| `DataStructs.TanimotoSimilarity(fp1, fp2)` | 2 fps → `float` 0–1 | Shared bits ÷ bits in either. |
| `DataStructs.BulkTanimotoSimilarity(fp, fp_list)` | fp, `list` → `list[float]` | One against many, in C++. **Use this for nearest-neighbour lookups**, not a Python loop. |
| `fp.GetNumOnBits()` | — → `int` | How many bits are set. |
| `fp.GetOnBits()` | — → iterable of `int` | Which bits. |
| `rdFingerprintGenerator.AdditionalOutput()` | — → `ao` | Call `ao.AllocateBitInfoMap()`, pass `additionalOutput=ao` to `GetFingerprint`, then `ao.GetBitInfoMap()` → `dict[bit, ((atom_idx, radius), ...)]` — i.e. **which substructure set each bit**. This is what makes a fingerprint interpretable. |
| `MaxMinPicker().LazyBitVectorPick(fps, pool_size, pick_size, seed=42)` | → `IntVector` of indices | Pick a maximally *diverse* subset. For choosing representatives, or a diverse screening plate. |

Scores from different fingerprints are not comparable — always state which one you used.

## 9. Drawing

| Call | Input → Output | Purpose |
|---|---|---|
| `Draw.MolsToGridImage(mols, molsPerRow=4, subImgSize=(250,200), legends=[...])` | `list[Mol]` → PIL image / IPython PNG | The workhorse grid. In Jupyter it renders inline; pass `returnPNG=True` for raw bytes. |
| `Draw.MolToImage(mol, size=(420,360))` | `Mol` → `PIL.Image` | One molecule. Used by `st.image` in the compound-detail tab. |
| `Draw.MolDraw2DCairo(w, h)` | ints → drawer | Low-level canvas when you need control. `drawer.GetDrawingText()` → PNG `bytes`. |
| `Draw.DrawMorganBits([(mol, bit, bit_info), ...], molsPerRow=4, legends=[...])` | list of tuples → image | Draws the actual substructure behind each fingerprint bit. The bridge from "bit 1234" to chemistry. |
| `SimilarityMaps.GetSimilarityMapForFingerprint(refMol, probeMol, fpFunc, draw2d)` | 2 `Mol`s, fn, drawer → `(_, float)` | Colours the probe molecule green/red by each atom's contribution to similarity with the reference. `fpFunc` is e.g. `SimilarityMaps.GetMorganFingerprint`. |
| `IPythonConsole.molSize = (350, 300)` | tuple | Global default size for inline rendering. |
| `IPythonConsole.drawOptions.addAtomIndices = True` | `bool` | Print atom indices on the picture — essential when reading `GetSubstructMatch` output. |
| `PandasTools.AddMoleculeColumnToFrame(df, smilesCol="smiles", molCol="mol")` | DataFrame → `None` (**mutates**) | Adds a Mol column that renders as a picture in HTML. Nice in Jupyter; the Mol column **cannot be written to parquet**, so drop it before saving. |

`legends` must be `list[str]` and the same length as `mols` — a mismatch fails silently or misaligns labels.

## 10. The object model (R1)

Worth knowing because everything above is built on it, and sooner or later you'll write a loop.

| Call | Output | Purpose |
|---|---|---|
| `mol.GetAtoms()` | iterable of `Atom` | Iterate atoms. |
| `mol.GetBonds()` | iterable of `Bond` | Iterate bonds. |
| `atom.GetSymbol()` | `str` | `"C"`, `"N"`, … |
| `atom.GetIdx()` | `int` | Position in the molecule; the index returned by substructure matches. |
| `atom.GetDegree()` | `int` | Number of explicit connections. |
| `atom.GetTotalNumHs()` | `int` | Hydrogens, implicit + explicit. |
| `atom.GetFormalCharge()` | `int` | Assigned charge. |
| `atom.GetIsAromatic()` | `bool` | Aromaticity flag, set during sanitization. |
| `bond.GetBondType()` | `BondType` enum | `SINGLE`, `DOUBLE`, `AROMATIC`; wrap in `str()` to print. |
| `mol.GetRingInfo()` | `RingInfo` | Then `.NumRings()` → `int`, `.AtomRings()` → tuple of index tuples. |

## Four things to remember about the API as a whole

1. **`MolFromSmiles` returns `None` on failure.** Nothing raises. Every pipeline needs an explicit null check,
   and the count of nulls is a data-quality metric worth reporting.
2. **Mols aren't serializable to parquet.** Store SMILES; rebuild Mols on load. Every notebook boundary in this
   project does exactly that, which is also why each notebook can be rerun independently.
3. **SMILES vs SMARTS is a real distinction**, not a naming convention. `*` means opposite things in the two.
4. **Most functions return new objects**, they don't mutate — except `PandasTools.AddMoleculeColumnToFrame`
   and the `IPythonConsole` globals, which mutate.

**How I'd explain this:** "The API has two layers: a Pythonic grab-bag in `rdkit.Chem` and the `rd*` C++ wrappers
underneath. For anything that runs over a whole dataset I reach for the C++ one — `BulkTanimotoSimilarity`
instead of a Python loop, a fingerprint generator built once instead of per molecule. And I check the second
return value of `RGroupDecompose`, because the molecules that *didn't* match the core are usually the
interesting ones."
