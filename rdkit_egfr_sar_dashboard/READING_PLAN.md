# Reading Plan: *An Introduction to Medicinal Chemistry* (Patrick) alongside Project 1

**Reader:** strong cell biology, weaker chemistry. So the plan skips most biology chapters and spends the time on the chemistry that drives SAR and drug-likeness.

**Chapter numbers** below follow the 6th edition and may shift by one or two in other editions. Match chapters by **title**.

**Rule:** read *just before* the matching notebook, not all up front. Skim headings first, then read the sections listed. Go for the ideas, not the reaction details.

---

## 0. Chemistry literacy (before or alongside notebook 01; ~2 evenings)
You need these to read structures in the notebooks and on the dashboard:
- **Skeletal structures:** carbons at line ends and corners, hydrogens on carbon not drawn
- **Functional groups:** amine, amide, alcohol, ether, carbonyl, carboxylic acid, ester, halogens (F, Cl, Br), aromatic rings, heteroaromatic rings (pyridine, pyrimidine, quinazoline)
- **Ionization:** acids and bases, pKa, why amines are often protonated (charged) at pH 7.4
- **Intermolecular forces:** hydrogen bonds (donor vs acceptor), ionic bonds, van der Waals, hydrophobic effect

**Sources:** Patrick Ch 1 (bonding forces section) plus the book's appendices (look for the functional-group and amino-acid appendices). If skeletal structures feel slow, an online intro-organic primer on functional groups fills the gap quickly.

**Practice with RDKit:** draw a few SMILES and name the functional groups you see (`Chem.MolFromSmiles` + `Draw.MolToImage`).

---

## Reading mapped to the notebooks

| Notebook | Read | Focus on | Skip / skim |
|---|---|---|---|
| **01 fetch** (EGFR, IC50, ChEMBL) | **Ch 1** Drugs and the drug target<br>**Ch 3** Enzymes: structure and function<br>**Ch 7** Enzymes as drug targets<br>**Ch 21** Anticancer agents: the *protein kinase inhibitors* section only | Binding site, binding forces; competitive inhibition at the ATP site; **IC50 vs Ki** and why IC50 depends on assay conditions; gefitinib/erlotinib as examples | Ch 5 (signal transduction): skim the receptor tyrosine kinase part only, since you know it from cell biology |
| **02 clean** (pIC50, salts, replicates) | **Ch 12** Drug discovery: finding a lead (the bioassay sections) | In vitro vs in vivo tests, HTS, what a "hit" is, why assays differ; how potency is reported | Natural-product and screening-source sections |
| **03 series** (scaffolds) | **Ch 12** (rest): lead compounds<br>**Ch 13** Drug design: optimizing target interactions (first half) | Lead → analogues; **SAR**; the role of each functional group in binding; **pharmacophore** | — |
| **04 properties** (logP, TPSA, Ro5) | **Ch 11** Pharmacokinetics and related topics<br>**Ch 14** Drug design: optimizing access to the target | Absorption, solubility vs membrane permeability; **Lipinski's Rule of Five**; polarity, H-bond donors/acceptors; salts (links back to 02) | Detailed metabolism pathways (skim) |
| **05 SAR table** (R-groups) | **Ch 13** (second half): variation of substituents, extension, ring variations, **bioisosteres**, rigidification<br>**Ch 18** QSAR | Why chemists change one R-group at a time; **Hansch analysis** (logP, electronic effects); **Free-Wilson analysis**, which is essentially an R-group SAR table turned into a model | Heavy statistics sections |
| **06 dashboard** (DMTA, who uses it) | **Ch 17** Computers in medicinal chemistry (skim)<br>**Ch 16** Combinatorial and parallel synthesis (skim)<br>**Ch 15** Getting the drug to market (skim) | How analogues are made in batches (that's why series data looks the way it does); molecular similarity and pharmacophore searching; where the dashboard fits in the pipeline | Synthesis details, clinical trial regulations |

**Can skip for this project:** Ch 2, 4, 6, 8–10 (target biology you largely know), Ch 19–20 and the later drug-class chapters, except Ch 21's kinase section.

---

## Schedule (matches the PLAN.md 2-week plan; compress freely)
| Days | Notebook | Reading | ~Time |
|---|---|---|---|
| 1–2 | 01 fetch | Chemistry literacy + Ch 1, Ch 3 (skim), Ch 7 | 4–5 h |
| 3–4 | 02 clean | Ch 21 kinase section, Ch 12 bioassays | 2–3 h |
| 5–6 | 03 series | Ch 12 rest, Ch 13 first half | 3 h |
| 7 | 04 properties | Ch 11, Ch 14 | 3 h |
| 8–9 | 05 SAR table | Ch 13 second half, Ch 18 | 3–4 h |
| 10–11 | 06 dashboard | Ch 16, 17, 15 skims | 2 h |
| 12–14 | Review | Reread your notes on Ch 7, 13, 14 | 1–2 h |

---

## After each reading: 3 questions to answer in the notebook's "Decisions & questions" cell
1. **Ch 7:** Why is IC50 not a constant of the compound? (ATP concentration, enzyme form)
2. **Ch 13:** If adding a Cl to the aniline ring raises pIC50 by 1, what binding interactions might explain it?
3. **Ch 14 / 11:** Many kinase inhibitors break one Ro5 rule and are still oral drugs. What does Ro5 actually predict?
4. **Ch 18:** How is a Free-Wilson model like the R-group SAR table in notebook 05?
5. **Ch 21:** Why did resistance mutations (T790M) lead to 3rd-generation inhibitors, and what does that mean for how a dashboard should show wild-type vs mutant potency?

Write these answers down; they are the point of the reading. Where you're not sure, mark it "ask a chemist".
