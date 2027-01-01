"""
Step 06 — EGFR anilinoquinazoline SAR dashboard.

Run it with:     streamlit run app.py

Reads only the parquet files produced by notebooks 02-05. It never calls ChEMBL:
a dashboard that depends on a live API is a dashboard that is broken when the API is.

Inputs (all from data/processed/):
    sar_table.parquet   one row per compound: R-groups, potency, properties   (notebook 05)
    mmp_pairs.parquet   matched molecular pairs                              (notebook 05)
    rgroup_core.json    the labeled core and position names                  (notebook 05)
"""

import json
from pathlib import Path

import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st
from rdkit import Chem
from rdkit.Chem import Draw, DataStructs
from rdkit.Chem import rdFingerprintGenerator

PROC = Path(__file__).parent / "data" / "processed"
CHEMBL_URL = "https://www.ebi.ac.uk/chembl/compound_report_card/{}/"
DOC_URL = "https://www.ebi.ac.uk/chembl/document_report_card/{}/"

st.set_page_config(page_title="EGFR SAR", page_icon="🧪", layout="wide")


# ---------------------------------------------------------------- data loading
@st.cache_data
def load():
    sar = pd.read_parquet(PROC / "sar_table.parquet")
    mmp = pd.read_parquet(PROC / "mmp_pairs.parquet")
    meta = json.loads((PROC / "rgroup_core.json").read_text())
    return sar, mmp, meta


@st.cache_data
def fingerprints(smiles_list):
    """Morgan fingerprints for the nearest-neighbour lookup (notebook R3)."""
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    return [gen.GetFingerprint(Chem.MolFromSmiles(s)) for s in smiles_list]


@st.cache_data
def novelty(smiles_list):
    """1 - mean Tanimoto to every other compound: how structurally distinct a molecule is
    within the series. A high score means it sits away from its neighbours (notebook R3)."""
    fps = fingerprints(smiles_list)
    out = []
    for i, fp in enumerate(fps):
        sims = DataStructs.BulkTanimotoSimilarity(fp, fps)
        sims.pop(i)
        out.append(1 - sum(sims) / len(sims) if sims else 0.0)
    return out


try:
    sar, mmp, meta = load()
except FileNotFoundError as e:
    st.error(f"Missing input file: `{e.filename}`\n\nRun notebooks 01-05 first.")
    st.stop()

R_COLS = meta["r_columns"]
POS = meta["position_labels"]
NAMES = meta["substituent_names"]

# Broad positions are grid axes; "minor" positions vary in only one or two compounds but were
# kept because those compounds deviate >=1 log unit from their look-alikes (notebook 05).
# Older runs of notebook 05 did not write these keys, so fall back gracefully.
GRID_COLS = meta.get("grid_columns", R_COLS)
MINOR_COLS = meta.get("minor_columns", [])


def pretty(value):
    """'O=[N+]([O-])' -> 'NO2'"""
    return NAMES.get(value, value)


for c in R_COLS:
    sar[c + "_name"] = sar[c].map(pretty)
NAME_COLS = [c + "_name" for c in R_COLS]

sar["novelty"] = novelty(tuple(sar["std_smiles"]))


def label(c):
    return f"{c} — {POS.get(c, '')}"


# -------------------------------------------------------------------- sidebar
st.sidebar.title("Filters")
st.sidebar.caption(
    f"{meta['core_name']} series · {meta['n_compounds']} compounds · "
    f"one assay from [{meta['source_document']}]({DOC_URL.format(meta['source_document'])})"
)

lo, hi = float(sar["pIC50"].min()), float(sar["pIC50"].max())
pic50_range = st.sidebar.slider("pIC50", lo, hi, (lo, hi), 0.1)

st.sidebar.subheader("Properties")
mw_max = st.sidebar.slider("MW maximum", 200, 600, 600, 10)
logp_max = st.sidebar.slider("logP maximum", 0.0, 8.0, 8.0, 0.1)
tpsa_max = st.sidebar.slider("TPSA maximum", 0, 200, 200, 5)
ro5_only = st.sidebar.checkbox("Rule-of-Five compliant only (0 violations)")

st.sidebar.subheader("R-groups")
chosen = {}
for c in GRID_COLS:
    options = sorted(sar[c + "_name"].unique())
    chosen[c] = st.sidebar.multiselect(label(c), options, default=options)
if MINOR_COLS:
    with st.sidebar.expander(f"Minor positions ({len(MINOR_COLS)})"):
        st.caption("One or two compounds each, but large effects — see the SAR tab for why.")
        for c in MINOR_COLS:
            options = sorted(sar[c + "_name"].unique())
            chosen[c] = st.multiselect(label(c), options, default=options)

st.sidebar.subheader("Data quality")
hide_single = st.sidebar.checkbox(
    "Hide potencies from a single measurement",
    help="Notebook 03 found a compound reading pIC50 10.6 in this paper and 7.6 "
         "as the median of ~19 later measurements. Single measurements are not wrong, "
         "but they should not carry an SAR story on their own.",
)

# apply the filters
mask = (
    sar["pIC50"].between(*pic50_range)
    & (sar["MW"] <= mw_max)
    & (sar["logP"] <= logp_max)
    & (sar["TPSA"] <= tpsa_max)
)
for c, allowed in chosen.items():
    mask &= sar[c + "_name"].isin(allowed)
if ro5_only:
    mask &= sar["ro5_violations"] == 0
if hide_single:
    mask &= sar["n_measurements"] > 1

view = sar[mask].sort_values("pIC50", ascending=False).reset_index(drop=True)


# ----------------------------------------------------------------- header bar
st.title("EGFR anilinoquinazoline SAR")

c1, c2, c3, c4 = st.columns(4)
c1.metric("Compounds shown", f"{len(view)} / {len(sar)}")
c2.metric("Best pIC50", f"{view['pIC50'].max():.2f}" if len(view) else "—")
c3.metric("Median pIC50", f"{view['pIC50'].median():.2f}" if len(view) else "—")
c4.metric("Best ligand efficiency", f"{view['LE'].max():.2f}" if len(view) else "—")

if not len(view):
    st.warning("No compounds match these filters. Widen them in the sidebar.")
    st.stop()

tab_grid, tab_sar, tab_props, tab_detail = st.tabs(
    ["Structures", "SAR table", "Property plots", "Compound detail"]
)


# ------------------------------------------------------------- tab: structures
with tab_grid:
    st.caption("Sorted most to least potent. Each card shows the R-groups that define the compound.")
    per_row = st.select_slider("Columns", [3, 4, 5, 6], value=4)

    page_size = per_row * 3
    pages = (len(view) - 1) // page_size + 1
    page = st.number_input("Page", 1, pages, 1) if pages > 1 else 1
    chunk = view.iloc[(page - 1) * page_size : page * page_size]

    mols, legends = [], []
    for _, r in chunk.iterrows():
        mols.append(Chem.MolFromSmiles(r["std_smiles"]))
        rg = "  ".join(f"{c}={r[c + '_name']}" for c in R_COLS)
        flag = " ⚠" if r["n_measurements"] == 1 else ""
        legends.append(f"{r['molecule_chembl_id']}  pIC50 {r['pIC50']:.2f}{flag}\n{rg}")

    st.image(
        Draw.MolsToGridImage(
            mols, legends=legends, molsPerRow=per_row, subImgSize=(300, 260), returnPNG=True
        )
    )
    st.caption("⚠ = potency from a single measurement.")


# -------------------------------------------------------------- tab: SAR table
with tab_sar:
    st.subheader("Compounds")
    table_cols = ["molecule_chembl_id"] + NAME_COLS + [
        "pIC50", "pIC50_all_papers", "n_measurements", "MW", "logP", "LE", "LipE",
        "ro5_violations", "QED",
    ]
    st.dataframe(
        view[table_cols].rename(columns={c + "_name": c for c in R_COLS}),
        hide_index=True,
        width="stretch",
        column_config={
            "molecule_chembl_id": st.column_config.TextColumn("ChEMBL ID"),
            "pIC50": st.column_config.NumberColumn("pIC50", format="%.2f"),
            "pIC50_all_papers": st.column_config.NumberColumn(
                "pIC50 (all papers)", format="%.2f",
                help="Median across every ChEMBL measurement. A large gap from pIC50 "
                     "means this paper's number does not reproduce elsewhere."),
            "n_measurements": st.column_config.NumberColumn("n", help="Measurements in all of ChEMBL"),
            "LE": st.column_config.NumberColumn("LE", format="%.2f",
                                                help="Ligand efficiency: 1.37 x pIC50 / heavy atoms"),
            "LipE": st.column_config.NumberColumn("LipE", format="%.2f",
                                                  help="Lipophilic efficiency: pIC50 - logP"),
        },
    )

    st.subheader("SAR grid")
    g1, g2, g3 = st.columns(3)
    row_pos = g1.selectbox("Rows", GRID_COLS, index=min(1, len(GRID_COLS) - 1), format_func=label)
    col_pos = g2.selectbox("Columns", [c for c in GRID_COLS if c != row_pos], format_func=label)
    # Deliberately no "mean": a cell with several compounds holds distinct molecules, not
    # replicates, so averaging them reports a number describing no compound that exists.
    # "best" is a real measurement of a real molecule. (See notebook 05.)
    stat = g3.selectbox("Cell value", ["best pIC50", "worst pIC50", "compound count",
                                       "spread (max - min)"])

    # A grid is 2 dimensions and the SAR has len(R_COLS). Every cell collapses the rest,
    # so let the user condition on a third position instead of marginalising it away.
    others = [c for c in R_COLS if c not in (row_pos, col_pos)]
    c1_, c2_ = st.columns([1, 2])
    third = c1_.selectbox("Third position", ["(all values)"] + others,
                          format_func=lambda c: c if c.startswith("(") else label(c))

    grid_view = view
    if third != "(all values)":
        values = sorted(view[third + "_name"].unique())
        chosen_value = c2_.radio(f"{third} =", values, horizontal=True)
        grid_view = view[view[third + "_name"] == chosen_value]
        c2_.caption(f"{len(grid_view)} of {len(view)} compounds have {third} = {chosen_value}.")
    else:
        c2_.caption(
            f"Each cell collapses {', '.join(others)} into one number. Within-cell spread can reach "
            "several log units — condition on a third position to see what that hides."
        )

    if not len(grid_view):
        st.warning("No compounds left after conditioning. Pick another value.")
    else:
        def cell(index, columns, how):
            return grid_view.pivot_table(index=index, columns=columns, values="pIC50", aggfunc=how)

        rows_, cols_ = row_pos + "_name", col_pos + "_name"
        aggfunc = {"best pIC50": "max", "worst pIC50": "min", "compound count": "count",
                   "spread (max - min)": lambda s: s.max() - s.min()}[stat]
        pivot = cell(rows_, cols_, aggfunc)
        counts = cell(rows_, cols_, "count")
        spreads = cell(rows_, cols_, lambda s: s.max() - s.min())

        # Annotate with the value plus n, so a cell standing for six molecules says so.
        annot = pivot.astype("object").copy()
        for r in pivot.index:
            for c in pivot.columns:
                v = pivot.loc[r, c]
                if pd.isna(v):
                    annot.loc[r, c] = ""
                else:
                    n = int(counts.loc[r, c])
                    fmt = f"{v:.0f}" if stat == "compound count" else f"{v:.1f}"
                    annot.loc[r, c] = fmt + (f"<br>n={n}" if n > 1 and stat != "compound count" else "")

        fig = px.imshow(
            pivot, aspect="auto", color_continuous_scale="Viridis",
            labels={"x": POS.get(col_pos, col_pos), "y": POS.get(row_pos, row_pos), "color": stat},
        )
        fig.update_traces(text=annot.values, texttemplate="%{text}")
        fig.update_layout(height=max(320, 40 * len(pivot)), margin=dict(l=0, r=0, t=10, b=0))
        st.plotly_chart(fig, width="stretch")

        filled = int(pivot.notna().sum().sum())
        multi = int((counts > 1).sum().sum())
        worst_spread = float(spreads.max().max()) if filled else 0.0
        st.caption(
            f"{filled} of {pivot.size} cells have data ({100 * filled / pivot.size:.0f}%). "
            "Empty cells are combinations nobody made — which is exactly where to look for the next "
            f"compound. {filled - multi} cells hold exactly one compound; {multi} hold several "
            f"(marked `n=`), and the widest spans **{worst_spread:.2f} log units**. There is no "
            "*mean* option on purpose: compounds sharing a cell are different molecules, not "
            "replicates, so an average would describe nothing that exists."
        )

        with st.expander("Show every compound instead (nothing aggregated)"):
            strip = px.strip(
                grid_view, x=cols_, y="pIC50", color=rows_, stripmode="overlay",
                hover_name="molecule_chembl_id", hover_data=NAME_COLS,
                labels={cols_: POS.get(col_pos, col_pos), rows_: POS.get(row_pos, row_pos)},
            )
            strip.update_traces(marker=dict(size=9, opacity=0.8))
            st.plotly_chart(strip, width="stretch")
            st.caption("One mark per compound. A cell with six molecules looks like six molecules.")

    if MINOR_COLS:
        with st.expander(f"Why the grid only offers {len(GRID_COLS)} of {len(R_COLS)} positions"):
            st.markdown(
                f"**{', '.join(GRID_COLS)}** vary across many compounds, so they make sensible axes.\n\n"
                f"**{', '.join(MINOR_COLS)}** vary in only one or two compounds each — useless as an "
                "axis, but kept as columns because those compounds sit more than a log unit away "
                "from their look-alikes. Dropping them would make the table tidier and the matched "
                "pairs below *wrong*, since 'differs at one position' is only true if every position "
                "is present."
            )
            minor_rows = sar[(sar[MINOR_COLS] != "H").any(axis=1)]
            st.dataframe(
                minor_rows[["molecule_chembl_id", "pIC50"] + NAME_COLS]
                    .rename(columns={c + "_name": c for c in R_COLS})
                    .sort_values("pIC50", ascending=False),
                hide_index=True, width="stretch",
                column_config={"pIC50": st.column_config.NumberColumn(format="%.2f")},
            )

    st.subheader("Activity cliffs")
    st.caption("Pairs of compounds differing at one position only, so the potency change is "
               "attributable to that single substituent swap.")
    min_delta = st.slider("Minimum |Δ pIC50|", 0.0, 5.0, 1.0, 0.25)
    ids = set(view["molecule_chembl_id"])
    cliffs = mmp[
        (mmp["abs_delta"] >= min_delta)
        & mmp["id_from"].isin(ids) & mmp["id_to"].isin(ids)
    ].sort_values("abs_delta", ascending=False)

    st.dataframe(
        cliffs[["position", "from", "to", "pIC50_from", "pIC50_to", "delta", "id_from", "id_to"]],
        hide_index=True, width="stretch", height=280,
        column_config={
            "position": st.column_config.TextColumn("Position"),
            "delta": st.column_config.NumberColumn("Δ pIC50", format="%+.2f"),
            "pIC50_from": st.column_config.NumberColumn(format="%.2f"),
            "pIC50_to": st.column_config.NumberColumn(format="%.2f"),
        },
    )
    st.caption(f"{len(cliffs)} pairs at this threshold. Each 1.0 log unit is a 10-fold potency change.")


# ----------------------------------------------------------- tab: property plots
with tab_props:
    st.caption(
        "The question behind this tab: **is the potency real SAR, or just lipophilicity?** "
        "If pIC50 tracked logP closely, the R-group story would mostly be a greasiness artifact."
    )

    p1, p2 = st.columns([1, 1])
    x_prop = p1.selectbox("X axis", ["logP", "MW", "TPSA", "heavy_atoms", "HBD", "HBA", "QED"])
    colour_by = p2.selectbox("Colour by", [c + "_name" for c in R_COLS] + ["ro5_violations", "noisy"],
                             format_func=lambda c: c.replace("_name", ""))

    r = view["pIC50"].corr(view[x_prop])
    fig = px.scatter(
        view, x=x_prop, y="pIC50", color=colour_by,
        hover_data=["molecule_chembl_id"] + NAME_COLS + ["LE", "LipE"],
        trendline="ols", trendline_scope="overall",
        title=f"pIC50 vs {x_prop}  (Pearson r = {r:.2f})",
    )
    st.plotly_chart(fig, width="stretch")

    verdict = ("a real trend" if abs(r) > 0.5 else
               "weak — probably noise" if abs(r) < 0.3 else "a hint, not a trend")
    st.info(f"**r = {r:.2f}** — {verdict}. For ~50 compounds, treat |r| > 0.5 as a trend and "
            "|r| < 0.3 as noise.")

    st.subheader("Efficiency: potency per unit of size and grease")
    e1, e2 = st.columns(2)
    with e1:
        fig = px.scatter(view, x="heavy_atoms", y="pIC50", color="LE", size="MW",
                         color_continuous_scale="Viridis",
                         hover_data=["molecule_chembl_id"],
                         title="Ligand efficiency (colour = LE)")
        st.plotly_chart(fig, width="stretch")
    with e2:
        fig = px.scatter(view, x="logP", y="pIC50", color="LipE", size="MW",
                         color_continuous_scale="Viridis",
                         hover_data=["molecule_chembl_id"],
                         title="Lipophilic efficiency (colour = LipE)")
        st.plotly_chart(fig, width="stretch")

    st.caption(
        "The most potent compound is rarely the best starting point. A smaller, less greasy compound "
        "one log unit behind has more room left to optimise — which is why LE and LipE are on the page."
    )

    st.subheader("Distributions")
    prop = st.selectbox("Property", ["MW", "logP", "TPSA", "QED", "LE", "LipE", "HBD", "HBA"],
                        key="dist")
    fig = px.box(view, x=R_COLS[0] + "_name", y=prop, points="all",
                 labels={R_COLS[0] + "_name": f"{R_COLS[0]} — {POS.get(R_COLS[0], '')}"})
    st.plotly_chart(fig, width="stretch")


# --------------------------------------------------------- tab: compound detail
with tab_detail:
    pick = st.selectbox(
        "Compound",
        view["molecule_chembl_id"],
        format_func=lambda i: f"{i}  —  pIC50 {sar.loc[sar['molecule_chembl_id'] == i, 'pIC50'].iloc[0]:.2f}",
    )
    row = sar[sar["molecule_chembl_id"] == pick].iloc[0]

    left, right = st.columns([1, 1])

    with left:
        mol = Chem.MolFromSmiles(row["std_smiles"])
        st.image(Draw.MolToImage(mol, size=(420, 360)))
        st.code(row["std_smiles"], language=None)
        st.markdown(f"[Open {pick} in ChEMBL]({CHEMBL_URL.format(pick)})")

    with right:
        st.subheader("Potency")
        st.metric("pIC50 (this paper)", f"{row['pIC50']:.2f}",
                  delta=f"{row['pIC50'] - row['pIC50_all_papers']:+.2f} vs all-papers median"
                  if pd.notna(row["pIC50_all_papers"]) else None)
        st.caption(f"IC50 ≈ {10 ** (9 - row['pIC50']):.3g} nM · "
                   f"{int(row['n_measurements'])} measurement(s) in all of ChEMBL")
        if row["n_measurements"] == 1:
            st.warning("Single measurement — no independent confirmation of this number.")
        elif pd.notna(row["pIC50_all_papers"]) and abs(row["pIC50"] - row["pIC50_all_papers"]) > 1:
            st.warning(
                f"This paper reads {row['pIC50']:.2f}; the median across all ChEMBL measurements is "
                f"{row['pIC50_all_papers']:.2f}. Over a 10-fold disagreement — treat with care."
            )

        st.subheader("R-groups")
        st.table(pd.DataFrame(
            [{"Position": f"{c} ({POS.get(c, '')})", "Substituent": row[c + "_name"],
              "SMILES": row[c]} for c in R_COLS]
        ))

        st.subheader("Properties")
        st.table(pd.DataFrame([
            {"Property": "MW", "Value": f"{row['MW']:.1f}"},
            {"Property": "cLogP", "Value": f"{row['logP']:.2f}"},
            {"Property": "TPSA", "Value": f"{row['TPSA']:.1f}"},
            {"Property": "HBD / HBA", "Value": f"{int(row['HBD'])} / {int(row['HBA'])}"},
            {"Property": "Heavy atoms", "Value": str(int(row["heavy_atoms"]))},
            {"Property": "QED", "Value": f"{row['QED']:.2f}"},
            {"Property": "Ligand efficiency", "Value": f"{row['LE']:.2f}"},
            {"Property": "LipE", "Value": f"{row['LipE']:.2f}"},
            {"Property": "Ro5 violations", "Value": str(int(row["ro5_violations"]))},
        ]))

        if isinstance(row.get("alerts"), str) and row["alerts"]:
            st.subheader("Structural alerts")
            st.warning(row["alerts"])
            st.caption(
                "Shown, never filtered. These lists were built to clean screening libraries — in this "
                "series 'aniline' flags the NH that binds the kinase hinge, i.e. the reason the "
                "compound works at all."
            )

    st.divider()
    st.subheader("Modeled dose-response curves")
    st.caption(
        "**Modeled, not measured.** ChEMBL stores one fitted IC50 per compound, not the raw "
        "concentration points, so these curves are drawn from pIC50 assuming a Hill slope of 1 "
        "and 0–100% inhibition. Use them to read potency gaps (1 log unit = 10-fold shift), "
        "not curve shape."
    )
    default_ids = [pick] + [i for i in view["molecule_chembl_id"] if i != pick][:2]
    curve_ids = st.multiselect("Compounds to plot", list(view["molecule_chembl_id"]),
                               default=default_ids, max_selections=8)

    if curve_ids:
        log_c = np.linspace(-11, -3, 200)
        palette = px.colors.qualitative.Plotly
        dr = go.Figure()
        for k, cid in enumerate(curve_ids):
            p = float(sar.loc[sar["molecule_chembl_id"] == cid, "pIC50"].iloc[0])
            ic50_nm = 10 ** (9 - p)
            inhibition = 100 / (1 + 10 ** (-p - log_c))
            dr.add_trace(go.Scatter(
                x=log_c, y=inhibition, mode="lines", line=dict(width=3, color=palette[k % len(palette)]),
                name=f"{cid} · IC50 {ic50_nm:.3g} nM",
                hovertemplate="log[C] %{x:.2f}<br>%{y:.1f}% inhibition<extra>" + cid + "</extra>",
            ))
        dr.add_hline(y=50, line_dash="dash", line_color="grey")
        dr.update_layout(
            xaxis_title="Log10 concentration (M)", yaxis_title="Inhibition (%)",
            yaxis_range=[-5, 105], height=420, margin=dict(l=0, r=0, t=10, b=0),
            legend=dict(x=0.99, y=0.02, xanchor="right", yanchor="bottom"),
        )
        st.plotly_chart(dr, width="stretch")

    st.divider()
    st.subheader("Compound profile")
    st.caption(
        "Six axes chosen so the spokes carry separate information: the worst correlation between "
        "any two is 0.53. Outward is the more favourable direction on every axis. "
        "Ranks are taken across the compounds left by the sidebar filters, so 1.00 means best "
        "**in the current view**, not good in absolute terms."
    )

    # Axes deliberately exclude LE, LipE and QED. LE and LipE are arithmetic recombinations of
    # pIC50 (r = 0.86 and 0.89 in this series), and QED is a composite of TPSA and MW (r = 0.67
    # with TPSA). Putting them on their own spokes draws one fact three times, which makes a
    # potent compound look like it wins on three independent fronts. (sign: 1 = higher is better)
    RADAR_AXES = [
        ("Potency", "pIC50", 1),
        ("Leanness", "heavy_atoms", -1),
        ("Polarity control", "TPSA", -1),
        ("Donor economy", "HBD", -1),
        ("Novelty", "novelty", 1),
    ]
    AXIS_ORDER = ["Potency", "Leanness", "Polarity control", "Donor economy", "Evidence", "Novelty"]

    radar = view.copy()
    for axis_name, col, sign in RADAR_AXES:
        radar[axis_name] = (sign * radar[col]).rank(pct=True)
    # Evidence is an absolute log scale, not a percentile. Most compounds in this series carry a
    # single measurement; ranking would tie that whole block mid-axis and read as middling
    # confidence for numbers nobody has reproduced. log10(1) = 0 says what is actually true.
    radar["Evidence"] = (
        np.log10(radar["n_measurements"]) / np.log10(max(sar["n_measurements"].max(), 2))
    )

    radar_others = [i for i in radar["molecule_chembl_id"] if i != pick]
    radar_ids = st.multiselect("Compounds to compare", list(radar["molecule_chembl_id"]),
                               default=[pick] + radar_others[:2], max_selections=5,
                               key="radar_pick")

    if len(view) < 3:
        st.info("Percentile ranks need a few compounds to mean anything. Widen the sidebar filters.")
    elif radar_ids:
        palette = px.colors.qualitative.Plotly

        def translucent(hex_colour, alpha=0.13):
            """'#636EFA' -> 'rgba(99, 110, 250, 0.13)' so overlapping webs stay readable."""
            h = hex_colour.lstrip("#")
            r_, g_, b_ = (int(h[i:i + 2], 16) for i in (0, 2, 4))
            return f"rgba({r_}, {g_}, {b_}, {alpha})"

        rfig = go.Figure()
        for k, cid in enumerate(radar_ids):
            r = radar[radar["molecule_chembl_id"] == cid].iloc[0]
            values = [float(r[a]) for a in AXIS_ORDER]
            colour = palette[k % len(palette)]
            rfig.add_trace(go.Scatterpolar(
                r=values + values[:1], theta=AXIS_ORDER + AXIS_ORDER[:1],
                fill="toself", name=cid, line=dict(color=colour, width=2),
                fillcolor=translucent(colour), marker=dict(size=7),
                hovertemplate="%{theta}: %{r:.2f}<extra>" + cid + "</extra>",
            ))
        rfig.update_layout(
            polar=dict(radialaxis=dict(range=[0, 1], tickvals=[0.25, 0.5, 0.75, 1.0], tickfont_size=10)),
            height=460, margin=dict(l=60, r=60, t=30, b=30),
            legend=dict(orientation="h", yanchor="bottom", y=-0.12),
        )
        st.plotly_chart(rfig, width="stretch")

        st.dataframe(
            radar[radar["molecule_chembl_id"].isin(radar_ids)][
                ["molecule_chembl_id", "pIC50", "n_measurements", "heavy_atoms", "TPSA", "HBD"]
                + AXIS_ORDER
            ],
            hide_index=True, width="stretch",
            column_config={
                "molecule_chembl_id": st.column_config.TextColumn("ChEMBL ID"),
                "pIC50": st.column_config.NumberColumn(format="%.2f"),
                "n_measurements": st.column_config.NumberColumn("n"),
                "heavy_atoms": st.column_config.NumberColumn("Heavy"),
                "TPSA": st.column_config.NumberColumn(format="%.1f"),
                **{a: st.column_config.NumberColumn(a, format="%.2f") for a in AXIS_ORDER},
            },
        )

    with st.expander("What each axis means, and what is not on the chart"):
        st.markdown(
            """
| Axis | Built from | Source |
|---|---|---|
| **Potency** | pIC50, percentile rank | Measured — ChEMBL |
| **Leanness** | heavy atoms, inverted | RDKit |
| **Polarity control** | TPSA, inverted | RDKit |
| **Donor economy** | HBD, inverted | RDKit |
| **Evidence** | log10(measurements) / log10(max) | Measured — ChEMBL |
| **Novelty** | 1 − mean Tanimoto to the rest of the series | RDKit ECFP4 |

**Evidence** turns `n_measurements` into a spoke, so a potency nobody has reproduced is visible in
the shape rather than buried in a caption. A compound with one measurement sits at 0.00.

**Novelty** reuses the Morgan fingerprints computed for the neighbour table below. A compound far
from everything else in the series scores high — interesting for SAR, and a reason to treat its
potency as less predictable.

**Not on the chart, on purpose.** LE and LipE are pIC50 divided by heavy atoms and pIC50 minus
logP, so they correlate with potency at 0.86 and 0.89 here; three adjacent spokes would redraw one
fact three times. QED is a composite of TPSA and MW (r = 0.67 with TPSA). logP and rotatable bonds
both sit at r ≥ 0.75 with heavy atoms, so Leanness already covers them. Aromatic rings is 3 for
every compound in the series.

**Selectivity, safety and metabolic stability are absent because the data does not exist here.**
Notebook 01 fetches a single target (EGFR, CHEMBL203), so there is nothing to compute selectivity
against; there are no tox or stability assays in the download. The `variant` column covers EGFR
resistance mutants, which is a different question from off-target selectivity.
"""
        )

    st.divider()
    st.subheader("Nearest neighbours in the series")
    st.caption("Morgan fingerprint (ECFP4) Tanimoto similarity. A close neighbour with very "
               "different potency is an activity cliff.")

    fps = fingerprints(tuple(sar["std_smiles"]))
    i = sar.index[sar["molecule_chembl_id"] == pick][0]
    sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps)

    nb = sar.assign(similarity=sims)
    nb = nb[nb["molecule_chembl_id"] != pick].nlargest(6, "similarity")
    nb["Δ pIC50"] = nb["pIC50"] - row["pIC50"]

    st.dataframe(
        nb[["molecule_chembl_id", "similarity"] + NAME_COLS + ["pIC50", "Δ pIC50"]]
          .rename(columns={c + "_name": c for c in R_COLS}),
        hide_index=True, width="stretch",
        column_config={
            "similarity": st.column_config.ProgressColumn("Tanimoto", min_value=0.0, max_value=1.0,
                                                          format="%.2f"),
            "pIC50": st.column_config.NumberColumn(format="%.2f"),
            "Δ pIC50": st.column_config.NumberColumn(format="%+.2f"),
        },
    )

    st.image(Draw.MolsToGridImage(
        [Chem.MolFromSmiles(s) for s in nb["std_smiles"]],
        legends=[f"{r.molecule_chembl_id}  T={r.similarity:.2f}  pIC50 {r.pIC50:.2f}"
                 for r in nb.itertuples()],
        molsPerRow=3, subImgSize=(260, 230), returnPNG=True,
    ))


# ------------------------------------------------------------------ provenance
with st.sidebar:
    st.divider()
    with st.expander("Provenance"):
        st.markdown(
            f"""
**Target** EGFR ([CHEMBL203](https://www.ebi.ac.uk/chembl/target_report_card/CHEMBL203/))
**Source** ChEMBL_37, IC50 binding assays
**Series** {meta['core_name']}, selected in notebook 03
**Document** [{meta['source_document']}]({DOC_URL.format(meta['source_document'])}) — one assay,
so the potencies are comparable
**Core** `{meta['labeled_core']}`
**Decomposition** {meta['decomposition']}
**Hidden positions** {', '.join(meta['dropped_columns'])} — near-constant, dropped for width.
Two rows with identical R-groups may differ at one of these.
"""
        )
