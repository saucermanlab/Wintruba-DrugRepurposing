"""
Figure 5 / Supplementary Figure 6 — FAERS (AEMS) disproportionality analysis of
lithium and congenital heart disease (CHD), plus adult intrinsic myocardial disease.

Main figure
-----------
Fig 5A) Primary signal + sex-specific: lithium is disproportionately reported
        with CHD, shown overall and split male/female in one forest plot.
Fig 5C) PT-level breakdown: within the children bracket (All / Males / Females),
        which individual congenital-defect terms drive the aggregate CHD signal?
Fig 5D) Drug specificity: is the CHD signal specific to lithium, or shared by
        other mood stabilizers (valproic acid, carbamazepine, lamotrigine)?
        Children panel is used in the figure; the all-ages panel is kept because
        both are in the same FDR family.

Supplementary figure 6
----------------------
Adult intrinsic myocardial disease: MedDRA HLTs "Cardiomyopathies" +
"Myocardial disorders NEC" without the congenital septal defect PTs (102 PTs;
myocarditis HLTs excluded).
Fig S6A) all four drugs, by adult age bracket (young adult / adult / elderly).
Fig S6B) per-PT breakdown of the lithium signal in each bracket (PTs with
         n >= 10 in at least one bracket).

CHD definition (main figure)
------------------------------
Every Preferred Term (PT) filed under the MedDRA HLGT "Cardiac and vascular
disorders congenital" (all SOCs; includes the congenital septal defects), excluding
its three blood-vessel-only HLTs ("Arterial disorders congenital", "Vascular
anomalies congenital NEC", "Venous disorders congenital") and the nonspecific PT
"Heart disease congenital": 90 PTs.

Statistics
----------
Classical reporting odds ratio (ROR) from a 2x2 contingency table:
    a = drug reports with the event         b = drug reports, other events
    c = other-drug reports with the event   d = everything else
ROR = (a*d)/(b*c); Fisher's exact test p-value; Wald log-CI (95%). Within each
panel's family of comparisons, p-values are FDR-corrected (Benjamini-Hochberg).
A point is flagged as a signal ("*") only when the raw 95% CI lower bound > 1,
the FDR q-value < 0.05, AND the stratum is "estimable" (>= 3 drug+event
reports -- below that the ROR is an artifact of the eps continuity correction,
not a real estimate).

Style
-----
Monochrome throughout (grayscale data marks, no categorical color coding --
identity comes from axis/tick labels), Arial 10pt. Panel letters are omitted;
add them externally during figure assembly.

Output
------
outputs/fig5_SF6/Fig*.svg (vector, editable Arial text), plus CSVs with every
underlying number (a/b/c/d, ROR, CI, raw p, FDR q) for the methods/supplement.

Inputs (data/faers/): AERSMine count exports for all reports and each drug,
trimmed to the study PTs, and MedDRA_study_terms.csv (PT -> HLT/HLGT and term set
for the study PTs). Both are produced by scripts/00_prepare_meddra_terms.py.
"""

import os

from plot_style import FONT_SIZE, PANEL_SIZES  # also sets Arial, min font size, final panel sizes

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter, LogLocator, NullFormatter, NullLocator
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

# ----------------------------------------------------------------------------
# Config
# ----------------------------------------------------------------------------
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(ROOT, "data", "faers")
DATE_STR = "20260611"
DRUGS = ["lithium", "valproic acid", "carbamazepine", "lamotrigine"]
PRIMARY_DRUG = "lithium"
OUT_DIR = os.path.join(ROOT, "outputs", "fig5_SF6")
os.makedirs(OUT_DIR, exist_ok=True)

EPS = 1e-8
ALPHA = 0.05
# strata with fewer than this many drug+event reports (cell "a") are flagged
# "not estimable" instead of plotted -- with a=0/1/2 the ROR is an artifact of
# the eps continuity correction, not a meaningful estimate
MIN_EVENTS_FOR_ESTIMATE = 3

# ---- monochrome style: no categorical color, identity via labels only ----
INK = "#000000"            # all text and data marks -- pure black, no exceptions
BAR_GRAY = "#999999"       # uniform bar fill
REFLINE = "#8c8c8c"        # ROR = 1 guide line -- gray + dashed, not colored

plt.rcParams.update({
    "figure.facecolor": "none",   # transparent background
    "axes.facecolor": "none",
    "savefig.facecolor": "none",
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Liberation Sans", "Helvetica", "DejaVu Sans"],
    "axes.edgecolor": INK,
    "axes.labelcolor": INK,
    "text.color": INK,
    "xtick.color": INK,
    "ytick.color": INK,
    "font.size": FONT_SIZE,
    "axes.titlesize": FONT_SIZE,
    "axes.labelsize": FONT_SIZE,
    "xtick.labelsize": FONT_SIZE,
    "ytick.labelsize": FONT_SIZE,
    "legend.fontsize": FONT_SIZE,
    "figure.titlesize": FONT_SIZE,
    "pdf.fonttype": 42,   # editable text in Illustrator
    "svg.fonttype": "none",
})

CHD_POP_COLS = ["all", "males all", "females all",
                "children all", "children males", "children females"]
ADULT_AGE_BRACKETS = [("young adults (15-24)", "young adults all"),
                       ("adults (25-65)", "adults all"),
                       ("elderly (66+)", "elderly all")]

# ----------------------------------------------------------------------------
# Load & clean data
# ----------------------------------------------------------------------------
def clean_counts_df(df):
    df = df.replace({",": ""}, regex=True)
    numeric_cols = [c for c in df.columns if c != "Adverse Events"]
    df[numeric_cols] = df[numeric_cols].apply(pd.to_numeric, errors="coerce").fillna(0)
    df["ae_clean"] = df["Adverse Events"].str.strip().str.lower()
    return df


AERS_all_counts_df = clean_counts_df(pd.read_csv(os.path.join(DATA_DIR, f"AERS_all_counts_{DATE_STR}.csv")))

drug_dfs = {}
for drug in DRUGS:
    fname = f"AERS_{drug.replace(' ', '_')}_counts_{DATE_STR}.csv"
    drug_dfs[drug] = clean_counts_df(pd.read_csv(os.path.join(DATA_DIR, fname)))
    print(f"Loaded {drug}: {drug_dfs[drug].shape}")

# MedDRA PT -> HLT/HLGT and term set for the study PTs only (see scripts/00_prepare_meddra_terms.py;
# the full MedDRA hierarchy is licensed and not redistributed here)
meddra = pd.read_csv(os.path.join(DATA_DIR, "MedDRA_study_terms.csv"))
for c in ["PT", "HLT", "HLGT"]:
    meddra[c] = meddra[c].str.strip().str.lower()

# ----------------------------------------------------------------------------
# Term sets (definitions in scripts/00_prepare_meddra_terms.py)
# ----------------------------------------------------------------------------
# CHD: heart PTs in MedDRA HLGT "Cardiac and vascular disorders congenital" (all SOCs; blood-vessel-only HLTs excluded)
CHD_PTS = set(meddra.loc[meddra["term_set"] == "congenital_heart_disease", "PT"])
print(f"\nCHD term set: {len(CHD_PTS)} PTs")

# Adult intrinsic myocardial disease (Fig S6): MedDRA HLTs Cardiomyopathies + Myocardial disorders NEC,
# without the congenital septal defect PTs. Infectious/Noninfectious myocarditis HLTs excluded.
STRUCTURAL_MYOCARDIAL_PTS = set(meddra.loc[meddra["term_set"] == "adult_intrinsic_myocardial", "PT"])
print(f"Adult intrinsic myocardial term set: {len(STRUCTURAL_MYOCARDIAL_PTS)} PTs")

# ----------------------------------------------------------------------------
# ROR machinery
# ----------------------------------------------------------------------------
def get_counts(df, pop_cols):
    return df[pop_cols].sum()


def get_term_counts(df, pt_set, pop_cols):
    sub = df[df["ae_clean"].isin(pt_set)]
    return get_counts(sub, pop_cols)


def unique_patients_row(df):
    return df[df["Adverse Events"] == "Unique Patients:"]


def two_by_two_ror(a, b, c, d, index):
    """Vectorized (per index entry) ROR + Fisher's exact + Wald log-CI."""
    ror = ((a + EPS) * (d + EPS)) / ((b + EPS) * (c + EPS))

    pvals = pd.Series(index=index, dtype=float)
    for key in index:
        table = [[a[key], b[key]], [c[key], d[key]]]
        _, p = fisher_exact(table)
        pvals[key] = p

    se = np.sqrt(1 / (a + EPS) + 1 / (b + EPS) + 1 / (c + EPS) + 1 / (d + EPS))
    log_ror = np.log(ror)
    # sparse strata (near-zero cell counts) can push the Wald CI to +-inf;
    # that's a legitimate "uninformative" bound, not an error, so just
    # silence the overflow warning rather than fabricate a finite one.
    with np.errstate(over="ignore"):
        ci_low = np.exp(log_ror - 1.96 * se)
        ci_high = np.exp(log_ror + 1.96 * se)

    return pd.DataFrame({
        "a": a, "b": b, "c": c, "d": d,
        "ror": ror, "pval": pvals, "ci_low": ci_low, "ci_high": ci_high,
        "estimable": a >= MIN_EVENTS_FOR_ESTIMATE,
    })


def compute_drug_term_stats(drug, term_pts, pop_cols):
    """Aggregate ROR for one drug vs. baseline, across population columns,
    for a whole term set treated as a single combined event category."""
    a = get_term_counts(drug_dfs[drug], term_pts, pop_cols)
    drug_total = get_counts(unique_patients_row(drug_dfs[drug]), pop_cols)
    event_total = get_term_counts(AERS_all_counts_df, term_pts, pop_cols)
    grand_total = get_counts(unique_patients_row(AERS_all_counts_df), pop_cols)

    b = drug_total - a
    c = event_total - a
    d = grand_total - a - b - c

    return two_by_two_ror(a, b, c, d, pop_cols)


def compute_pt_breakdown(drug, term_pts, pop_col):
    """Per-PT ROR (not aggregated) for one drug within one population column."""
    drug_df = drug_dfs[drug]
    drug_total = get_counts(unique_patients_row(drug_df), [pop_col])[pop_col]
    grand_total = get_counts(unique_patients_row(AERS_all_counts_df), [pop_col])[pop_col]

    pts = sorted(term_pts)
    a = pd.Series({pt: get_term_counts(drug_df, {pt}, [pop_col])[pop_col] for pt in pts})
    event_total = pd.Series({pt: get_term_counts(AERS_all_counts_df, {pt}, [pop_col])[pop_col] for pt in pts})
    b = drug_total - a
    c = event_total - a
    d = grand_total - a - b - c

    out = two_by_two_ror(a, b, c, d, pts)
    out.index.name = "PT"
    return out


def add_fdr(stats_by_drug, cols_by_drug):
    """Benjamini-Hochberg FDR within one panel's family of tests.

    cols_by_drug: {drug: [pop_cols to include in this panel's test family]}
    Returns dict {(drug, pop_col): qval}.
    """
    keys, pvals = [], []
    for drug, cols in cols_by_drug.items():
        for col in cols:
            keys.append((drug, col))
            pvals.append(stats_by_drug[drug].loc[col, "pval"])
    if not pvals:
        return {}
    _, qvals, _, _ = multipletests(pvals, alpha=ALPHA, method="fdr_bh")
    return dict(zip(keys, qvals))


def is_signal(row, qval):
    return bool(row["estimable"]) and (row["ci_low"] > 1) and (qval < ALPHA)


# display names for MedDRA PTs, matched to the manuscript text (stats CSVs keep the MedDRA PT)
PT_DISPLAY = {"ebstein's anomaly": "Ebstein's anomaly",
              "persistent foetal circulation": "persistent fetal circulation"}


def pretty(pt):
    return PT_DISPLAY.get(pt, pt)


# CHD stats used by Fig 5A and 5D
stats = {drug: compute_drug_term_stats(drug, CHD_PTS, CHD_POP_COLS) for drug in DRUGS}

# ----------------------------------------------------------------------------
# Shared plot helpers
# ----------------------------------------------------------------------------
def _whole_number_log_axis(axis):
    """Format a log-scaled ROR axis with whole-number tick labels (1, 2, 5,
    10, ...) instead of matplotlib's default powers-of-ten / decimal
    notation. Ticks below 1 are left unlabeled -- "whole number"
    and "sub-1 fraction" can't both be true of the same tick.

    Tick density adapts to how many decades the axis spans: a narrow range
    (e.g. ROR 0.5-8) gets the 1/2/5 subdivisions for readable resolution; a
    wide range (e.g. 0.05-300, as in the per-term breakdowns) falls back to
    powers of ten only, since 1/2/5 across 4+ decades packed into a narrow
    subplot just overlaps into an unreadable smear.

    numticks is pinned rather than left at the "auto" default: "auto" sizes
    itself off the axis's on-screen tick space, which multi-panel figures
    with narrow subplots can compute down to zero -- silently dropping every
    major tick. A fixed count sidesteps that."""
    lo, hi = axis.get_view_interval()
    decades = np.log10(hi / lo) if lo > 0 and hi > 0 else 5
    subs = (1.0, 2.0, 5.0) if decades <= 2.2 else (1.0,)
    axis.set_major_locator(LogLocator(base=10, subs=subs, numticks=15))
    axis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10) * 0.1, numticks=15))
    axis.set_minor_formatter(NullFormatter())
    if decades <= 2.2:
        axis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:g}" if x >= 0.1 else ""))
    else:
        axis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:.0f}" if x >= 1 else ""))


def style_axes(ax, log_y=False, log_x=False):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(INK)
    ax.spines["bottom"].set_color(INK)
    if log_y:
        ax.set_yscale("log")
    if log_x:
        ax.set_xscale("log")
    ax.set_axisbelow(True)


def forest_rows(ax, rows):
    """Forest plot (same format as Fig 5A): one row per entry, top to bottom.
    rows: list of (label, stats row, signal). Point = ROR, bars = 95% CI, text = ROR, *, n."""
    y_pos = np.arange(len(rows))
    for yi, (_, r, signal) in zip(y_pos, rows):
        ax.errorbar(r["ror"], yi, xerr=[[r["ror"] - r["ci_low"]], [r["ci_high"] - r["ror"]]],
                    fmt="o", color=INK, ecolor=INK, elinewidth=1, capsize=2.5, markersize=4, zorder=3)
        star = " *" if signal else ""
        ax.annotate(f"{r['ror']:.2f}{star} (n={int(r['a'])})", (r["ci_high"], yi), xytext=(3, 0),
                    textcoords="offset points", va="center", color=INK)
    ax.axvline(1, color=REFLINE, linestyle="--", linewidth=0.8, zorder=1)
    ax.set_yticks(y_pos)
    ax.set_yticklabels([label for label, _, _ in rows])
    ax.set_ylim(len(rows) - 0.4, -0.6)  # first row on top
    style_axes(ax, log_x=True)


def apply_ror_ticks(*axes, log_x=False, log_y=False):
    """Install the whole-number log-tick formatting (see
    _whole_number_log_axis) on one or more axes. Call this only once every
    xlim/ylim adjustment for that axis is done -- the tick density it picks
    depends on the final displayed range, not whatever range was current
    when style_axes() ran the autoscale."""
    for ax in axes:
        if log_x:
            _whole_number_log_axis(ax.xaxis)
        if log_y:
            _whole_number_log_axis(ax.yaxis)


# Fig 5A and 5D use the same fixed margins (inches) so their plot areas are exactly the same width
# (the left margin fits the longest row label, "carbamazepine").
FOREST_MARGINS = dict(left=0.74, right=0.1, top=0.34, bottom=0.32)


def same_plot_margins(fig):
    w, h = fig.get_size_inches()
    m = FOREST_MARGINS
    fig.subplots_adjust(left=m["left"] / w, right=1 - m["right"] / w, top=1 - m["top"] / h, bottom=m["bottom"] / h)


def fit_value_labels(ax):
    """Widen the (log) x range until every value label drawn next to the CI fits inside the axes."""
    fig = ax.figure
    for _ in range(10):
        fig.canvas.draw()
        right = max((t.get_window_extent().x1 for t in ax.texts), default=0)
        ax_right = ax.get_window_extent().x1
        if right <= ax_right - 2:
            break
        lo, hi = ax.get_xlim()
        frac = (right - ax.get_window_extent().x0 + 4) / ax.get_window_extent().width  # needed axes fraction
        ax.set_xlim(lo, lo * (hi / lo) ** frac)


def savefig(fig, name):
    fig.savefig(os.path.join(OUT_DIR, f"{name}.svg"))  # fixed final size (PANEL_SIZES)
    plt.close(fig)


# ==============================================================================
# Fig 5A - primary signal + sex-specific: lithium ROR for CHD, overall and by sex,
#     in one forest plot (the "All" row is the same estimate as the old
#     standalone primary-signal panel; combining avoids reporting it twice)
# ==============================================================================
def plot_primary_and_sex():
    cols = ["all", "males all", "females all"]
    labels = {"all": "all reports", "males all": "male", "females all": "female"}
    qmap = add_fdr(stats, {PRIMARY_DRUG: cols})

    df = stats[PRIMARY_DRUG].loc[cols].copy()
    df["label"] = [labels[c] for c in cols]
    df["qval"] = [qmap[(PRIMARY_DRUG, c)] for c in cols]
    df["signal"] = [is_signal(df.loc[c], df.loc[c, "qval"]) for c in cols]

    fig, ax = plt.subplots(figsize=PANEL_SIZES["Fig5A"])
    same_plot_margins(fig)
    y_pos = np.arange(len(df))  # 0 = All, 1 = Males, 2 = Females

    for yi, (_, r) in zip(y_pos, df.iterrows()):
        ax.errorbar(
            r["ror"], yi,
            xerr=[[r["ror"] - r["ci_low"]], [r["ci_high"] - r["ror"]]],
            fmt="o", color=INK, ecolor=INK, elinewidth=1, capsize=2.5,
            markersize=5 if yi == 0 else 4, zorder=3,
        )
    ax.axvline(1, color=REFLINE, linestyle="--", linewidth=0.8, zorder=1)

    for yi, (_, r) in zip(y_pos, df.iterrows()):
        star = " *" if r["signal"] else ""
        ax.annotate(f"{r['ror']:.2f}{star} (n={int(r['a'])})", (r["ci_high"], yi), xytext=(3, 0),
                    textcoords="offset points", va="center", color=INK)

    ax.set_yticks(y_pos)
    ax.set_yticklabels(df["label"])
    ax.set_ylim(len(df) - 0.3, -0.7)  # All on top
    ax.set_xlabel("Reporting Odds Ratio")
    style_axes(ax, log_x=True)
    ax.set_title("congenital heart disease reporting\nassociated with lithium")

    xlo, xhi = ax.get_xlim()
    ax.set_xlim(xlo, xhi * 1.6)  # room for the value labels
    fit_value_labels(ax)
    apply_ror_ticks(ax, log_x=True)

    savefig(fig, "Fig5A_lithium_CHD_overall_and_by_sex")
    return df.assign(drug=PRIMARY_DRUG, population=cols).reset_index(drop=True)


# ==============================================================================
# Fig 5C - PT-level breakdown: which individual CHD terms drive the children signal,
#     All / Males / Females
# ==============================================================================
def plot_children_pt_breakdown():
    facets = [("all\nchildren", "children all"), ("male\nchildren", "children males"),
              ("female\nchildren", "children females")]

    results = {}
    for label, col in facets:
        df = compute_pt_breakdown(PRIMARY_DRUG, CHD_PTS, col)
        _, qvals, _, _ = multipletests(df["pval"], alpha=ALPHA, method="fdr_bh")
        df["qval"] = qvals
        df["signal"] = [is_signal(df.loc[pt], df.loc[pt, "qval"]) for pt in df.index]
        results[label] = df

    estimable_ci_highs = [
        df.loc[df["estimable"], "ci_high"].max()
        for df in results.values() if df["estimable"].any()
    ]
    global_hi = max(estimable_ci_highs) if estimable_ci_highs else 10.0
    # stacked facets; each facet's height is proportional to its number of terms (same row pitch)
    n_rows = [max(int(df["estimable"].sum()), 1) for df in results.values()]
    fig, axes = plt.subplots(3, 1, figsize=PANEL_SIZES["Fig5C"], layout="constrained", sharex=True,
                             gridspec_kw={"height_ratios": [n + 0.6 for n in n_rows]})
    for ax, (label, col), n in zip(axes, facets, n_rows):
        df = results[label]
        show = df[df["estimable"]].sort_values("ror")

        if show.empty:
            ax.text(0.5, 0.5, "no individual term reaches n ≥ 3 reports",
                    ha="center", va="center", transform=ax.transAxes, color=INK, style="italic")
            ax.set_yticks([])
        else:
            y = np.arange(len(show))
            ax.errorbar(
                show["ror"], y,
                xerr=[show["ror"] - show["ci_low"], show["ci_high"] - show["ror"]],
                fmt="o", color=INK, ecolor=INK, elinewidth=0.8, capsize=2,
                markersize=3.5, zorder=3,
            )
            for yi, (_, r) in zip(y, show.iterrows()):
                star = " *" if r["signal"] else ""
                ax.annotate(f"n={int(r['a'])}{star}", (r["ci_high"], yi), xytext=(3, 0),
                            textcoords="offset points", va="center", color=INK)
            ax.set_yticks(y)
            ax.set_yticklabels([pretty(pt) for pt in show.index])
            ax.set_ylim(-0.6, n - 0.4)

        ax.axvline(1, color=REFLINE, linestyle="--", linewidth=0.8, zorder=1)
        ax.set_xlim(0.05, global_hi * 4)
        ax.set_ylabel(label)
        style_axes(ax, log_x=True)
        apply_ror_ticks(ax, log_x=True)

    axes[-1].set_xlabel("Reporting Odds Ratio")
    fig.align_ylabels(axes)  # the three 'children' labels at the same (leftmost) x
    savefig(fig, "Fig5C_lithium_CHD_children_PT_breakdown")

    rows = []
    for label, df in results.items():
        d = df.reset_index().rename(columns={"index": "PT"})
        d.insert(0, "sex_facet", label.replace("\n", " "))
        d.insert(0, "drug", PRIMARY_DRUG)
        rows.append(d)
    return pd.concat(rows, ignore_index=True)


# ==============================================================================
# Fig 5D - drug specificity: lithium vs. other mood stabilizers, CHD ROR,
#     shown in the paediatric bracket and across all ages
# ==============================================================================
def plot_drug_specificity():
    qmap = add_fdr(stats, {drug: ["children all", "all"] for drug in DRUGS})
    panel_specs = [("children all", "Children (perinatal exposure)"),
                   ("all", "All ages")]
    col = "children all"  # plotted (the all-ages comparisons stay in the FDR family and stats CSV)

    fig, ax = plt.subplots(figsize=PANEL_SIZES["Fig5D"])
    same_plot_margins(fig)
    forest_rows(ax, [(drug, stats[drug].loc[col], is_signal(stats[drug].loc[col], qmap[(drug, col)]))
                     for drug in DRUGS])
    lo = min(stats[d].loc[col, "ci_low"] for d in DRUGS)
    hi = max(stats[d].loc[col, "ci_high"] for d in DRUGS)
    ax.set_xlim(lo / 1.3, hi * 3)  # room for the value labels
    fit_value_labels(ax)
    apply_ror_ticks(ax, log_x=True)
    ax.set_xlabel("Reporting Odds Ratio")
    ax.set_title("congenital heart disease reporting\nassociated with drug exposure in utero")  # centered on the plot

    savefig(fig, "Fig5D_CHD_drug_specificity")

    rows = []
    for col, _ in panel_specs:
        for drug in DRUGS:
            r = stats[drug].loc[col]
            q = qmap[(drug, col)]
            rows.append({"drug": drug, "population": col, **r.to_dict(), "qval": q,
                         "signal": is_signal(r, q)})
    return pd.DataFrame(rows)


# ==============================================================================
# Fig S6A - adult intrinsic myocardial disease signal, all four drugs, by
#           adult age bracket (parameterized over the term set).
# ==============================================================================
def plot_supplemental_adult_phenotype(term_pts, phenotype_label, fig_id, out_name):
    pop_cols = [col for _, col in ADULT_AGE_BRACKETS]
    pheno_stats = {drug: compute_drug_term_stats(drug, term_pts, pop_cols) for drug in DRUGS}
    qmap = add_fdr(pheno_stats, {drug: pop_cols for drug in DRUGS})
    global_top = max(pheno_stats[drug].loc[col, "ci_high"] for _, col in ADULT_AGE_BRACKETS for drug in DRUGS)

    global_lo = min(pheno_stats[drug].loc[col, "ci_low"] for _, col in ADULT_AGE_BRACKETS for drug in DRUGS)

    fig, axes = plt.subplots(1, 3, figsize=PANEL_SIZES["FigS6A"], layout="constrained", sharey=True)
    for ax, (label, col) in zip(axes, ADULT_AGE_BRACKETS):
        forest_rows(ax, [(drug, pheno_stats[drug].loc[col],
                          is_signal(pheno_stats[drug].loc[col], qmap[(drug, col)])) for drug in DRUGS])
        ax.set_xlim(global_lo / 1.3, global_top * 4.5)  # same x range in every bracket; room for labels
        apply_ror_ticks(ax, log_x=True)
        ax.set_title(label)
    fig.supxlabel("Reporting Odds Ratio")
    fig.suptitle(f"{phenotype_label} reporting associated with mood stabilizers")

    savefig(fig, out_name)

    rows = []
    for _, col in ADULT_AGE_BRACKETS:
        for drug in DRUGS:
            r = pheno_stats[drug].loc[col]
            q = qmap[(drug, col)]
            rows.append({"drug": drug, "population": col, **r.to_dict(), "qval": q,
                         "signal": is_signal(r, q)})
    return pd.DataFrame(rows)


# ==============================================================================
# Fig S6B - PT-level breakdown of the lithium adult myocardial signal, by
#           adult age bracket (Young Adult / Adult / Elderly).
# ==============================================================================
def plot_adult_phenotype_pt_breakdown(term_pts, phenotype_label, fig_id, out_name, min_n=None, union_min_n=False):
    """min_n: minimum drug+event reports ('a') for a PT to be shown in the
    chart. Defaults to MIN_EVENTS_FOR_ESTIMATE (the same statistical-validity
    floor used for the "estimable"/signal flag). Passing a higher value only
    restricts which PTs are plotted -- it does not change which points count
    as statistically "estimable" for signal-flagging purposes.

    union_min_n: if True, a PT that clears min_n in ANY of the three adult
    age brackets is kept in ALL THREE panels (using each panel's own
    ROR/CI/n for that PT), instead of each panel independently dropping
    PTs that don't clear min_n on their own -- so the same row set lines up
    across Young Adult / Adult / Elderly for visual comparison. A PT shown
    this way in a bracket where it's below the a>=3 "estimable" floor is
    still plotted (unstarred -- it can never be flagged a signal there),
    since below that floor the ROR/CI is an eps-correction artifact; the
    axis range (global_hi) is still sized only from estimable points so one
    artifact CI can't blow up the shared x-axis."""
    threshold = MIN_EVENTS_FOR_ESTIMATE if min_n is None else min_n

    results = {}
    for label, col in ADULT_AGE_BRACKETS:
        df = compute_pt_breakdown(PRIMARY_DRUG, term_pts, col)
        _, qvals, _, _ = multipletests(df["pval"], alpha=ALPHA, method="fdr_bh")
        df["qval"] = qvals
        df["signal"] = [is_signal(df.loc[pt], df.loc[pt, "qval"]) for pt in df.index]
        results[label] = df

    common_row_order = None
    if union_min_n:
        qualifying_pts = set()
        for df in results.values():
            qualifying_pts |= set(df.index[df["a"] >= threshold])
        shown_masks = {label: df.index.isin(qualifying_pts) for label, df in results.items()}
        range_masks = {label: (df["estimable"].values & shown_masks[label]) for label, df in results.items()}
        # one shared row order (total reports across all three brackets,
        # descending) so the same term sits at the same height in every
        # panel and can be scanned left-to-right
        total_a = pd.Series(0, index=sorted(qualifying_pts), dtype=float)
        for df in results.values():
            total_a = total_a.add(df["a"].reindex(total_a.index, fill_value=0), fill_value=0)
        # ascending: sort_values() puts the smallest first, and since y=0 is
        # the bottom row (matplotlib default), the largest total ends up at
        # the top of the chart
        common_row_order = total_a.sort_values(ascending=True).index
    else:
        shown_masks = {label: (df["estimable"] & (df["a"] >= threshold)) for label, df in results.items()}
        range_masks = shown_masks

    estimable_ci_highs = [
        df.loc[range_masks[label], "ci_high"].max()
        for label, df in results.items() if range_masks[label].any()
    ]
    global_hi = max(estimable_ci_highs) if estimable_ci_highs else 10.0
    max_rows = max((int(np.asarray(shown_masks[label]).sum()) for label, _ in ADULT_AGE_BRACKETS), default=1)
    max_rows = max(max_rows, 1)

    fig, axes = plt.subplots(1, 3, figsize=PANEL_SIZES["FigS6B"], layout="constrained")
    for ax, (label, col) in zip(axes, ADULT_AGE_BRACKETS):
        df = results[label]
        show = df.loc[common_row_order] if common_row_order is not None else df[shown_masks[label]].sort_values("ror")

        if show.empty:
            ax.text(0.5, 0.5, f"no individual term reaches\nn ≥ {threshold} reports",
                    ha="center", va="center", transform=ax.transAxes,
                    color=INK, style="italic")
            ax.set_yticks([])
        else:
            y = np.arange(len(show))
            ax.errorbar(
                show["ror"], y,
                xerr=[show["ror"] - show["ci_low"], show["ci_high"] - show["ror"]],
                fmt="o", color=INK, ecolor=INK, elinewidth=0.8, capsize=2,
                markersize=3.5, zorder=3,
            )
            for yi, (_, r) in zip(y, show.iterrows()):
                star = " *" if r["signal"] else ""
                ax.annotate(f"n={int(r['a'])}{star}", (r["ci_high"], yi), xytext=(3, 0),
                            textcoords="offset points", va="center", color=INK)
            ax.set_yticks(y)
            ax.set_yticklabels([pretty(pt) for pt in show.index])
            ax.set_ylim(-0.7, max_rows - 0.3)

        ax.axvline(1, color=REFLINE, linestyle="--", linewidth=0.8, zorder=1)
        ax.set_xlim(0.05, global_hi * 4)
        ax.set_title(label)
        style_axes(ax, log_x=True)
        apply_ror_ticks(ax, log_x=True)

    fig.supxlabel("Reporting Odds Ratio")
    fig.suptitle(f"{phenotype_label} terms reported with lithium")
    savefig(fig, out_name)

    rows = []
    for label, df in results.items():
        d = df.reset_index().rename(columns={"index": "PT"})
        d.insert(0, "age_bracket", label)
        d.insert(0, "drug", PRIMARY_DRUG)
        rows.append(d)
    return pd.concat(rows, ignore_index=True)


# ----------------------------------------------------------------------------
# Run
# ----------------------------------------------------------------------------
if __name__ == "__main__":
    primary_sex_df = plot_primary_and_sex()          # Fig 5A
    pt_df = plot_children_pt_breakdown()             # Fig 5C
    drug_df = plot_drug_specificity()                # Fig 5D

    adult_df = plot_supplemental_adult_phenotype(    # Fig S6A
        STRUCTURAL_MYOCARDIAL_PTS, "intrinsic myocardial disease", "S6A",
        "FigS6A_adult_myocardial_drug_specificity")
    adult_pt_df = plot_adult_phenotype_pt_breakdown(  # Fig S6B
        STRUCTURAL_MYOCARDIAL_PTS, "intrinsic myocardial disease", "S6B",
        "FigS6B_adult_myocardial_PT_breakdown", min_n=10, union_min_n=True)

    pd.concat([primary_sex_df, drug_df], ignore_index=True, sort=False).to_csv(
        os.path.join(OUT_DIR, "Fig5AD_stats.csv"), index=False)
    pt_df.to_csv(os.path.join(OUT_DIR, "Fig5C_PT_breakdown_stats.csv"), index=False)
    adult_df.to_csv(os.path.join(OUT_DIR, "FigS6A_adult_myocardial_stats.csv"), index=False)
    adult_pt_df.to_csv(os.path.join(OUT_DIR, "FigS6B_adult_myocardial_PT_breakdown_stats.csv"), index=False)

    print(f"\nFigure 5 / S6 panels + stats written to: {OUT_DIR}")
