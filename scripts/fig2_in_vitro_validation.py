# In vitro validation of lithium, sucralfate, and ellagic acid in neonatal rat cardiomyocytes.
# Written by Kaitlyn Wintruba
# Created: 07/17/2025
#
# Produces:
#   Fig 2C - % cardiomyocytes positive for Ki67 (cell cycle activity)
#   Fig 2D - DAPI integrated intensity vs. Ki67 mean intensity (representative DMSO and lithium wells,
#            stacked DMSO over lithium in one tall panel)
#   Fig 2E - % multinucleated cardiomyocytes (multinucleation)
#   Fig2_stats.txt (two-way ANOVA + Dunnett vs DMSO; significance bars on 2C/2E come from this)
#
# Inputs: data/in_vitro/Exp9and10_Image.csv (per-well summary from CellProfiler)
#         data/in_vitro/Exp_9_10_CM_Nuclei_merged.csv (per-nucleus CellProfiler output)

import contextlib
from pathlib import Path

from plot_style import despine, new_panel  # also sets Arial, 7 pt, final panel sizes
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
import statsmodels.api as sm
from scipy import stats
from statsmodels.formula.api import ols

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data' / 'in_vitro'
OUT = ROOT / 'outputs' / 'fig2'
OUT.mkdir(parents=True, exist_ok=True)

TREATMENTS = ['DMSO', 'lithium', 'sucralfate', 'ellagic acid']  # order shown in Fig 2
# (panel, file, metric, y label, title)
PANELS = [('Fig2C', 'Fig2C_percentKi67_BarPlot', 'percent_Ki67_CM', '% Cardiomyocytes\npositive for Ki67',
           'cell cycle activity'),
          ('Fig2E', 'Fig2E_percentMultinucleated_BarPlot', 'percent_binuc', '% Multinucleated\nCardiomyocytes',
           'multinucleation')]

# Representative wells for the bivariate plots (CellProfiler ImageNumber)
SCATTER_IMAGES = {'DMSO': 23, 'lithium': 33}
# Gates: DNA content (2C/3C/4C) on integrated DAPI; Ki67+ on log10 mean Ki67 (triangle threshold)
DAPI_3C, DAPI_4C = 25, 31
KI67_THRESHOLD = np.log10(0.031)

data = pd.read_csv(DATA / 'Exp9and10_Image.csv')
data['Isolation'] = data['isolation'].astype('category')
data['treatment'] = pd.Categorical(data['treatment'], categories=TREATMENTS, ordered=True)

pd.set_option('display.width', 200)
pd.set_option('display.max_columns', 20)
markers = ['o', 's', 'D', '^', 'P', '*', 'X']
STAR_SIZE = 10  # pt, significance asterisks (larger than the 7 pt text so they read clearly)


def add_significance_bars(ax, summary, metric, dunnett, control='DMSO'):
    """Line from control to each significant treatment with a '*' above (stacked if several)."""
    treatments = list(summary['treatment'])
    sig = [t for t in treatments if t in dunnett.index and dunnett.loc[t, 'p_adj (Dunnett)'] < 0.05]
    if not sig:
        return
    ymax = max(data[metric].max(), (summary['mean'] + summary['sem']).max())
    step = 0.13 * ymax  # vertical spacing between stacked significance bars
    x0 = treatments.index(control)
    for k, trt in enumerate(sorted(sig, key=treatments.index)):
        y = ymax + step * (k + 0.6)
        x1 = treatments.index(trt)
        ax.plot([x0, x1], [y, y], color='black', linewidth=0.6)
        # asterisk glyph sits high in its text box, so anchor its baseline just below the line
        ax.annotate('*', ((x0 + x1) / 2, y), xytext=(0, -0.5), textcoords='offset points',
                    ha='center', va='baseline', fontsize=STAR_SIZE)
    ax.set_ylim(0, ymax + step * (len(sig) + 1))


def bar_plot(panel, metric, ylabel, title, fname, dunnett):
    # Bars = mean of isolation means; error bars = SEM across isolations; points = individual wells
    iso_means = data.groupby(['treatment', 'Isolation'], observed=False)[metric].mean().reset_index()
    summary = iso_means.groupby('treatment', observed=False)[metric].agg(['mean', 'sem']).reset_index()

    fig, ax = new_panel(panel)
    sns.barplot(data=summary, x='treatment', y='mean', color='lightgrey', ax=ax)
    for bar in ax.patches:
        bar.set_width(0.7)
    ax.errorbar(x=range(len(summary)), y=summary['mean'], yerr=summary['sem'],
                fmt='none', ecolor='black', elinewidth=0.8, capsize=2.5, capthick=0.8)

    rng = np.random.default_rng(42)
    for idx, iso in enumerate(data['Isolation'].unique()):
        subset = data[data['Isolation'] == iso]
        for x, trt in enumerate(summary['treatment']):
            y = subset.loc[subset['treatment'] == trt, metric].values
            ax.scatter(x + rng.normal(0, 0.08, size=len(y)), y, marker=markers[idx % len(markers)],
                       color='black', alpha=0.6, label=iso, s=8, linewidths=0)

    add_significance_bars(ax, summary, metric, dunnett)
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.set_xlabel('')
    # tilted so the four drug names fit at this panel width
    ax.set_xticks(range(len(TREATMENTS)), TREATMENTS, rotation=40, ha='right', rotation_mode='anchor')
    despine(ax)
    fig.savefig(OUT / f'{fname}.svg')
    plt.close(fig)


def dunnett_vs_control(model, control='DMSO'):
    """Dunnett's comparisons of each treatment vs control, using the fitted two-way ANOVA model
    (isolation as a blocking factor). Equivalent to R: multcomp::glht(aov(y ~ isolation + treatment),
    linfct = mcp(treatment = 'Dunnett')). P-values are adjusted with the multivariate t distribution
    of the correlated contrasts."""
    terms = [t for t in model.params.index if t.startswith('C(treatment')]
    est = model.params[terms].values
    cov = model.cov_params().loc[terms, terms].values
    se = np.sqrt(np.diag(cov))
    t = est / se
    mvt = stats.multivariate_t(loc=np.zeros(len(t)), shape=cov / np.outer(se, se), df=model.df_resid)
    p_adj = [1 - mvt.cdf(np.full(len(t), abs(ti)), lower_limit=np.full(len(t), -abs(ti)), random_state=0)
             for ti in t]
    names = [term.split('[T.')[1].rstrip(']') for term in terms]
    return pd.DataFrame({'diff vs ' + control: est, 'SE': se, 't': t, 'p_adj (Dunnett)': p_adj,
                         'significant (p<0.05)': np.array(p_adj) < 0.05}, index=names)


def run_stats(metric):
    print(f'\n===== {metric} =====')
    print(data.groupby(['Isolation', 'treatment'], observed=False)[metric].agg(['count', 'mean', 'std']))
    model = ols(f"{metric} ~ C(Isolation) + C(treatment, Treatment('DMSO'))", data=data).fit()
    print('\nTwo-way ANOVA (isolation + treatment):')
    print(sm.stats.anova_lm(model, typ=2))
    print("\nDunnett's test vs DMSO (from two-way ANOVA model):")
    dunnett = dunnett_vs_control(model)
    print(dunnett)
    return dunnett


# %% Fig 2C, 2E bar plots + stats
with open(OUT / 'Fig2_stats.txt', 'w') as f, contextlib.redirect_stdout(f):
    results = {metric: run_stats(metric) for _, _, metric, _, _ in PANELS}
for panel, fname, metric, ylabel, title in PANELS:
    bar_plot(panel, metric, ylabel, title, fname, results[metric])

# %% Fig 2D bivariate DNA content vs Ki67 plots (DMSO over lithium in one panel, shared x axis)
nuclei = pd.read_csv(DATA / 'Exp_9_10_CM_Nuclei_merged.csv',
                     usecols=['ImageNumber', 'Intensity_IntegratedIntensity_DAPI', 'Intensity_MeanIntensity_Ki67'])
QUADRANTS = ((11, 'G1', 'G0/2C'), (DAPI_3C + 0.5, 'S', '3C'), (DAPI_4C + 0.5, 'G2/M', 'G0/4C'))
fig, axes = new_panel('Fig2D', nrows=len(SCATTER_IMAGES), sharex=True)
fig.get_layout_engine().set(hspace=0.06)  # gap between the two scatter plots (room for the 'lithium' title)
for ax, (label, image) in zip(axes, SCATTER_IMAGES.items()):
    well = nuclei[nuclei['ImageNumber'] == image]
    ax.scatter(well['Intensity_IntegratedIntensity_DAPI'], np.log10(well['Intensity_MeanIntensity_Ki67'] + 1e-6),
               c='black', s=6, alpha=0.3, linewidths=0)
    ax.set_title(label)
    ax.set_ylabel('log(Ki67 Mean Intensity)')
    ax.set_xlim(10, 50)
    ax.set_ylim(-2.2, -0.8)
    ax.set_yticks([-2.0, -1.5, -1.0])
    ax.set_xticks([20, 40])
    ax.axvline(x=DAPI_3C, color='blue', linestyle='-', linewidth=0.8)
    ax.axvline(x=DAPI_4C, color='blue', linestyle='-', linewidth=0.8)
    ax.axhline(y=KI67_THRESHOLD, color='red', linestyle='-', linewidth=0.8)
    # Quadrant labels: Ki67+ (top) G1 / S / G2/M; Ki67- (bottom) G0/2C / 3C / G0/4C
    for x, top, bottom in QUADRANTS:
        ax.text(x, -0.82, top, ha='left', va='top')
        ax.text(x, -2.18, bottom, ha='left', va='bottom')
axes[-1].set_xlabel('DAPI Integrated Intensity')  # x axis shared: label only under the bottom plot
fig.savefig(OUT / 'Fig2D_DMSO_lithium_ScatterPlots.svg')
plt.close(fig)

print(f'Figure 2 panels written to {OUT}')
