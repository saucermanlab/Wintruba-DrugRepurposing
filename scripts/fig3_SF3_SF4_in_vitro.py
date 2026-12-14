# In vitro GSK3B inhibitor +/- CDK4/6 inhibitor and lithium dose experiments (Exp 30 and 32).
# Written by Kaitlyn Wintruba
# Created: 07/17/2025
#
# Produces:
#   Fig 3F  - % CMs Ki67+        (GSK3B inhibitors +/- palbociclib)
#   Fig 3H  - % CMs Cyclin D1+   (GSK3B inhibitors +/- palbociclib)
#   Fig S4A - DAPI integrated intensity vs Ki67 (one representative Exp 30 well per GSK3B inhibitor
#             +/- palbociclib)
#   Fig S4B - % multinucleated   (GSK3B inhibitors +/- palbociclib)
#   Fig S3C - % CMs Ki67+        (lithium 1-1000 uM)
#   Fig S3D - % CMs Cyclin D1+   (lithium 1-1000 uM)
#   Fig S3E - % multinucleated   (lithium 1-1000 uM)
#   Fig3_SF3_SF4_stats.txt       (two-way ANOVA + Tukey HSD for every panel; the #, ‡, * symbols on
#                                 the plots are drawn from these Tukey p-values)
#
# Inputs: data/in_vitro/Exp30_32p1_Image.csv (per-well summary from CellProfiler)
#         data/in_vitro/Exp30_CM_Nuclei_merged_DAPI_Ki67.csv (per-nucleus CellProfiler output, Exp 30;
#         DAPI and Ki67 columns only)

import contextlib
from pathlib import Path

from plot_style import add_condition_rows, despine, new_panel, plus_minus_rows  # also sets Arial, 7 pt, final sizes
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
import statsmodels.api as sm
from statsmodels.formula.api import ols
from statsmodels.stats.multicomp import pairwise_tukeyhsd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data' / 'in_vitro'
OUT = ROOT / 'outputs' / 'fig3_SF3_SF4'
OUT.mkdir(parents=True, exist_ok=True)

EXPERIMENTS = {
    'GSK3B_inhibitors': {
        'treatments': ['DMSO', 'palbociclib', 'lithium-10', 'lithium + palbociclib',
                       'tideglusib', 'tideglusib + palbociclib', 'CHIR', 'CHIR + palbociclib'],
        # two rows of x labels: GSK3B inhibitor (drug name centered under each -/+ pair) / CDK4 inhibitor
        'rows': [[(0, '-'), (1, '-'), (2.5, 'lithium'), (4.5, 'tideglusib'), (6.5, 'CHIR')],
                 plus_minus_rows('-+-+-+-+')],
        'row_labels': ['GSK3β inh', 'CDK4 inh'],
        'panels': {'percent_Ki67_CM': 'Fig3F', 'percent_CyclinD1_CM': 'Fig3H', 'percent_binuc': 'FigS4B'},
        'titles': {'Fig3F': 'experiment', 'Fig3H': 'experiment'},
        # (symbol, bar it is drawn over, comparison group); drawn when Tukey p_adj < 0.05
        # '#' vs DMSO control; '‡' vs the respective GSK3B inhibitor alone (Fig 3 legend)
        'symbols': [('#', 'lithium-10', 'DMSO'), ('#', 'tideglusib', 'DMSO'), ('#', 'CHIR', 'DMSO'),
                    ('‡', 'lithium + palbociclib', 'lithium-10'),
                    ('‡', 'tideglusib + palbociclib', 'tideglusib'),
                    ('‡', 'CHIR + palbociclib', 'CHIR')],
    },
    'lithium_dose': {
        'treatments': ['DMSO', 'lithium-1', 'lithium-10', 'lithium-100', 'lithium-1000'],
        'rows': [[(0, 'DMSO'), (1, '1'), (2, '10'), (3, '100'), (4, '1000')],
                 [(2.5, 'lithium (µM)')]],
        'row_labels': None,
        # '*' vs DMSO control (Fig S3 legend)
        'symbols': [('*', f'lithium-{d}', 'DMSO') for d in (1, 10, 100, 1000)],
        'symbol_size': 10,  # pt, matches the Fig 2C asterisks
        'panels': {'percent_Ki67_CM': 'FigS3C', 'percent_CyclinD1_CM': 'FigS3D', 'percent_binuc': 'FigS3E'},
    },
}
METRICS = {
    'percent_Ki67_CM': ('% Cardiomyocytes\npositive for Ki67', 40, 'percentKi67'),
    'percent_CyclinD1_CM': ('% Cardiomyocytes\npositive for Cyclin D1', 40, 'percentCyclinD1'),
    'percent_binuc': ('% Multinucleated\nCardiomyocytes', 20, 'percentMultinucleated'),
}

all_data = pd.read_csv(DATA / 'Exp30_32p1_Image.csv')
all_data['Isolation'] = all_data['isolation'].astype('category')
markers = ['o', 's', 'D', '^', 'P', '*', 'X']


def run_stats(data, metric):
    print(f'\n===== {metric} =====')
    print(data.groupby(['treatment', 'Isolation'], observed=False)[metric].agg(['count', 'mean', 'std']))
    model = ols(f'{metric} ~ C(treatment) * C(Isolation)', data=data).fit()
    print('\nTwo-way ANOVA (treatment x isolation):')
    print(sm.stats.anova_lm(model, typ=2))
    d = data[['treatment', metric]].dropna()
    tukey = pairwise_tukeyhsd(endog=d[metric], groups=d['treatment'], alpha=0.05)
    print('\nTukey HSD (treatment):')
    print(tukey.summary())
    table = pd.DataFrame(tukey.summary().data[1:], columns=tukey.summary().data[0])
    return {frozenset((r['group1'], r['group2'])): float(r['p-adj']) for _, r in table.iterrows()}


def add_stat_symbols(ax, data, metric, summary, symbols, pvals, alpha=0.05, size=None):
    """Draw each symbol above its bar (above the highest point / error bar) when p_adj < alpha."""
    treatments = list(summary['treatment'])
    for symbol, bar, ref in symbols:
        if pvals.get(frozenset((bar, ref)), 1) >= alpha:
            continue
        x = treatments.index(bar)
        row = summary[summary['treatment'] == bar].iloc[0]
        top = max(data.loc[data['treatment'] == bar, metric].max(), row['mean'] + row['sem'])
        ax.annotate(symbol, (x, top), xytext=(0, 2), textcoords='offset points', ha='center', va='bottom',
                    fontsize=size)


def bar_plot(data, metric, exp, panel, fname, pvals):
    # Bars = mean of all wells; error bars = SEM; points = individual wells (marker = isolation)
    ylabel, ymax, _ = METRICS[metric]
    summary = data.groupby('treatment', observed=False)[metric].agg(['mean', 'sem']).reset_index()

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
                       color='black', alpha=0.6, label=iso, s=6, linewidths=0)

    ax.set_ylim(0, ymax)
    add_stat_symbols(ax, data, metric, summary, exp['symbols'], pvals, size=exp.get('symbol_size'))
    ax.set_ylabel(ylabel)
    ax.set_title(exp.get('titles', {}).get(panel, ''))
    ax.set_xlabel('')
    ax.set_xticks(np.arange(len(summary)))
    add_condition_rows(ax, exp['rows'], exp['row_labels'])
    despine(ax)
    fig.savefig(OUT / f'{fname}.svg')
    plt.close(fig)


with open(OUT / 'Fig3_SF3_SF4_stats.txt', 'w') as f:
    for exp_name, exp in EXPERIMENTS.items():
        data = all_data[all_data['treatment'].isin(exp['treatments'])].copy()
        data['treatment'] = pd.Categorical(data['treatment'], categories=exp['treatments'], ordered=True)
        for metric, panel in exp['panels'].items():
            with contextlib.redirect_stdout(f):
                print(f'\n\n########## {panel} ({exp_name}) ##########')
                pvals = run_stats(data, metric)
            bar_plot(data, metric, exp, panel, f'{panel}_{exp_name}_{METRICS[metric][2]}_BarPlot', pvals)

# %% Fig S4A: DAPI vs Ki67 for one representative Exp 30 well per condition
# Exp 30 gates (set per experiment): DNA content 2c/3c/4c at integrated DAPI 24 and 30; Ki67+ at
# mean Ki67 0.019 (triangle threshold).
S4A_WELLS = [('lithium', 33), ('tideglusib', 37), ('CHIR', 16),                       # CellProfiler ImageNumber
             ('lithium\n+ palbociclib', 6), ('tideglusib\n+ palbociclib', 46), ('CHIR\n+ palbociclib', 27)]
EXP30_DAPI_3C, EXP30_DAPI_4C, EXP30_KI67_THRESHOLD = 24, 30, np.log10(0.019)
nuclei = pd.read_csv(DATA / 'Exp30_CM_Nuclei_merged_DAPI_Ki67.csv')
fig, axes = new_panel('FigS4A', nrows=2, ncols=3, sharex=True, sharey=True)
for ax, (label, image) in zip(axes.flat, S4A_WELLS):
    well = nuclei[nuclei['ImageNumber'] == image]
    ax.scatter(well['Intensity_IntegratedIntensity_DAPI'], np.log10(well['Intensity_MeanIntensity_Ki67'] + 1e-6),
               c='black', s=4, alpha=0.3, linewidths=0)
    ax.axvline(EXP30_DAPI_3C, color='blue', linewidth=0.8)
    ax.axvline(EXP30_DAPI_4C, color='blue', linewidth=0.8)
    ax.axhline(EXP30_KI67_THRESHOLD, color='red', linewidth=0.8)
    ax.text(0.03, 0.97, label, transform=ax.transAxes, ha='left', va='top', linespacing=1.0)
    ax.set_xlim(0, 54)
    ax.set_ylim(-2, -1)
    ax.set_xticks([0, 25, 50])
    ax.set_yticks([-2.0, -1.5, -1.0])
xlab = fig.supxlabel('DAPI Integrated Intensity')
ylab = fig.supylabel('log(Ki67 Mean Intensity)')
# center the shared axis labels on the grid of plots (not on the whole panel), then freeze the layout
fig.canvas.draw()
boxes = [ax.get_position() for ax in axes.flat]
xlab.set_x((min(b.x0 for b in boxes) + max(b.x1 for b in boxes)) / 2)
ylab.set_y((min(b.y0 for b in boxes) + max(b.y1 for b in boxes)) / 2)
# and place them just outside the tick labels (3 pt gap) instead of at the panel edge
renderer = fig.canvas.get_renderer()
inv = fig.transFigure.inverted()
gap = 3 / 72 * fig.dpi
tick_bottom = min(t.get_window_extent(renderer).y0 for ax in axes[-1] for t in ax.get_xticklabels() if t.get_text())
tick_left = min(t.get_window_extent(renderer).x0 for ax in axes[:, 0] for t in ax.get_yticklabels() if t.get_text())
xlab.set_y(inv.transform((0, tick_bottom - gap))[1]); xlab.set_va('top')
ylab.set_x(inv.transform((tick_left - gap, 0))[0]); ylab.set_ha('right')
fig.set_layout_engine('none')
fig.savefig(OUT / 'FigS4A_GSK3B_inhibitors_ScatterPlots.svg')
plt.close(fig)

print(f'Figure 3F,H / S3C-E / S4A,B panels written to {OUT}')
