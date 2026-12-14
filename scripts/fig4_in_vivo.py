# In vivo lithium exposure (lithium 250 mg/kg i.p. at E7.5; EdU 50 mg/kg i.p.; harvest at E13.5;
# timeline in Fig 4A).
# Written by Kaitlyn Wintruba
#
# Produces (outputs/fig4/):
#   Fig 4C - embryo size: embryo area, control vs lithium (one point per embryo)
#   Fig 4E - % cardiomyocyte (cTnT+) nuclei labeled with EdU in the LV myocardium
#            (one point per heart)
#   (Welch p shown on both plots)
#   Fig4_stats.txt - group summaries + Welch two-sample t-tests
#
# Inputs (data/in_vivo/):
#   embryo_areas.csv
#       one row per analysed embryo (its primary image): area of the segmented embryo in mm^2
#       (Plan Apo 1x, 6.926 um/px); litters pooled. Same embryos as Fig S5.
#   EdU_cardiomyocytes_LV_per_heart.csv
#       one row per heart: EdU+cTnT+ nuclei as % of cTnT+ nuclei in the LV free wall. Stitched
#       heart sections (20x, 0.325 um/px) -> Cellpose nuclei -> ilastik object classification of
#       cTnT and EdU; nuclei in tile-overlap bands counted once. Only nuclei inside 400 x 400 um
#       boxes placed on the LV free wall of each section are counted (n_boxes per heart; a nucleus
#       in two overlapping boxes counted once), so every section contributes the same kind of
#       tissue; all sections of a heart are pooled into one value. One lithium heart
#       (exp26_lithium_H14) is not included: its LV box held only compact myocardium.
#
# Style: violin + individual points + mean +/- SEM, saved at the final panel size
# (plot_style.PANEL_SIZES 'Fig4C' / 'Fig4E') with 7 pt Arial text, like the other code panels.

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.stats import sem, ttest_ind

from plot_style import PANEL_SIZES, despine

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data' / 'in_vivo'
OUT = ROOT / 'outputs' / 'fig4'
OUT.mkdir(parents=True, exist_ok=True)
ORDER = ['control', 'lithium']
AX_MARGINS = (0.50, 0.04, 0.24, 0.16)   # left, right, bottom, top (in): room for a two-line y label
TITLE_ROOM = 0.16                        # in, extra top margin for a panel title
AX_SIZE = (1.40, 1.45)                   # in, axes box (w, h), same in C and E; smaller than the
                                         # panel needs, so the axes + labels sit centred in it

def welch(df, ycol, label):
    c, l = (df.loc[df.treatment == t, ycol] for t in ORDER)
    r = ttest_ind(l, c, equal_var=False)
    ci = r.confidence_interval()
    return (f'{label}\n'
            f'  control  n={len(c)}  mean={c.mean():.2f}  SD={c.std(ddof=1):.2f}  SEM={sem(c):.2f}\n'
            f'  lithium  n={len(l)}  mean={l.mean():.2f}  SD={l.std(ddof=1):.2f}  SEM={sem(l):.2f}\n'
            f'  difference (lithium - control) = {l.mean() - c.mean():.2f} '
            f'(95% CI {ci.low:.2f} to {ci.high:.2f}; {100 * (l.mean() / c.mean() - 1):.1f}%)\n'
            f'  Welch two-sample t-test: t = {r.statistic:.3f}, df = {r.df:.1f}, p = {r.pvalue:.4f}\n'), r.pvalue


def violin(df, ycol, ylabel, name, xlabels, star=False, p=None, title=None):
    """Violin + per-sample points + mean +/- SEM at the final panel size; optional '*' bar when
    p < 0.05 (with the p value written next to the '*' when p is given) and optional title
    above it."""
    summary = df.groupby('treatment')[ycol].agg(['mean', sem]).reindex(ORDER).reset_index()
    # same axes box (AX_SIZE) in C and E so both plots are the same size, centred in the panel
    # together with its labels (AX_MARGINS; a title adds TITLE_ROOM above)
    w, h = PANEL_SIZES[name.split('_')[0]]
    aw, ah = AX_SIZE
    top = AX_MARGINS[3] + (TITLE_ROOM if title else 0)
    left = AX_MARGINS[0] + (w - AX_MARGINS[0] - AX_MARGINS[1] - aw) / 2
    bottom = AX_MARGINS[2] + (h - AX_MARGINS[2] - top - ah) / 2
    assert left >= AX_MARGINS[0] and bottom >= AX_MARGINS[2], 'AX_SIZE too big for the panel'
    fig, ax = plt.subplots(figsize=(w, h))
    fig.subplots_adjust(left=left / w, right=(left + aw) / w, bottom=bottom / h, top=(bottom + ah) / h)
    sns.violinplot(data=df, x='treatment', y=ycol, order=ORDER, inner=None, color='lightgray',
                   width=0.5, linewidth=0.6, ax=ax)
    for v in ax.collections:
        v.set_edgecolor('k')
        v.set_linewidth(0.6)
    sns.stripplot(data=df, x='treatment', y=ycol, order=ORDER, color='k', alpha=0.7, size=2.5,
                  jitter=True, ax=ax)
    for i, row in summary.iterrows():
        ax.hlines(row['mean'], i - 0.15, i + 0.15, colors='k', linewidth=1.2, zorder=5)
        ax.errorbar(i, row['mean'], yerr=row['sem'], color='k', capsize=2, capthick=1,
                    linewidth=1, zorder=5)
    ax.set_ylim(bottom=0)
    if star:
        top = ax.get_ylim()[1]
        ax.plot([0.1, 0.9], [top] * 2, color='k', linewidth=0.6, clip_on=False)
        ax.text(0.5, top, '*' if p is None else f'* p = {p:.3f}', ha='center', va='bottom')
    ax.set_xticks(range(len(ORDER)))
    ax.set_xticklabels(xlabels)
    ax.set_ylabel(ylabel)
    ax.set_xlabel('')
    if title:   # above the '*' bar
        ax.set_title(title, pad=14 if star else 4)
    despine(ax)
    fig.savefig(OUT / f'{name}.svg')
    plt.close(fig)


# --- Fig 4C: embryo area
emb = pd.read_csv(DATA / 'embryo_areas.csv')
emb['treatment'] = np.where(emb['group'].str.startswith('Li'), 'lithium', 'control')
txt_c, p_c = welch(emb, 'area_mm2', 'Fig 4C  embryo area (mm^2), one value per embryo')
np.random.seed(0)  # stripplot jitter
violin(emb, 'area_mm2', 'Area (mm²)', 'Fig4C_embryo_area', ORDER, star=p_c < 0.05, p=p_c,
       title='embryo size')

# --- Fig 4E: % cardiomyocyte nuclei labeled with EdU, LV myocardium (400 um LV free-wall boxes)
edu = pd.read_csv(DATA / 'EdU_cardiomyocytes_LV_per_heart.csv')
txt_e, p_e = welch(edu, 'pct_EdU_of_cTnT',
                   'Fig 4E  EdU+ cTnT+ nuclei (% of cTnT+ nuclei) in 400 x 400 um LV free-wall boxes, '
                   'one value per heart')
txt_e += (f'  sections: {edu.n_sections.sum()}, boxes: {edu.n_boxes.sum()}, '
          f'cTnT+ nuclei counted: {edu.n_cTnT_pos.sum():,}\n')
np.random.seed(0)
violin(edu, 'pct_EdU_of_cTnT', '% Cardiomyocyte Nuclei\nlabeled with EdU', 'Fig4E_EdU_cardiomyocytes',
       ORDER, star=p_e < 0.05, p=p_e, title='LV myocardium')

(OUT / 'Fig4_stats.txt').write_text(txt_c + '\n' + txt_e)
print(txt_c + '\n' + txt_e)
