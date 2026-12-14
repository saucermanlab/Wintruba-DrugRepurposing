# Pairwise drug-combination screen in the network model.
# Written by Kaitlyn Wintruba
#
# Every pair of the 32 representative drugs (one per unique drug target-action combination, as in
# Fig 1C) is simulated with both drugs at full weight (w = 1) and compared with each drug alone.
#
# Produces:
#   Fig S1C - combinations whose proliferation output exceeds the better of the two drugs alone,
#            for DNA replication, binucleation, and polyploidy (open circles: each drug alone;
#            filled circle: the combination; line: gain over the better single drug)
#   FigS1C_pairwise_drug_screen.csv - every pair x output (activities with A, B, A + B)
#
# Pairs shown: for each output, the 3 pairs with the largest gain over the better single drug.
# "GF agonist" = growth-factor agonist: sucralfate, palifermin and mecasermin give (nearly) the
# same results in every pair, so they are shown once, using the sucralfate simulation.

from itertools import combinations
from pathlib import Path

from plot_style import despine, new_panel  # also sets Arial, 7 pt, final panel sizes
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import pandas as pd

from drug_simulation import DrugModel

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'outputs' / 'fig1_SF1'
OUT.mkdir(parents=True, exist_ok=True)

WEIGHT = 1
OUTPUTS = ['DNAreplication', 'Polyploid', 'Mitosis', 'Binucleation', 'Cytokinesis']
# 32 representative drugs (DrugBank name -> label), Fig 1C order
DRUGS = {
    'Alsterpaullone': 'alsterpaullone', 'Volasertib': 'volasertib',
    'Acetylsalicylic acid': 'acetylsalicylic acid', 'Arsenic trioxide': 'arsenic trioxide',
    'Fostamatinib': 'fostamatinib', 'Caffeine': 'caffeine', 'Abemaciclib': 'abemaciclib',
    'Trilaciclib': 'trilaciclib', 'Capivasertib': 'capivasertib', 'Alpelisib': 'alpelisib',
    'Brigatinib': 'brigatinib', 'Adagrasib': 'adagrasib', 'BMS-754807': 'linsitinib',
    'Afatinib': 'afatinib', 'Erdafitinib': 'erdafitinib', 'Pentosan polysulfate': 'pentosan polysulfate',
    'Botulinum toxin type A': 'botulinum toxin type A', 'Alisertib': 'alisertib',
    'Doconexent': 'nadroparin', 'Binimetinib': 'binimetinib', 'Purvalanol': 'purvalanol',
    'Alvocidib': 'alvocidib', 'Adavosertib': 'adavosertib', 'LY-2608204': 'prexasertib',
    'Ceralasertib': 'ceralasertib', 'TAK-901': 'TAK-901', 'Belumosudil': 'belumosudil',
    'Lithium cation': 'lithium', 'Sucralfate': 'sucralfate', 'Palifermin': 'palifermin',
    'Mecasermin': 'mecasermin', 'Ellagic acid': 'ellagic acid',
}
GF = 'Sucralfate'
# (section title, model output, [(drug A, drug B), ...]) in the order shown
SECTIONS = [
    ('DNA Replication', 'DNAreplication',
     [('Lithium cation', GF), ('Adagrasib', GF), ('Ceralasertib', GF)]),
    ('Binucleation', 'Binucleation',
     [('Belumosudil', 'Ellagic acid'), ('TAK-901', 'Ellagic acid'), ('Belumosudil', GF)]),
    ('Polyploid', 'Polyploid',
     [('Alsterpaullone', 'Ellagic acid'), ('Volasertib', 'Ellagic acid'), ('Alsterpaullone', GF)]),
]


def label(name):
    return 'GF agonist' if name == GF else DRUGS[name]


# %% Screen: every pair at full weight
model = DrugModel()
out_k = [model.species_index(o) for o in OUTPUTS]
idx = {n: model.drug_index(n) for n in DRUGS}
single = {n: model.simulate(idx[n], WEIGHT)[out_k] for n in DRUGS}
rows = []
for a, b in combinations(DRUGS, 2):
    y_ab = model.simulate_combination([idx[a], idx[b]], [WEIGHT, WEIGHT])[out_k]
    for j, o in enumerate(OUTPUTS):
        ya, yb = single[a][j], single[b][j]
        rows.append({'drug_A': DRUGS[a], 'drug_B': DRUGS[b], 'output': o, 'y_A': ya, 'y_B': yb,
                     'y_AB': y_ab[j], 'gain_over_best_single': y_ab[j] - max(ya, yb)})
screen = pd.DataFrame(rows)
screen.to_csv(OUT / 'FigS1C_pairwise_drug_screen.csv', index=False)
key = screen.set_index(['drug_A', 'drug_B', 'output'])

# %% Fig S1C: one section per output
fig, axes = new_panel('FigS1C', nrows=len(SECTIONS), sharex=True,
                      gridspec_kw={'height_ratios': [len(p) for _, _, p in SECTIONS]})
for ax, (title, output, pairs) in zip(axes, SECTIONS):
    for row, (a, b) in enumerate(pairs):
        r = key.loc[(DRUGS[a], DRUGS[b], output)]
        y = -row
        best = max(r['y_A'], r['y_B'])
        ax.plot([best, r['y_AB']], [y, y], color='black', lw=1, zorder=1)
        ax.scatter([r['y_A'], r['y_B']], [y, y], s=18, facecolors='white', edgecolors='black',
                   linewidths=0.8, zorder=2)
        ax.scatter([r['y_AB']], [y], s=22, color='black', zorder=3)
        ax.annotate(f"{r['y_AB']:.2f}", (r['y_AB'], y), xytext=(5, 0), textcoords='offset points',
                    va='center', ha='left')
    # pair names on 2 lines (narrow panel)
    ax.set_yticks([-k for k in range(len(pairs))], [f'{label(a)} +\n{label(b)}' for a, b in pairs])
    ax.set_ylim(-len(pairs) + 0.4, 0.6)
    ax.set_ylabel(title)  # output name as vertical text left of the pair names
    ax.tick_params(axis='y', length=0)
    despine(ax)
    ax.spines['left'].set_visible(False)
    ax.axvline(0, color='black', lw=0.6, zorder=0)
for ax in axes[:-1]:
    ax.tick_params(axis='x', length=0)
    ax.spines['bottom'].set_visible(False)
axes[-1].set_xlim(-0.02, 1.0)
axes[-1].set_xticks([0, 0.25, 0.5, 0.75, 1], ['0', '0.25', '0.5', '0.75', '1'])
axes[-1].set_xlabel('Normalized Activity')
fig.align_ylabels(axes)
axes[0].set_title(' ')  # blank title: keeps room at the top for the panel letter
handles = [Line2D([], [], marker='o', ls='none', markersize=4.2, markerfacecolor='white',
                  markeredgecolor='black', markeredgewidth=0.8, label='each drug alone'),
           Line2D([], [], marker='o', ls='none', markersize=4.6, color='black', label='combination')]
fig.legend(handles=handles, loc='outside lower center', ncols=2, frameon=False, handletextpad=0.3,
           columnspacing=1.5)
fig.savefig(OUT / 'FigS1C_pairwise_drug_combinations.svg')
plt.close(fig)

for title, output, pairs in SECTIONS:
    print(f'\n{title}')
    for a, b in pairs:
        r = key.loc[(DRUGS[a], DRUGS[b], output)]
        print(f"  {label(a)} + {label(b)}: alone {r['y_A']:.3f} / {r['y_B']:.3f}, combination "
              f"{r['y_AB']:.3f} (gain {r['gain_over_best_single']:+.3f})")
print(f'\nFigure S1C panel + screen ({len(screen) // len(OUTPUTS)} pairs) written to {OUT}')
