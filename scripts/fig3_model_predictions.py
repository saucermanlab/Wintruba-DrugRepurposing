# Network model predictions for GSK3B inhibition (lithium) and CDK4 inhibition (palbociclib).
# Written by Kaitlyn Wintruba
#
# Produces:
#   Fig 3E - predicted DNA replication
#   Fig 3G - predicted CyclinD/CDK4 activity
# for control, palbociclib (w = 0.15), lithium (w = 1), and lithium + palbociclib (w = 1 / 0.15).
#
# Lithium uses the saturating weight used throughout the drug screen. The palbociclib weight (0.15)
# is sub-saturating so that CDK4 inhibition attenuates, rather than abolishes, lithium-induced
# activity, matching the experimental lithium + palbociclib response relative to DMSO (Fig 3F,H).
#
# Prerequisite: model/tempDrugODE.py and model/tempDrugODE_params.py (run model/modifyDrugODEs.py)

from plot_style import add_condition_rows, despine, new_panel, plus_minus_rows  # also sets Arial, 7 pt, final sizes
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter, MultipleLocator
import pandas as pd

from drug_simulation import DrugModel, OUT_DIR

OUT = OUT_DIR / 'fig3'
OUT.mkdir(parents=True, exist_ok=True)

PALBO_WEIGHT = 0.15
LITHIUM_WEIGHT = 1

model = DrugModel()
palbo = model.drug_index('palbociclib')
lithium = model.drug_index('Lithium cation')

conditions = {
    'control': model.y_base,
    'palbociclib': model.simulate(palbo, PALBO_WEIGHT),
    'lithium': model.simulate(lithium, LITHIUM_WEIGHT),
    'lithium + palbociclib': model.simulate_combination([lithium, palbo], [LITHIUM_WEIGHT, PALBO_WEIGHT]),
}

# x labels: GSK3B inhibitor (top row) / CDK4 inhibitor (bottom row) as -/+
ROWS = [plus_minus_rows('--++'), plus_minus_rows('-+-+')]
ROW_LABELS = ['GSK3β inh', 'CDK4 inh']
# (panel, file, node, y label, y max, y tick interval, y tick label format)
panels = [('Fig3E', 'Fig3E_predicted_DNA_replication', 'DNAreplication', 'Predicted DNA Replication', 0.15, 0.05, '%.2f'),
          ('Fig3G', 'Fig3G_predicted_CyclinDCDK4', 'CyclinDCDK4', 'Predicted CyclinD/CDK4', 0.3, 0.1, '%.1f')]

table = {}
for panel, fname, node, ylabel, ymax, ystep, yfmt in panels:
    k = model.species_index(node)
    values = [y[k] for y in conditions.values()]
    table[node] = values

    fig, ax = new_panel(panel)
    ax.bar(range(len(values)), values, color='k', width=0.6)
    ax.set_xticks(range(len(values)))
    add_condition_rows(ax, ROWS, ROW_LABELS)
    ax.set_ylim(0, ymax)
    ax.yaxis.set_major_locator(MultipleLocator(ystep))
    ax.yaxis.set_major_formatter(FormatStrFormatter(yfmt))
    ax.set_ylabel(ylabel)
    ax.set_title('model')
    despine(ax)
    fig.savefig(OUT / f'{fname}.svg')
    plt.close(fig)

pd.DataFrame(table, index=list(conditions)).to_csv(OUT / 'Fig3EG_model_predictions.csv')
print(pd.DataFrame(table, index=list(conditions)))
print(f'Figure 3E,G panels written to {OUT}')
