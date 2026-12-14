# Virtual drug screen: simulates every drug in DrugsToSimulate.csv in the CM proliferation network model.
# Written by Kaitlyn Wintruba, adapted from Matlab code by Taylor Eggertsen and Ani Chandrabhatla
# Created: 07/04/2024
#
# Produces:
#   Fig 1C   - fold change in proliferation outputs for the 32 representative drugs
#   Fig S1A  - fold change in all network nodes for the 32 representative drugs
#   Fig S1B  - DNA replication dose response of lithium, sucralfate, and ellagic acid (stacked)
#   drugResponseOutspecFC.csv / drugResponseAllNodesFC.txt (tables; the latter is loaded into
#   Cytoscape, model/CMProliferationNetwork_DrugTargetsAgonism.cys, for Fig 1B)
#   drugResponseAllNodesCiA.txt - change in activity (drug - no drug) of every node for every drug;
#   loaded into Cytoscape, model/CMProliferationNetwork_DrugResponseCiA.cys, for Fig S2 (ellagic acid)
#
# Prerequisite: model/tempDrugODE.py and model/tempDrugODE_params.py (run model/modifyDrugODEs.py)

from plot_style import MIN_FONT_SIZE, despine, new_panel  # also sets Arial, 7 pt, final panel sizes
import matplotlib.pyplot as plt
import matplotlib.transforms as mtransforms
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

from drug_simulation import DrugModel, OUT_DIR, fold_change_cmap

OUT = OUT_DIR / 'fig1_SF1'
OUT.mkdir(parents=True, exist_ok=True)

OUTSPECS = ['DNAreplication', 'Polyploid', 'Mitosis', 'Binucleation', 'Cytokinesis']
OUTSPEC_LABELS = ['DNA Replication', 'Polyploid', 'Mitosis', 'Binucleation', 'Cytokinesis']

# Representative drug for each unique target-action combination -> plot label, listed in the
# heatmap order (hierarchical clustering of the output fold changes, done in MATLAB).
# (#) = number of drugs sharing that target-action combination; * = FDA approved.
CLUSTER_ORDER = {
    'Alsterpaullone': 'alsterpaullone (2)  ',
    'Volasertib': 'volasertib  ',
    'Acetylsalicylic acid': 'acetylsalicylic acid *',
    'Arsenic trioxide': 'arsenic trioxide *',
    'Fostamatinib': 'fostamatinib *',
    'Caffeine': 'caffeine *',
    'Abemaciclib': 'abemaciclib (5) *',
    'Trilaciclib': 'trilaciclib *',
    'Capivasertib': 'capivasertib (2) *',
    'Alpelisib': 'alpelisib (7) *',
    'Brigatinib': 'brigatinib *',
    'Adagrasib': 'adagrasib (2) *',
    'BMS-754807': 'linsitinib (3)  ',
    'Afatinib': 'afatinib (4) *',
    'Erdafitinib': 'erdafitinib (14) *',
    'Pentosan polysulfate': 'pentosan polysulfate *',
    'Botulinum toxin type A': 'botulinum toxin type A *',
    'Alisertib': 'alisertib  ',
    'Doconexent': 'nadroparin (2)  ',
    'Binimetinib': 'binimetinib (5) *',
    'Purvalanol': 'purvalanol (2)  ',
    'Alvocidib': 'alvocidib (5)  ',
    'Adavosertib': 'adavosertib   ',
    'LY-2608204': 'prexasertib (3)  ',
    'Ceralasertib': 'ceralasertib  ',
    'TAK-901': 'TAK-901  ',
    'Belumosudil': 'belumosudil (4) *',
    'Lithium cation': 'lithium (2) *',
    'Sucralfate': 'sucralfate *',
    'Palifermin': 'palifermin *',
    'Mecasermin': 'mecasermin (3) *',
    'Ellagic acid': 'ellagic acid  ',
}

# Pseudo-input nodes left out of the all-node heatmap (Fig S1A)
PSEUDO_INPUTS = ['inputAurB', 'inputAurkABora', 'inputBub1', 'inputHIPK2', 'inputIGF1', 'inputMst1',
                 'inputNrg1', 'inputOxygen', 'inputPKA', 'inputPRC1', 'inputRho', 'inputSMAD3',
                 'TT10Drug', 'inputTT10Drug']

# Fig S1B dose-response drugs
# DrugBank name -> (title drug, title target, action) for the 'drug -> / -| target' titles
DOSE_RESPONSE_DRUGS = {'Lithium cation': ('lithium', 'GSK3β', 'inhibit'),
                       'Sucralfate': ('sucralfate', 'FGF2', 'activate'),
                       'Ellagic acid': ('ellagic acid', 'PKA', 'inhibit')}
DOSE_RESPONSE_NODE = 'DNAreplication'  # Fig S1B shows DNA replication only
DOSE_RANGE = np.linspace(0, 1, 101)  # step 0.01 for smooth curves

model = DrugModel()
species = list(model.species)
drugs = model.drugs

# %% Simulate every drug at a saturating weight (w = 1)
#    fold change = drug / no drug; change in activity (CiA) = drug - no drug
y_drug = np.array([model.simulate(i, 1) for i in range(len(drugs))])
fc_all = pd.DataFrame(np.abs(y_drug / model.y_base), index=drugs['Drug'], columns=species)
cia_all = pd.DataFrame(y_drug - model.y_base, index=drugs['Drug'], columns=species)

# Keep the first drug for each unique (agonist target, antagonist target) combination
unique = drugs.drop_duplicates(subset=['AgonistTarget', 'AntagonistTarget'], keep='first')['Drug']
fc_unique = fc_all.loc[unique]
fc_out = fc_unique[OUTSPECS].set_axis(OUTSPEC_LABELS, axis=1)

fc_out.to_csv(OUT / 'drugResponseOutspecFC.csv')
fc_all.T.to_csv(OUT / 'drugResponseAllNodesFC.txt')
cia_all.T.to_csv(OUT / 'drugResponseAllNodesCiA.txt')

# Reorder into clustered format
fc_out_ordered = fc_out.loc[list(CLUSTER_ORDER)]
fc_nodes_ordered = fc_unique.loc[list(CLUSTER_ORDER)].drop(columns=PSEUDO_INPUTS)
labels = list(CLUSTER_ORDER.values())
cmap = fold_change_cmap()

# %% Fig 1C: heatmap, y = drugs, x = proliferation outputs
fig, ax = new_panel('Fig1C')
im = ax.imshow(fc_out_ordered.values, vmin=0, vmax=2, cmap=cmap, aspect='auto', interpolation='nearest')
ax.set_ylabel('Representative Drugs')
ax.set_xlabel('Proliferation Outputs')
ax.set_yticks(np.arange(len(labels)))
ax.set_yticklabels(labels)
ax.set_xticks(np.arange(len(OUTSPEC_LABELS)))
ax.set_xticklabels(OUTSPEC_LABELS, rotation=90)
cb = fig.colorbar(im, ax=ax)
cb.set_label('Fold Change (Drug/No Drug)', rotation=90)
fig.savefig(OUT / 'Fig1C_drug_screen_outputs_heatmap.svg')
plt.close(fig)

# %% Fig S1A: heatmap, y = network nodes, x = drugs
fig, ax = new_panel('FigS1A')
im = ax.imshow(fc_nodes_ordered.values.T, vmin=0, vmax=2, cmap=cmap, aspect='auto',
               interpolation='nearest')
ax.set_xlabel('Representative Drugs')
ax.set_ylabel('Network Nodes')
ax.set_xticks(np.arange(len(labels)))
ax.set_xticklabels(labels, rotation=90, fontsize=MIN_FONT_SIZE)  # 32 columns: 6 pt so labels don't overlap
ax.set_yticks(np.arange(fc_nodes_ordered.shape[1]))
ax.set_yticklabels(fc_nodes_ordered.columns, fontsize=MIN_FONT_SIZE)  # 72 rows: 6 pt so labels don't overlap
cb = fig.colorbar(im, ax=ax, aspect=70)  # full-height, thin colorbar
cb.set_label('Fold Change (Drug/No Drug)', rotation=90)
fig.savefig(OUT / 'FigS1A_drug_screen_all_nodes_heatmap.svg')
plt.close(fig)

# %% Fig S1B: DNA replication dose response for selected drugs, stacked in one panel
node_idx = model.species_index(DOSE_RESPONSE_NODE)


def drug_target_title(fig, ax, drug, target, action):
    """Title 'drug -> target' (activation) or 'drug -| target' (inhibition), with the arrow drawn
    as lines so it stays in Arial-only text (Arial has no inhibition glyph)."""
    gap = 9  # points from the title center to each word
    ax.annotate(drug, (0.5, 1), xycoords='axes fraction', xytext=(-gap, 4), textcoords='offset points',
                ha='right', va='bottom')
    ax.annotate(target, (0.5, 1), xycoords='axes fraction', xytext=(gap, 4), textcoords='offset points',
                ha='left', va='bottom')
    # points -> display, anchored at the top center of the axes
    pts = (mtransforms.Affine2D().scale(1 / 72) + fig.dpi_scale_trans
           + mtransforms.ScaledTranslation(0.5, 1, ax.transAxes))
    y = 6.5  # arrow height in points (middle of the text)
    ax.add_line(Line2D([-6, 6], [y, y], color='k', lw=0.8, transform=pts, clip_on=False))
    if action == 'inhibit':  # flat bar
        ax.add_line(Line2D([6, 6], [y - 3, y + 3], color='k', lw=0.8, transform=pts, clip_on=False))
    else:  # arrowhead
        ax.add_line(Line2D([3, 6, 3], [y - 2.2, y, y + 2.2], color='k', lw=0.8, transform=pts,
                           clip_on=False, solid_joinstyle='miter'))


fig, axes = new_panel('FigS1B', nrows=len(DOSE_RESPONSE_DRUGS))
fig.get_layout_engine().set(hspace=0.14)  # space between the stacked plots (room for the drug-target titles)
for ax, (name, (drug, target, action)) in zip(axes, DOSE_RESPONSE_DRUGS.items()):
    i = model.drug_index(name)
    response = [model.simulate(i, w)[node_idx] for w in DOSE_RANGE]
    ax.plot(DOSE_RANGE, response, color='k')
    ax.set_xlim(0, 1)
    ax.set_ylim(bottom=0)
    ax.set_xticks([0, 0.5, 1])
    ax.set_box_aspect(0.62)  # height / width: keeps the curves from looking stretched in the wide panel
    ax.set_ylabel('DNA Replication')
    drug_target_title(fig, ax, drug, target, action)
    despine(ax)
axes[-1].set_xlabel('Drug Weight')
fig.savefig(OUT / 'FigS1B_dose_response.svg')
plt.close(fig)

print(f'Figure 1 / S1 panels written to {OUT}')
