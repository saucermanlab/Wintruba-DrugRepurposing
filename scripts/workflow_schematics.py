# Workflow schematics drawn in code so their text matches the plots (Arial, 7 pt, final size).
# Written by Kaitlyn Wintruba
#
# Produces (in each figure's output folder):
#   Fig1A - virtual drug screen pipeline (DrugBank -> drugs targeting the network -> ...)
#   Fig2A - in vitro experiment timeline
#   Fig3C - mechanistic subnetwork Venn diagram
#   Fig4A - in vivo experiment timeline
#   Fig5B - AEMS / AERSMine report filtering
# Icons (DrugBank logo, embryo, database) are not drawn; space is left for them, and they are added
# in Inkscape. Coordinates below are in inches from the bottom-left corner of each panel.

from pathlib import Path

from plot_style import FONT_SIZE, PANEL_PAD, PANEL_SIZES  # also sets Arial / 7 pt / transparent
import matplotlib.pyplot as plt
from matplotlib.patches import Circle

ROOT = Path(__file__).resolve().parents[1]
OUT_DIRS = {'Fig1A': 'fig1_SF1', 'Fig2A': 'fig2', 'Fig3C': 'fig3', 'Fig4A': 'fig4', 'Fig5B': 'fig5_SF6'}

LW = 0.8          # line width (pt), same as the plot gate lines
ARROW = dict(arrowstyle='-|>', lw=LW, color='black', shrinkA=0, shrinkB=0, mutation_scale=6)


def canvas(name):
    """Figure at the final panel size with one axes spanning it, in inch coordinates."""
    w, h = PANEL_SIZES[name]
    fig = plt.figure(figsize=(w, h))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, w)
    ax.set_ylim(0, h)
    ax.axis('off')
    return fig, ax, w, h


def arrow(ax, x0, y0, x1, y1):
    ax.annotate('', xy=(x1, y1), xytext=(x0, y0), arrowprops=ARROW)


def text_width(fig, ax, s):
    t = ax.text(0, 0, s, ha='left', va='center', linespacing=1.15)
    fig.canvas.draw()
    w = t.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi
    t.remove()
    return w


def flow(fig, ax, items, y, x_start, x_end):
    """Text blocks left to right joined by arrows, spread evenly between x_start and x_end.
    Returns the (left, right) x extent of each block."""
    widths = [text_width(fig, ax, s) for s in items]
    n_gaps = len(items) - 1
    gap = (x_end - x_start - sum(widths)) / n_gaps
    assert gap > 0.18, f'not enough room for arrows (gap {gap:.2f} in); shorten the text lines'
    x, extents = x_start, []
    for k, (s, w) in enumerate(zip(items, widths)):
        ax.text(x + w / 2, y, s, ha='center', va='center', linespacing=1.15)
        extents.append((x, x + w))
        if k < n_gaps:
            arrow(ax, x + w + 0.04, y, x + w + gap - 0.04, y)
        x += w + gap
    return extents


def save(fig, name):
    out = ROOT / 'outputs' / OUT_DIRS[name.split('_')[0]]
    out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / f'{name}.svg')
    plt.close(fig)


P = PANEL_PAD
LETTER_ROOM = 0.17  # in, blank space kept at the left for the 9 pt panel letter

# %% Fig 1A: virtual drug screen pipeline
# The first block's top line is left blank for the DrugBank logo (added when the figure is assembled),
# so the logo sits in line with the text: [logo] / 10,794 FDA approved & / investigational drugs.
fig, ax, w, h = canvas('Fig1A')
FIG1A_ITEMS = ['\n10,794 FDA approved &\ninvestigational drugs',
               '482 drugs\nwith target(s)\nin the network',
               '81 drugs with\ndrug action\nfor targets',
               '32 unique drug\ntarget-action\ncombinations']
flow(fig, ax, FIG1A_ITEMS, y=h / 2, x_start=LETTER_ROOM, x_end=w - P)
save(fig, 'Fig1A_drug_screen_pipeline')

# %% Fig 2A: in vitro timeline
fig, ax, w, h = canvas('Fig2A')
y = h - 0.22
s = w / 2.85  # positions below were laid out for a 2.85 in wide panel
ax.text(P, y, 'day', ha='left', va='center')
x_line0, x_line1 = 0.32, 1.95 * s
arrow(ax, x_line0, y, x_line1, y)
for x, day, label in ((0.5 * s, '-2', 'isolate\nNRCMs'), (1.07 * s, '0', 'drug\ntreatment'),
                      (1.62 * s, '2', 'fix &\nstain')):
    ax.plot([x, x], [y - 0.05, y + 0.05], color='black', lw=LW)
    ax.text(x, y - 0.09, day, ha='center', va='top')
    ax.text(x, y - 0.22, label, ha='center', va='top', linespacing=1.15)
ax.text(x_line1 + 0.05, y, 'high content\nimaging &\nsegmentation', ha='left', va='center', linespacing=1.15)
save(fig, 'Fig2A_in_vitro_timeline')

# %% Fig 3C: mechanistic subnetwork Venn diagram
fig, ax, w, h = canvas('Fig3C')
r, cy = 0.47, h - P - 0.47
cx_left, cx_right = w / 2 - 0.3, w / 2 + 0.3
ax.add_patch(Circle((cx_left, cy), r, facecolor='#f4b9b5', alpha=0.75, linewidth=0))   # light red
ax.add_patch(Circle((cx_right, cy), r, facecolor='#bfc4f2', alpha=0.75, linewidth=0))  # light blue
ax.text(cx_left - 0.12, cy, 'nodes\nchanged in\nresponse\nto drug\nsimulation', ha='center', va='center',
        linespacing=1.15)
ax.text(cx_right + 0.12, cy, 'node\nknock-\ndowns that\nchange drug\nactivity', ha='center', va='center',
        linespacing=1.15)
arrow(ax, w / 2, cy, w / 2, P + 0.13)
ax.text(w / 2, P, 'mechanistic subnetwork', ha='center', va='bottom')
save(fig, 'Fig3C_mechanistic_subnetwork_venn')

# %% Fig 4A: in vivo timeline (embryo icon goes to the right of "C57BL/6 mice")
fig, ax, w, h = canvas('Fig4A')
s = w / 1.75  # positions below were laid out for a 1.75 in wide panel
ax.text(0.55 * s, h - P, 'C57BL/6\nmice', ha='center', va='top', linespacing=1.15)
y = h - 0.42
ax.plot([P, w - P], [y, y], color='black', lw=LW)
for x, label in ((0.42 * s, 'E7.5\nlithium i.p.\n250 mg/kg'), (0.95 * s, 'EdU i.p.\n50 mg/kg'),
                 (1.48 * s, 'E13.5\nharvest\nhearts')):
    ax.plot([x, x], [y - 0.05, y + 0.05], color='black', lw=LW)
    ax.text(x, y - 0.08, label, ha='center', va='top', linespacing=1.15)
save(fig, 'Fig4A_in_vivo_timeline')

# %% Fig 5B: AEMS report filtering (database icon goes at the left)
fig, ax, w, h = canvas('Fig5B')
# Counts follow the Fig 5C / 5D filtering (outputs/fig5_SF6/Fig5AD_stats.csv, 'children all'):
#   children = a + b + c + d; congenital heart defect reports = a + c (90 CHD terms);
#   mood stabilizers = sum of a over lithium, valproic acid, carbamazepine, lamotrigine.
#   As for the n in Fig 5, a report is counted once per CHD term it lists.
flow(fig, ax, ["FDA's Adverse\nEvent Monitoring\nSystem (AEMS)\nanalyzed using\nAERSMine",
               '559,102\nreports for\nchildren',
               '17,565 reports\nwith congenital\nheart defects',
               '1,697 reports\nwith mood\nstabilizer drugs'],
     y=h / 2, x_start=0.38, x_end=w - P)
save(fig, 'Fig5B_AEMS_report_filtering')

print(f'Schematics written to the figure output folders (font size {FONT_SIZE} pt)')
