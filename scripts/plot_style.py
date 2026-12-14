# Shared matplotlib style for all figure scripts.
#   - Arial everywhere, text kept as editable text in SVG
#   - every panel is saved at its FINAL print size (PANEL_SIZES, inches) with 7 pt text, so panels
#     can be placed in the 7.25-in-wide figures at 100% scale (no resizing -> no font change)
#   - Science Advances figure guide: text >= 6 pt (MIN_FONT_SIZE), lines >= 0.28 pt (thinnest here
#     is 0.4 pt), sans-serif font
# Import this before creating any figure:  from plot_style import new_panel, ...
#
# Liberation Sans (metrically identical to Arial) is only a fallback for systems without Arial.

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.figure import Figure
from matplotlib.text import Text

FONT_SIZE = 7      # pt, all text
MIN_FONT_SIZE = 6  # pt
PANEL_PAD = 0.02   # in, hairline margin inside each panel (keeps text from touching the edge)
GAP = 0.08         # in, gap left between neighboring panel files in Inkscape

# Final panel sizes (width, height) in inches, for Science Advances full-width (two-column) figures:
# 7.25 in (18.4 cm) wide, at most 7.8 in deep. Panel widths (and heights) plus a GAP between
# neighboring panels add up to the page size, so panels are placed at 100% scale with a 0.08 in gap.
# Fonts stay at FONT_SIZE whatever the size. Layouts (non-code panels in brackets):
#   Fig 1  (7.25 x 4.45): A over [B network] | C                        3.875 + GAP + 3.295
#   Fig S1 (7.25 x 7.80): A | B over C                                  4.20 + GAP + 2.97 (B 4.40, C 3.32 tall)
#   Fig 2  (7.25 x 3.34): A over [B images] | C over E | D              2.77 + GAP + 1.95 + GAP + 2.37
#   Fig 3  (7.25 x 6.70): rows [A] | [B], E | F, G | H (2.32, 2.11, 2.11 tall) next to a column
#                         C over [D] over [I] 2.56 wide          1.90 + GAP + 2.63 + GAP + 2.56
#   Fig S3 (7.25 x 4.45): [A, B images] over C | D | E                  3 x 2.363 + 2 GAP
#   Fig S4 (7.25 x 2.80): A | B                                         4.49 + GAP + 2.68
#   Fig 4  (7.25 x 4.54): [A | B images] over [D images] | C over E    4.90 + 0.15 + 2.20 (C, E = 2.23)
#   Fig S5 (7.25 x 4.77): every analysed embryo with its outline (one panel)
#   Fig 5  (7.25 x 4.45): A over D | B over C                           2.625 + GAP + 4.545
#   Fig S6 (7.25 x 6.70): A over B                                      2.34 + GAP + 4.28
PANEL_SIZES = {
    'Fig1A': (3.875, 0.42),          # workflow schematics (workflow_schematics.py)
    'Fig2A': (2.77, 0.89),
    'Fig3C': (2.56, 1.5),
    'Fig4A': (1.955, 1.06),
    'Fig5B': (4.545, 0.78),
    'Fig1C': (3.295, 4.45),
    'FigS1A': (4.2, 7.8),
    'FigS1B': (2.97, 4.4),          # three stacked dose-response plots + legend
    'FigS1C': (2.97, 3.32),         # pairwise drug-combination dot plot
    'Fig2C': (1.95, 1.63),          # % Ki67+ (cell cycle activity)
    'Fig2D': (2.37, 3.34),          # DMSO over lithium scatter plots (spans the height of C + GAP + E)
    'Fig2E': (1.95, 1.63),          # % multinucleated (multinucleation)
    'Fig3E': (1.9, 2.11),            # 3E-H include a 'model' / 'experiment' title
    'Fig3F': (2.63, 2.11),
    'Fig3G': (1.9, 2.11),
    'Fig3H': (2.63, 2.11),
    'Fig4C': (2.20, 2.23),          # embryo area violin ('embryo size' title)
    'Fig4E': (2.20, 2.23),          # % EdU+ cardiomyocyte nuclei violin ('LV myocardium' title)
    'FigS5': (7.25, 4.77),          # all 30 embryos with their area outlines (2 groups x 2 rows of 8)
    'FigS3C': (2.363, 1.78),
    'FigS3D': (2.363, 1.78),
    'FigS3E': (2.363, 1.78),
    'FigS4A': (4.49, 2.8),          # 2 x 3 grid of DAPI vs Ki67 scatter plots
    'FigS4B': (2.68, 1.95),
    'Fig5A': (2.625, 2.06),
    'Fig5C': (4.545, 3.59),         # 4.45 page - B (0.78) - GAP
    'Fig5D': (2.625, 2.31),         # 4.45 page - A (2.06) - GAP; same plot width as 5A
    'FigS6A': (7.25, 2.34),
    'FigS6B': (7.25, 4.28),
}
PANEL_LABEL_SIZE = 9  # pt, bold capital panel letters (added when panels are assembled)

plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Liberation Sans', 'Helvetica', 'DejaVu Sans'],
    'mathtext.fontset': 'custom',
    'mathtext.rm': 'Arial',
    'mathtext.it': 'Arial:italic',
    'mathtext.bf': 'Arial:bold',
    'svg.fonttype': 'none',   # keep text as text in SVG
    'pdf.fonttype': 42,
    'ps.fonttype': 42,
    'font.size': FONT_SIZE,
    'axes.titlesize': FONT_SIZE,
    'axes.labelsize': FONT_SIZE,
    'xtick.labelsize': FONT_SIZE,
    'ytick.labelsize': FONT_SIZE,
    'legend.fontsize': FONT_SIZE,
    'legend.title_fontsize': FONT_SIZE,
    'figure.titlesize': FONT_SIZE,
    'figure.labelsize': FONT_SIZE,
    # line weights scaled for small, final-size panels
    'axes.linewidth': 0.6,
    'lines.linewidth': 1.0,
    'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
    'xtick.minor.width': 0.4, 'ytick.minor.width': 0.4,
    'xtick.major.size': 2.5, 'ytick.major.size': 2.5,
    'xtick.minor.size': 1.5, 'ytick.minor.size': 1.5,
    'xtick.major.pad': 2, 'ytick.major.pad': 2,
    'axes.labelpad': 2,
    'axes.titlepad': 3,
    # blank margin (inches) kept around the content of every panel, so neighboring panels
    # placed edge to edge in Inkscape have a small gap (~2 x PANEL_PAD) between them
    'figure.constrained_layout.h_pad': PANEL_PAD, 'figure.constrained_layout.w_pad': PANEL_PAD,
    'savefig.bbox': None,     # keep the exact canvas size (no tight cropping)
    'savefig.dpi': 600,       # heatmap images embedded in the SVG at 600 dpi (guide: >= 300 dpi)
    # transparent background (no figure or axes fill) in every saved SVG
    'figure.facecolor': 'none',
    'axes.facecolor': 'none',
    'savefig.facecolor': 'none',
    'savefig.transparent': True,
})


def new_panel(name, nrows=1, ncols=1, **kwargs):
    """Figure at the final size for `name` (see PANEL_SIZES), with constrained layout so all labels
    fit inside the canvas. Returns (fig, ax) like plt.subplots."""
    return plt.subplots(nrows, ncols, figsize=PANEL_SIZES[name], layout='constrained', **kwargs)


def despine(ax):
    """Remove the top and right outline of an axes."""
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)


# --- Minimum font size ------------------------------------------------------------------------
# matplotlib has no global minimum, so every figure is checked right before it is saved and any
# text (axis tick labels incl. colorbars, axis labels, titles, legends, annotations, ...) smaller
# than MIN_FONT_SIZE is raised to it.
def enforce_min_font_size(fig, min_size=MIN_FONT_SIZE):
    fig.canvas.draw()  # make sure every tick label exists before checking
    for ax in fig.axes:
        for axis in (ax.xaxis, ax.yaxis):
            for which, minor in (('major', False), ('minor', True)):
                labels = axis.get_ticklabels(minor=minor)
                if labels and min(t.get_fontsize() for t in labels) < min_size:
                    # set on the axis too, so tick labels created later also get it
                    ax.tick_params(axis='x' if axis is ax.xaxis else 'y', which=which, labelsize=min_size)
    for t in fig.findobj(Text):
        if t.get_fontsize() < min_size:
            t.set_fontsize(min_size)


_original_savefig = Figure.savefig


def _savefig_with_min_font(self, *args, **kwargs):
    enforce_min_font_size(self)
    return _original_savefig(self, *args, **kwargs)


Figure.savefig = _savefig_with_min_font


# --- Condition rows under bar plots -----------------------------------------------------------
def add_condition_rows(ax, rows, row_labels=None, first_offset=6, row_spacing=11, fontsize=FONT_SIZE):
    """Replace x tick labels with one or more rows of condition labels below the x axis.

    rows:       list of rows; each row is a list of (x position, text) in data coordinates.
    row_labels: optional label for each row, drawn left of the y axis (e.g. 'GSK3β inh').
    Offsets are in points below the axis, so spacing is the same in every figure.
    """
    ax.set_xticklabels([])
    row_labels = row_labels or [None] * len(rows)
    for r, (entries, label) in enumerate(zip(rows, row_labels)):
        dy = -(first_offset + r * row_spacing)
        for x, text in entries:
            ax.annotate(text, xy=(x, 0), xycoords=('data', 'axes fraction'), xytext=(0, dy),
                        textcoords='offset points', ha='center', va='top', fontsize=fontsize,
                        annotation_clip=False)
        if label:
            ax.annotate(label, xy=(0, 0), xycoords='axes fraction', xytext=(-6, dy),
                        textcoords='offset points', ha='right', va='top', fontsize=fontsize,
                        annotation_clip=False)


def plus_minus_rows(pattern):
    """'--++' style strings -> list of (x, '-'/'+') entries, one per bar."""
    return [(i, c) for i, c in enumerate(pattern)]
