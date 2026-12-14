# Fig S5: every analysed embryo with the outline its area (Fig 4C) was measured on.
# Written by Kaitlyn Wintruba
#
# Inputs (data/in_vivo/):
#   embryo_tiles.csv            one row per embryo: litter code, embryo, group, area (mm^2),
#                               pixel size of the tile (um), tile image
#   embryo_tiles/*.jpg          the embryo image cropped to the same window for every embryo
#                               (1640 x 1960 px at 6.93 um/px, shown at one scale), centred on
#                               the embryo; embryos imaged facing left are mirrored so all face right
#   embryo_tile_outlines.json   measured outline(s) per tile, tile px (x, y)
#   embryo_areas.csv            used to check that the areas are the ones in Fig 4C
# Litters: C1, C2 = control; L1-L3 = lithium (C1 paired with L1 + L2, C2 with L3).
#
# Output (outputs/figS5/): FigS5_embryo_area_overlays.svg at the final size
# (plot_style.PANEL_SIZES 'FigS5'); labels 6-7 pt Arial.

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image

from plot_style import FONT_SIZE, MIN_FONT_SIZE, PANEL_SIZES

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data' / 'in_vivo'
OUT = ROOT / 'outputs' / 'figS5'
OUT.mkdir(parents=True, exist_ok=True)
GROUPS = ['control', 'lithium']
COLS = 8
MARGIN = 0.05        # in, left / right
HEAD_H = 0.22        # in, group title row
SCALE_MM = 2
OUTLINE = '#39ff14'

tiles = pd.read_csv(DATA / 'embryo_tiles.csv')
outlines = json.loads((DATA / 'embryo_tile_outlines.json').read_text())
# the areas are the Fig 4C values (same embryos, same order of magnitude to 0.01 mm^2)
areas = pd.read_csv(DATA / 'embryo_areas.csv')
assert len(tiles) == len(areas) and np.allclose(sorted(tiles.area_mm2), sorted(areas.area_mm2), atol=1e-3)
assert np.allclose(tiles.um_per_tile_px, tiles.um_per_tile_px.iloc[0]), 'tiles are not all at one scale'

W, H = PANEL_SIZES['FigS5']
tw, th_px = Image.open(DATA / tiles.file.iloc[0]).size
tile_w = (W - 2 * MARGIN) / COLS
tile_h = tile_w * th_px / tw
rows_per = {g: -(-int((tiles.group == g).sum()) // COLS) for g in GROUPS}
need_h = sum(HEAD_H + r * tile_h for r in rows_per.values())
assert need_h <= H, f'FigS5 needs {need_h:.3f} in, PANEL_SIZES gives {H}'

fig = plt.figure(figsize=(W, H))
y = H
for g in GROUPS:
    sub = tiles[tiles.group == g].reset_index(drop=True)
    y -= HEAD_H
    fig.text(MARGIN / W, (y + 0.06) / H, g, fontsize=FONT_SIZE, va='bottom')
    for i, row in sub.iterrows():
        r, c = divmod(i, COLS)
        ax = fig.add_axes([(MARGIN + c * tile_w) / W, (y - (r + 1) * tile_h) / H, tile_w / W, tile_h / H])
        img = np.asarray(Image.open(DATA / row.file).convert('RGB'))
        ax.imshow(img, interpolation='none')
        for cont in outlines[f'{row.code}_{row.embryo}']:
            cont = np.asarray(cont)
            ax.plot(cont[:, 0], cont[:, 1], color=OUTLINE, lw=0.5)
        # light-background images get black text and bar
        border = np.concatenate([img[:8].reshape(-1, 3), img[-8:].reshape(-1, 3)])
        fg, box = ('black', 'white') if np.median(border.mean(1)) > 128 else ('white', 'black')
        lab = dict(transform=ax.transAxes, fontsize=MIN_FONT_SIZE, color=fg, ha='left',
                   bbox=dict(boxstyle='square,pad=0.15', fc=box, ec='none', alpha=0.5))
        ax.text(0.04, 0.97, f'{row.code} {row.embryo}', va='top', **lab)
        ax.text(0.04, 0.03, f'{row.area_mm2:.1f} mm²', va='bottom', **lab)
        bar = SCALE_MM * 1000 / row.um_per_tile_px
        x1, yb = tw * 0.95, th_px * 0.955
        ax.plot([x1 - bar, x1], [yb, yb], color=fg, lw=1.2, solid_capstyle='butt')
        if g == GROUPS[0] and i == 0:
            ax.text(x1 - bar / 2, yb - th_px * 0.02, f'{SCALE_MM} mm', fontsize=MIN_FONT_SIZE,
                    color=fg, ha='center', va='bottom')
        ax.set_xlim(0, tw)
        ax.set_ylim(th_px, 0)
        ax.axis('off')
    y -= rows_per[g] * tile_h

fig.savefig(OUT / 'FigS5_embryo_area_overlays.svg')
plt.close(fig)
print(f'Fig S5: {len(tiles)} embryos ({tiles.group.value_counts().to_dict()}) -> {OUT}')
