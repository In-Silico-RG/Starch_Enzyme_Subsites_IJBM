"""Figure 3 of the IJBM manuscript: the map subsite x glucose oxygen per family, with literature results.

Data (read only):
  data/analysis/45_hydroxyl_map/cell_summary.tsv, set 'all_glucoselike' (code/analysis/a45_hydroxyl_map.py):
    state  INV  held (>= half of the distinct enzymes) by a side chain invariant over the family's groups
                (m50 = 1 over >= 3 distinct enzymes; GH14/GH15: over their 2)
           VAR  held, mostly by side chains that are not invariant
           MC   held only by main-chain N/O
           EXP  not held; median open surface in the complex >= 5 A^2 and >= 25 % of the ligand-alone surface
           BUR  not held and not exposed
    number in the cell = frac_cl_held (share of distinct enzymes in which the oxygen has a protein N/O within 3.5 A)
  Literature marks: data/analysis/substituted_starch_hydrolysis_literature_v2.md, Sections 6-8 and 11
    (phosphate: Takeda 1983/1986/1987, Abe 1982, Kamasaka 1997; hydroxyethyl: Yoshida 1984; O-methyl: Lemieux 1996,
    van der Burgt 1998, Mischnick 2001; 6-O-Gal / 3-O-GlcNAc: Okada 2000; 6-pyridylamino: Omichi 1988;
    6-iodo/6-amino: Omichi 1992; 4,6-O-benzylidene: Kandra 1997/2000; C6 replacements: Bock & Pedersen 1988;
    deoxy (OH removed, not a substituent; GH31 -1 only): Nishio 2002, Ogawa 2004). Same cells as Table 3.
    mark '+' tolerated, 'x' not tolerated, '+-' differs between enzymes of the family; no mark = no data.
Rows: O2, O3, O6 (substitution sites) and O4 of the +1 unit (the scissile glycosidic oxygen).

Drawing (decluttered 2026-12-16, AFC: the earlier version was rejected as cluttered):
  - no hatching, no grey/white state fills, no magenta. The five states are drawn as two groups, as Methods
    defines them: HELD (fixed / variable / main chain) in one blue in three steps dark -> light,
    FREE (exposed / buried) in one amber in two steps. White is kept only for a cell with no
    density-supported unit, marked by a thin dotted border instead of a fill.
  - frac_cl_held is printed only where it is not 1.00.
  - the substituent abbreviations are gone from the cells (they belong in the caption); each cell carries at
    most one small literature glyph in its lower-right corner.
  - map/experiment disagreement is a neutral dark inset outline.
Output: data/analysis/48_rescore_chan1984/fig3_map.pdf/.png
Run: ~/miniconda3/bin/python code/figures/fig3_map.py
"""
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
import pandas as pd

P = Path(__file__).resolve().parents[2]
CS = P / 'data/analysis/45_hydroxyl_map/cell_summary.tsv'
OUT = P / 'data/analysis/48_rescore_chan1984'
OUT.mkdir(parents=True, exist_ok=True)

SUBS = ['-3', '-2', '-1', '+1', '+2', '+3']
SUBLAB = ['−3', '−2', '−1', '+1', '+2', '+3']
ROWS = ['O2', 'O3', 'O6', 'O4']
# two groups, two hues (2026-12-16). Checked with the OKLab/CVD palette checker: no pair below the
# normal-vision or colour-vision-deficiency separation targets.
FILL = {'INV': '#1F4E79', 'VAR': '#6CA0CE', 'MC': '#D7E5F2',   # held: dark -> light blue
        'EXP': '#E3B263', 'BUR': '#9A5A14'}                     # free: light -> dark amber
TXT = {'INV': 'white', 'VAR': '#111111', 'MC': '#111111', 'EXP': '#111111', 'BUR': 'white'}
NAME = {'INV': 'held, fixed', 'VAR': 'held, variable', 'MC': 'held, main chain',
        'EXP': 'free, exposed', 'BUR': 'free, buried'}
TICK, CROSS, MIXED = '✓', '✗', '±'
DARK = '#111111'
NODATA = '#9A9A9A'

# (family, subsite, oxygen): literature glyph; Table 3 of the manuscript, same sources.
# The substituents behind each mark are listed in the caption, not in the cells.
LIT = {
    ('GH13', '-3', 'O3'): TICK, ('GH13', '-3', 'O6'): TICK,
    ('GH13', '-2', 'O3'): MIXED, ('GH13', '-2', 'O6'): MIXED,
    ('GH13', '-1', 'O2'): CROSS, ('GH13', '-1', 'O3'): CROSS, ('GH13', '-1', 'O6'): CROSS,
    ('GH13', '+1', 'O3'): MIXED, ('GH13', '+1', 'O2'): CROSS, ('GH13', '-2', 'O2'): TICK, ('GH13', '+2', 'O2'): TICK, ('GH13', '+1', 'O6'): MIXED,
    ('GH13', '+2', 'O3'): MIXED, ('GH13', '+2', 'O6'): TICK, ('GH13', '+3', 'O3'): TICK,
    ('GH14', '-2', 'O6'): CROSS, ('GH14', '-1', 'O3'): CROSS,
    ('GH14', '-1', 'O6'): CROSS, ('GH14', '+1', 'O3'): CROSS, ('GH14', '+1', 'O6'): TICK,
    # GH15 -1 O2 and +1 O2 withdrawn 2026-12-16 (AFC): their only source, Lemieux 1996, measures methyl
    # alpha-isomaltoside, an alpha(1->6) substrate, so it cannot score an alpha(1->4) oxygen.
    ('GH15', '-1', 'O3'): CROSS, ('GH15', '-1', 'O6'): CROSS,
    ('GH15', '+1', 'O3'): CROSS, ('GH15', '+1', 'O6'): TICK,
    ('GH15', '+2', 'O3'): TICK,
    # deoxy (hydroxyl removed): tick = OH dispensable, cross = OH needed, +- = differs between enzymes
    ('GH31', '-1', 'O2'): TICK, ('GH31', '-1', 'O3'): MIXED, ('GH31', '-1', 'O6'): CROSS,
}
# cells where a definite map prediction (INV -> not tolerated, EXP -> tolerated) contradicts the literature
DIS = {('GH14', '+1', 'O6'), ('GH13', '+1', 'O3'), ('GH13', '+1', 'O2')}

d = pd.read_csv(CS, sep='\t', dtype={'subsite': str})
d = d[d.set == 'all_glucoselike']
CELL = {(r.family, r.subsite, r.label): r for r in d.itertuples()}

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 7.5, 'pdf.fonttype': 42, 'ps.fonttype': 42})
fig = plt.figure(figsize=(6.5, 5.4))
AX = {"GH13": [0.085, 0.605, 0.40, 0.315], "GH31": [0.575, 0.605, 0.40, 0.315],
      "GH14": [0.085, 0.195, 0.40, 0.315], "GH15": [0.575, 0.195, 0.40, 0.315]}
TITLE = {'GH13': 'GH13 (29 distinct enzymes)', 'GH31': 'GH31 (6 distinct enzymes)',
         'GH14': 'GH14 (2 distinct enzymes)', 'GH15': 'GH15 (2 distinct enzymes)'}

for fam, box in AX.items():
    ax = fig.add_axes(box)
    for j, s in enumerate(SUBS):
        for i, o in enumerate(ROWS):
            y = len(ROWS) - 1 - i
            if o == 'O4' and s != '+1':
                continue
            r = CELL.get((fam, s, o))
            lit = LIT.get((fam, s, o))
            if r is None:
                ax.add_patch(Rectangle((j + 0.03, y + 0.03), 0.94, 0.94, fill=False,
                                       ec=NODATA, lw=0.5, ls=(0, (1, 2))))
                if lit:
                    ax.text(j + 0.84, y + 0.18, lit, ha='center', va='center', fontsize=6.5, color=DARK)
                continue
            st = r.state
            ax.add_patch(Rectangle((j, y), 1, 1, fc=FILL[st], ec='white', lw=0.8))
            if r.frac_cl_held < 0.995:   # a grid of 1.00 teaches nothing; print only what differs
                ax.text(j + 0.47, y + 0.56, f'{r.frac_cl_held:.2f}', ha='center', va='center',
                        fontsize=7, color=TXT[st])
            if lit:
                ax.text(j + 0.84, y + 0.18, lit, ha='center', va='center', fontsize=6.5, color=TXT[st])
            if (fam, s, o) in DIS:
                ax.add_patch(Rectangle((j + 0.06, y + 0.06), 0.88, 0.88, fill=False, ec=DARK, lw=1.6))
    ax.set_xlim(0, len(SUBS))
    ax.set_ylim(0, len(ROWS))
    ax.set_xticks([j + 0.5 for j in range(len(SUBS))])
    ax.set_xticklabels(SUBLAB)
    ax.set_yticks([len(ROWS) - 1 - i + 0.5 for i in range(len(ROWS))])
    ax.set_yticklabels(ROWS)
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.axvline(3, color=DARK, lw=1.4, ymin=0, ymax=1)   # the scissile bond between -1 and +1
    ax.text(4.15, 0.5, 'scissile oxygen', ha='left', va='center', fontsize=6, color='#555555')
    ax.set_title(TITLE[fam], fontsize=8, loc='left', pad=3, fontweight='bold')
    ax.set_xlabel('subsite', fontsize=7, labelpad=1)

handles = [Patch(fc=FILL[k], ec='white', lw=0.8, label=NAME[k]) for k in ['INV', 'VAR', 'MC', 'EXP', 'BUR']]
handles.append(Patch(fc='white', ec=NODATA, ls=(0, (1, 2)), lw=0.6, label='no unit modelled'))
fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(0.5, 0.072), ncol=6, frameon=False,
           fontsize=6.5, handlelength=1.2, handletextpad=0.35, columnspacing=0.9)
fig.text(0.5, 0.028,
         f'{TICK} modification tolerated    {CROSS} not tolerated    {MIXED} differs between enzymes'
         '        dark outline: map and experiment disagree',
         fontsize=6.5, ha='center')
for ext in ('pdf', 'png'):
    fig.savefig(OUT / f'fig3_map.{ext}', dpi=400)
print('written', OUT / 'fig3_map.pdf')
