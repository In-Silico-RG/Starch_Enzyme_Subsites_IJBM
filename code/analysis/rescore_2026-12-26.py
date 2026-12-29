"""Map against experiment with Chan et al. 1984 added and GH14 -2 O3 removed. Scoring rules unchanged
(a44d_revision.py, part C); permutations as in the SI (10 000 within family, seed 1). Run from anywhere."""
import ast, pathlib
from math import comb
import numpy as np, pandas as pd
M = pathlib.Path(__file__).resolve().parents[2]
OUTDIR = M / 'data/analysis/48_rescore_chan1984'
src = (M / 'code/analysis/a44d_revision.py').read_text()
ns = {}
for n in ast.parse(src).body:       # take LIT, combine, agree from the published script
    if (isinstance(n, ast.Assign) and getattr(n.targets[0], 'id', '') == 'LIT') or (
            isinstance(n, ast.FunctionDef) and n.name in ('combine', 'agree')):
        exec(compile(ast.Module([n], []), 'a44d', 'exec'), ns)
combine, agree, old = ns['combine'], ns['agree'], ns['LIT']
new = {k: dict(v) for k, v in old.items()}
# Takeda 1987: beta-amylase leaves at least one glucose before a 3-phosphate, so a 3-P never reaches -2.
del new[('GH14', '-2', 'O3')]
# Chan 1984 (abstract), porcine pancreatic alpha-amylase, hydroxyethyl. Their subsites 1..5 = +2, +1, -1, -2, -3.
for sub, o, r in [('+2', 'O2', 'T'), ('+2', 'O3', 'T'), ('+2', 'O6', 'T'), ('+1', 'O2', 'N'), ('+1', 'O3', 'T'),
                  ('+1', 'O6', 'T'), ('-2', 'O2', 'T'), ('-2', 'O3', 'T'), ('-2', 'O6', 'N'), ('-3', 'O6', 'T'),
                  ('-1', 'O2', 'N'), ('-1', 'O3', 'N'), ('-1', 'O6', 'N')]:
    c = new.setdefault(('GH13', sub, o), {})
    c['HE'] = r if c.get('HE', r) == r else 'M'
CS = pd.read_csv(M / 'data/analysis/45_hydroxyl_map/cell_summary.tsv', sep='\t', dtype={'subsite': str})
CS = CS[(CS.set == 'all_glucoselike') & CS.label.isin(['O2', 'O3', 'O6'])]
MAP = {(r.family, r.subsite, r.label): r.state for r in CS.itertuples()}
MAP[('GH15', '+1', 'O6')] = 'none'
TRIV = {c: ('INV' if c[1] in ('-1', '+1') else 'EXP') for c in MAP}
TRIV[('GH15', '+1', 'O6')] = 'INV'
for name, lit in [('published', old), ('revised', new)]:
    OUT = {k: combine(v) for k, v in lit.items()}
    cells = [c for c in lit if agree(MAP.get(c, 'none'), OUT[c]) is not None]
    a = {c: agree(MAP[c], OUT[c]) for c in cells}
    t = {c: agree(TRIV[c], OUT[c]) for c in cells}
    inv = [c for c in cells if MAP[c] == 'INV']
    b, cc = sum(a[c] and not t[c] for c in cells), sum(t[c] and not a[c] for c in cells)
    p = min(1, 2 * sum(comb(b + cc, i) for i in range(min(b, cc) + 1)) / 2 ** (b + cc))
    print(f'\n== {name}: literature cells {len(lit)}, not tolerated {sum(v == "N" for v in OUT.values())}')
    print(f'map {sum(a.values())}/{len(cells)}  trivial {sum(t.values())}/{len(cells)}  fixed {sum(a[c] for c in inv)}/{len(inv)}')
    print(f'trivial blocked {sum(OUT[c] == "N" for c in cells if TRIV[c] == "INV")}/{sum(TRIV[c] == "INV" for c in cells)}')
    print(f'McNemar discordant {b} vs {cc}, p = {p:.2f}')
    print('disagree:', [c for c in cells if not a[c]])
    print('discordant:', [(c, 'map' if a[c] else 'trivial') for c in cells if a[c] != t[c]])
    fam = {}
    for c, s in MAP.items():
        if s != 'none':
            fam.setdefault(c[0], []).append(c)
    rng = np.random.default_rng(1)
    fr, fi = [], []
    for _ in range(10000):
        P = dict(MAP)
        for cs in fam.values():
            for c, s in zip(cs, rng.permutation([MAP[c] for c in cs])):
                P[c] = s
        r = [x for x in (agree(P.get(c, 'none'), OUT[c]) for c in lit) if x is not None]
        fr.append(sum(r) / len(r))
        ii = [c for c in lit if P.get(c) == 'INV']
        if ii:
            fi.append(np.mean([OUT[c] == 'N' for c in ii]))
    for lab, x, obs in [('all', np.array(fr), sum(a.values()) / len(cells)), ('fixed', np.array(fi), sum(a[c] for c in inv) / len(inv))]:
        print(f'shuffle {lab}: obs {obs:.2f} mean {x.mean():.2f} range {np.percentile(x, 2.5):.2f}-{np.percentile(x, 97.5):.2f} '
              f'P = {(np.sum(x >= obs - 1e-12) + 1) / (len(x) + 1):.4f}')

# ---- write the cell table used by the table and the figure, and the remaining counts
OUT = {k: combine(v) for k, v in new.items()}
rows = []
for c, ev in new.items():
    s = MAP.get(c, 'none')
    a, t = agree(s, OUT[c]), agree(TRIV[c], OUT[c])
    rows.append(dict(family=c[0], subsite=c[1], oxygen=c[2], state=s, trivial=TRIV[c], outcome=OUT[c],
                     evidence=' '.join(f'{k}:{v}' for k, v in ev.items()), agree_published='' if a is None else a,
                     agree_trivial=t))
pd.DataFrame(rows).to_csv(OUTDIR / 'cells_2026-12-26.tsv', sep='\t', index=False)
pred = [r for r in rows if r['agree_published'] != '']
def sc(label, drop):
    res = []
    for c, ev in new.items():
        e = {k: v for k, v in ev.items() if k != drop}
        if not e:
            continue
        a = agree(MAP.get(c, 'none'), combine(e))
        if a is not None:
            res.append((c, a, MAP[c]))
    print(f'{label}: {sum(a for _, a, _ in res)}/{len(res)}; fixed {sum(a for _, a, s in res if s == "INV")}/{sum(s == "INV" for *_, s in res)}; miss {[c for c, a, _ in res if not a]}')
sc('without phosphate', 'P')
sc('without hydroxyethyl (abstract only)', 'HE')
print('include phosphate', sum('P:' in r['evidence'] for r in pred), 'phosphate alone', sum(r['evidence'].split()[0].startswith('P:') and len(r['evidence'].split()) == 1 for r in pred))
for sub in ('P', 'Me', 'HE', 'glycosyl', 'other'):
    cs = [r for r in pred if sub + ':' in r['evidence']]
    res = []
    for r in cs:
        o = new[(r['family'], r['subsite'], r['oxygen'])][sub]
        if r['state'] == 'VAR' and o == 'n':
            continue
        res.append(agree(r['state'], 'N' if o == 'n' else o))
    print(sub, 'cells', len(cs), 'informative', len(res), 'agree', sum(res))
