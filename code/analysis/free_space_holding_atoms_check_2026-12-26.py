"""Free-volume fit (a46, 3.0 A) with the atoms that hold each oxygen removed. mode: none | atom | side"""
import sys, re
from multiprocessing import Pool
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
S = ROOT / 'data/analysis/49_free_space_check'
sys.dont_write_bytecode = True
import a46_substituent_fit as a

BB = {'N', 'CA', 'C', 'O'}

def entry(args):
    pdb, rows = args
    st = a.read(pdb); m = st[0]
    PX, PN, PR, PE, HX, Hkey, Hel, Hres = [], [], [], [], [], [], [], []
    for ch in m:
        for res in ch:
            if res.name in ('HOH', 'DOD', 'WAT'): continue
            prot = a.is_aa(res.name)
            for at in res:
                if prot:
                    PX.append(at.pos.tolist()); PN.append(at.name); PR.append((ch.name, str(res.seqid))); PE.append(at.element.name.upper())
                else:
                    HX.append(at.pos.tolist()); Hkey.append((ch.name, str(res.seqid.num), res.name, at.name))
                    Hel.append(at.element.name.upper()); Hres.append((ch.name, str(res.seqid.num), res.name))
    PX, HX = np.array(PX), np.array(HX)
    polar = np.isin(PE, ['N', 'O']); ptree_all = cKDTree(PX)
    hidx = {k: i for i, k in enumerate(Hkey)}
    G = a.nx.Graph(); G.add_nodes_from(set(Hres)); ht = cKDTree(HX)
    for i, j in ht.query_pairs(1.95):
        lim = 1.95 if 'S' in (Hel[i], Hel[j]) else 1.75
        if np.linalg.norm(HX[i] - HX[j]) < lim and Hres[i] != Hres[j]: G.add_edge(Hres[i], Hres[j])
    comp_of = {r: c for c in a.nx.connected_components(G) for r in c}
    Hra = np.array(['|'.join(r) for r in Hres]); out = []
    for r in rows:
        rk = (r['chain'], str(r['seq']), r['comp'])
        if rk not in comp_of: continue
        comp = {'|'.join(x) for x in comp_of[rk]}
        in_comp = np.isin(Hra, list(comp)); L = a.parse_labels(r['labels']); pos = {}
        for k, (an, el) in L.items():
            i = hidx.get((r['chain'], str(r['seq']), r['comp'], an))
            if i is not None: pos[k] = (HX[i], i, el)
        own = np.array([v[0] for v in pos.values()]); rkey = '|'.join(rk)
        near = set().union(*ht.query_ball_point(own, 1.2))
        dup = {Hra[i] for i in near if Hra[i] != rkey}
        dup = {d for d in dup if sum(1 for i in near if Hra[i] == d) >= 3}
        in_comp = in_comp & ~np.isin(Hra, list(dup))
        sites = []
        for lab, prev, cr in (('O2', 'C1', 'C2'), ('O3', 'C2', 'C3'), ('O6', 'C5', 'C6')):
            if lab in pos and pos[lab][2] == 'O' and cr in pos and prev in pos:
                excl = [pos[lab][1], pos[cr][1]] + [pos[x][1] for x in a.neighbours_of_cring(lab) if x in pos]
                sites.append((lab, pos[lab][0], pos[cr][0], pos[prev][0], excl))
        if all(k in pos for k in ('O5', 'C5', 'C6')):
            for lab, w in a.OMEGA.items():
                o6 = a.place(pos['O5'][0], pos['C5'][0], pos['C6'][0], 1.43, 111.0, w)
                excl = [pos['C6'][1], pos['C5'][1]] + ([pos['O6'][1]] if 'O6' in pos else [])
                sites.append((lab, o6, pos['C6'][0], pos['C5'][0], excl))
        for lab, O, Cr, Cp, excl in sites:
            mask = in_comp.copy(); mask[excl] = False
            stree = cKDTree(HX[mask]) if mask.any() else None
            key = 'O6' if lab.startswith('O6') else lab
            ref = pos[key][0] if key in pos else O          # the deposited oxygen defines the holding atoms
            partners = [i for i in ptree_all.query_ball_point(ref, 3.5) if polar[i]]
            keep = np.ones(len(PX), bool)
            if MODE == 'atom':
                keep[partners] = False
            elif MODE == 'side':
                for i in partners:
                    keep[i] = False
                    if PN[i] not in BB:
                        keep[[j for j in range(len(PX)) if PR[j] == PR[i] and PN[j] not in BB]] = False
            ptree = cKDTree(PX[keep])
            M = a.frame(Cp, Cr, O)
            for name in a.ORDER:
                poses, els = LIB[name]
                dp, ds = a.eval_poses(poses, M, O, ptree, stree)
                ok = (dp >= 3.0) & (ds >= a.CUT_SUGAR)
                out.append(dict(**r['key'], label=lab, substituent=name, fit=bool(ok.any()), n_partner=len(partners)))
    return out

lib, _ = a.build_library(); LIB = lib
U = pd.read_csv(a.D45 / 'units_labelled.tsv', sep='\t', dtype=str, keep_default_na=False)
A = pd.read_csv(a.D45 / 'atoms.tsv', sep='\t', dtype=str, keep_default_na=False)
CL = A.groupby(['family', 'pdb']).cl50.first().to_dict()
CS = pd.read_csv(a.D45 / 'cell_summary.tsv', sep='\t', dtype=str, keep_default_na=False)
STATE = {(r.family, r.subsite, r.label): r.state for r in CS[CS.set == 'all_glucoselike'].itertuples()}
jobs = a.defaultdict(list)
for r in U.itertuples():
    key = dict(family=r.family, pdb=r.pdb, cl50=CL.get((r.family, r.pdb), '') or f'{r.family}_entry_{r.pdb}',
               instance_id=r.instance_id, ring=r.ring, subsite=r.subsite)
    jobs[r.pdb].append(dict(key=key, chain=r.chain, seq=r.seq, comp=r.comp, labels=r.labels))
for MODE in ['none', 'atom', 'side']:
    with Pool(7) as pool:
        D = pd.DataFrame([x for o in pool.map(entry, sorted(jobs.items()), chunksize=1) for x in o])
    D.to_csv(f'{S}/nopartner_{MODE}.tsv', sep='\t', index=False)
    D = D[D.label.isin(['O2', 'O3']) | D.label.str.startswith('O6')].copy()
    D['label'] = D.label.where(~D.label.str.startswith('O6'), 'O6*')
    k = ['family', 'pdb', 'cl50', 'instance_id', 'ring', 'subsite', 'label', 'substituent']
    u = D.groupby(k).fit.any().reset_index()
    cell = ['family', 'subsite', 'label', 'substituent']
    e = u.groupby(cell + ['cl50', 'pdb']).fit.mean().ge(0.5)
    c = e.groupby(cell + ['cl50']).mean().ge(0.5)
    f = c.groupby(cell).mean().ge(0.5).reset_index()
    f['state'] = [STATE.get((r.family, r.subsite, 'O6' if r.label == 'O6*' else r.label), '-') for r in f.itertuples()]
    free = f[f.state.isin(['EXP', 'BUR'])]; inv = f[f.state == 'INV']; var = f[f.state == 'VAR']
    print(f'{MODE:5s} free {int(free.fit.sum())}/{len(free)} ({free.fit.mean():.0%})  fixed {int(inv.fit.sum())}/{len(inv)} ({inv.fit.mean():.0%})  variable {int(var.fit.sum())}/{len(var)}')
    print('      fixed by substituent:', inv.groupby('substituent').fit.sum().to_dict())
