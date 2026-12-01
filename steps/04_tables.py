#!/usr/bin/env python3
"""Step 4: tables from the CLADES fit and, when complete, the Gillespie simulations and the bootstrap.

usage: python steps/04_tables.py config.yaml   (re-runs itself with clades.python, on CPU)

writes work/tables/:
  fit_by_row.csv   per row (meta-clone, BG): observed and predicted cells per timepoint, log2(predicted / observed),
                   relative error, cells and populations at the last timepoint
  rates.csv        fitted rates per row and timepoint: differentiation (source -> target) and net growth
  fate_prob.csv    Gillespie: share of simulated founder cells reaching each population
  divisions.csv    Gillespie: mean number of divisions from the founder to the first cell of each population
  rates_ci.csv     bootstrap: rates of rates.csv with the 95% interval of the refits (2.5 and 97.5 percentiles, as
                   CLADES pl.parameter_ci; rates of populations with < 0.5 predicted cells are set to 0, as there)
"""
import json
import os
import sys
from pathlib import Path

cfg_path = Path(sys.argv[1]).resolve()
if '--json' not in sys.argv:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from common import load
    _, _, cfg, run = load(cfg_path)
    cfg['_run'] = str(run)
    js = run / 'tables' / 'config.json'
    js.parent.mkdir(parents=True, exist_ok=True)
    json.dump(cfg, open(js, 'w'))
    py = cfg['clades']['python']
    os.execv(py, [py, '-u', os.path.abspath(__file__), str(cfg_path), '--json', str(js)])

import ast
import glob
import warnings

import numpy as np
import pandas as pd
import torch

warnings.filterwarnings('ignore')
cfg = json.load(open(sys.argv[sys.argv.index('--json') + 1]))
cl = cfg['clades']
run = Path(cfg['_run'])
out = run / 'tables'
sys.path.insert(0, cl['code_dir'])
os.chdir(cl['code_dir'])

pops = list(cfg['populations'])
rows = [r for r in pd.read_csv(run / 'data' / 'annotations.csv').clones.dropna()]
days = [0] + list(cfg['timepoints'].values())
tps = ['D0'] + list(cfg['timepoints'])
name = f"{cfg['run_name']}_{cl['K_type']}"
ckpt = sorted(glob.glob(str(run / 'clades' / 'checkpoints' / name / '*' / 'model_last.pt')))[-1]
print('model:', ckpt, flush=True)

def load_cpu(f):
    m = torch.load(f, map_location='cpu', weights_only=False)
    m.config['system']['gpu_id'] = 'cpu'
    for k in dir(m):
        a = getattr(m, k, None)
        if hasattr(a, 'gpu_id'):
            try:
                a.gpu_id = 'cpu'
            except Exception:
                pass
    m.gpu_id = 'cpu'
    return m


m = load_cpu(ckpt)
with torch.no_grad():
    obs = m.N.numpy()
    pred = m.eval_model(m.t_observed).numpy()

last = len(days) - 1
fit = []
for i, r in enumerate(rows):
    o, p = obs[1:, i].ravel(), pred[1:, i].ravel()
    nz = o > 0
    d = {'row': r}
    for t in range(1, len(days)):
        d[f'obs_{tps[t]}'] = round(float(obs[t, i].sum()))
        d[f'pred_{tps[t]}'] = round(float(pred[t, i].sum()))
        d[f'log2_pred_obs_{tps[t]}'] = round(float(np.log2((pred[t, i].sum() + 1) / (obs[t, i].sum() + 1))), 2)
    d['rel_error'] = round(float(np.abs(p[nz] - o[nz]).sum() / o[nz].sum()), 3) if nz.any() else np.nan
    d['cells_last'] = round(float(obs[last, i].sum()))
    d['pops_last'] = int((obs[last, i] > 0).sum())
    fit.append(d)
fit = pd.DataFrame(fit)
fit.to_csv(out / 'fit_by_row.csv', index=False)

graph = pd.read_csv(run / 'data' / 'graph_table.csv', index_col=0).loc[pops, pops].values
rates = []
with torch.no_grad():
    for t in days[1:]:
        k = m.get_matrix_K(K_type=cl['K_type'], eval=True, tpoint=float(t)).numpy()
        for i, r in enumerate(rows):
            for a in range(len(pops)):
                rates.append({'row': r, 'day': t, 'source': pops[a], 'target': pops[a], 'kind': 'net growth',
                              'rate': round(float(k[i, a, a]), 4)})
                for b in np.where(graph[a] == 1)[0]:
                    rates.append({'row': r, 'day': t, 'source': pops[a], 'target': pops[b], 'kind': 'differentiation',
                                  'rate': round(float(k[i, a, b]), 4)})
rates = pd.DataFrame(rates)
rates.to_csv(out / 'rates.csv', index=False)
pd.set_option('display.width', 250)
print(fit.to_string(index=False))

boots = sorted(glob.glob(str(run / 'clades' / 'bootstrap' / 'checkpoints' / f'{name}_bootstrap' / '*' / 'models' / '*' / '*.pt')))
if boots:
    from utils.utility import get_boots_K_total
    boots = [load_cpu(f) for f in boots]
    ci = []
    with torch.no_grad():
        for t in days[1:]:
            bk, rk = get_boots_K_total(boots, ref_model=m, K_type=cl['K_type'], tpoint=torch.tensor([float(t)]))
            for i, r in enumerate(rows):
                for a in range(len(pops)):
                    for b in [a] + list(np.where(graph[a] == 1)[0]):
                        x = bk[:, i, a, b]
                        ci.append({'row': r, 'day': t, 'source': pops[a], 'target': pops[b],
                                   'kind': 'net growth' if a == b else 'differentiation', 'rate': round(float(rk[i, a, b]), 4),
                                   'ci_low': round(float(np.percentile(x, 2.5)), 4),
                                   'ci_high': round(float(np.percentile(x, 97.5)), 4), 'refits': len(boots)})
    pd.DataFrame(ci).to_csv(out / 'rates_ci.csv', index=False)
    print(f'\nrates_ci.csv from {len(boots)} bootstrap refits')

gdir =glob.glob(str(run / 'clades' / 'gillespie' / 'checkpoints' / '*' / '*' / 'models'))
dirs = [f'{gdir[0]}/{r}' for r in rows if os.path.isdir(f'{gdir[0]}/{r}')] if gdir else []  # one folder per row
if len(dirs) != len(rows):
    print(f'\nGillespie not complete ({len(dirs)}/{len(rows)} rows): fate probabilities skipped')
    sys.exit()

import pl
summary = 'dist_division_summary.txt'
fp, dv = [], []
for i, d in enumerate(dirs):
    if not os.path.exists(f'{d}/{summary}'):
        pl.get_num_div(pops, gillespie_dir=d)
    sims = {}
    for line in open(f'{d}/{summary}'):
        if line.strip():
            x = ast.literal_eval(ast.literal_eval(line))
            sims[x.pop('seed')] = x
    sims = list(sims.values())
    for x in sims:
        x.setdefault(x.pop('init_celltype', pops[0]), [0])
    n = len(sims)
    reach = {p: [min(s[p]) for s in sims if p in s] for p in pops}
    fp.append({'row': rows[i], 'simulations': n, **{p: round(len(reach[p]) / n, 4) for p in pops}})
    dv.append({'row': rows[i], **{p: round(float(np.mean(reach[p])), 2) if reach[p] else np.nan for p in pops}})
pd.DataFrame(fp).to_csv(out / 'fate_prob.csv', index=False)
pd.DataFrame(dv).to_csv(out / 'divisions.csv', index=False)
print('\nshare of simulated founders reaching the terminal populations:')
print(pd.DataFrame(fp).set_index('row')[cfg['terminal']].to_string())
