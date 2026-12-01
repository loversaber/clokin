#!/usr/bin/env python3
"""Step 5: the plots of the CLADES package itself (clonaltrans pl), made from the fitted model and the Gillespie runs.

usage: python steps/05_clades_plots.py config.yaml

writes work/clades_plots/ (PDF; CLADES saves SVG, so its functions are called with save=False and the figures saved
here). Per meta-clone plots for every row (meta-clones and BG).
  after the fit:       mse_corr.pdf, rates_in_graph.pdf, compare_with_bg.pdf, clone_specific_K/<row>.pdf (one page per day)
  after Gillespie:     mean_division_to_first.pdf, succeed_trails_to_first.pdf, clone_dist_diff.pdf,
                       num_div/<row>.pdf (one page per population)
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
    js = run / 'clades_plots' / 'config.json'
    js.parent.mkdir(parents=True, exist_ok=True)
    json.dump(cfg, open(js, 'w'))
    py = cfg['clades']['python']
    os.execv(py, [py, '-u', os.path.abspath(__file__), str(cfg_path), '--json', str(js)])

import glob
import warnings

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import torch
from matplotlib.backends.backend_pdf import PdfPages

warnings.filterwarnings('ignore')
cfg = json.load(open(sys.argv[sys.argv.index('--json') + 1]))
cl = cfg['clades']
run = Path(cfg['_run'])
out = run / 'clades_plots'
sys.path.insert(0, cl['code_dir'])
os.chdir(cl['code_dir'])
from pl import metrics, gillespie_tree  # noqa: E402

pops = list(cfg['populations'])
rows = [r for r in pd.read_csv(run / 'data' / 'annotations.csv').clones.dropna()]
keep = list(range(len(rows)))
meta = {'CreationDate': None}

name = f"{cfg['run_name']}_{cl['K_type']}"
ckpt = sorted(glob.glob(str(run / 'clades' / 'checkpoints' / name / '*' / 'model_last.pt')))[-1]
m = torch.load(ckpt, map_location='cpu', weights_only=False)
m.config['system']['gpu_id'] = 'cpu'
for k in dir(m):
    a = getattr(m, k, None)
    if hasattr(a, 'gpu_id'):
        try:
            a.gpu_id = 'cpu'
        except Exception:
            pass
m.gpu_id = 'cpu'


def save(path):
    path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(path, bbox_inches='tight', metadata=meta)
    plt.close('all')
    print('wrote', path.relative_to(run))


with torch.no_grad():
    metrics.mse_corr(m)
    save(out / 'mse_corr.pdf')
    metrics.rates_in_paga(m)
    plt.xlabel('Per capita rates (edges of the transition graph)', fontsize=20)
    save(out / 'rates_in_graph.pdf')
    metrics.compare_with_bg(m)
    save(out / 'compare_with_bg.pdf')
    for i in keep:
        path = out / 'clone_specific_K' / f'{rows[i]}.pdf'
        path.parent.mkdir(parents=True, exist_ok=True)
        with PdfPages(path, metadata=meta) as pdf:
            for day in cfg['timepoints'].values():
                metrics.clone_specific_K(m, index_clone=i, tpoint=float(day))
                plt.title(f'Transition rates, {rows[i]}, day {day}', fontsize=14)
                pdf.savefig(plt.gcf(), bbox_inches='tight')
                plt.close('all')
        print('wrote', path.relative_to(run))

gdir = glob.glob(str(run / 'clades' / 'gillespie' / 'checkpoints' / '*' / '*' / 'models'))
dirs = [f'{gdir[0]}/{r}' for r in rows if os.path.exists(f'{gdir[0]}/{r}/dist_division_summary.txt')] if gdir else []
if len(dirs) != len(rows):
    print(f'Gillespie not complete or not summarised ({len(dirs)}/{len(rows)} rows): Gillespie plots skipped')
    sys.exit()

dists = [gillespie_tree.get_div_distribution(d, pops, init_celltype=pops)[0] for d in dirs]
gillespie_tree.mean_division_to_first([{p: np.mean(v) if v else 0 for p, v in d.items()} for d in dists])
plt.gca().set_xticklabels(rows, rotation=90)
save(out / 'mean_division_to_first.pdf')
gillespie_tree.succeed_trails_to_first([{p: len(v) for p, v in d.items()} for d in dists])
plt.xticks(range(len(rows)), rows, rotation=90)
save(out / 'succeed_trails_to_first.pdf')
gillespie_tree.clone_dist_diff_plot(dists, m)
save(out / 'clone_dist_diff.pdf')
for i in keep:
    path = out / 'num_div' / f'{rows[i]}.pdf'
    path.parent.mkdir(parents=True, exist_ok=True)
    with PdfPages(path, metadata=meta) as pdf:
        plt.show = lambda: pdf.savefig(plt.gcf(), bbox_inches='tight')
        gillespie_tree.visualize_num_div(pops, dirs[i], rows[i], init_celltype=pops)
    print('wrote', path.relative_to(run))
