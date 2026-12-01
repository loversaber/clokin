#!/usr/bin/env python3
"""clokin: clonal kinetics with CLADES (NeuralODE fit + Gillespie simulations) from a clonal single-cell dataset.

usage: python run.py inputs <config>      # steps 1-2: CLADES input (cell counts per group of clones, day 0) and the
                                          # transition graph; quick, to check before the GPU jobs
       python run.py kinetics <config>    # steps 1-2, then step 3: fit -> Gillespie (and bootstrap, if configured)
                                          # as SLURM GPU jobs; steps 4-5 (tables, CLADES plots) after each of them
       python run.py bootstrap <config>   # only the bootstrap, for a model already fitted
       python run.py export <config>      # copy the main results from work/ to results/clades/
       python run.py status <config>      # jobs, work/STATUS.txt and which outputs exist

All paths in the config are relative to the config's folder; outputs go to work/ there (results_dir).
`python` must be the environment in tools.python.
"""
import glob
import shutil
import subprocess
import sys
from pathlib import Path

steps = Path(__file__).resolve().parent / 'steps'
sys.path.insert(0, str(steps))
from common import load

parts = ('inputs', 'kinetics', 'bootstrap', 'export', 'status')
args = [a for a in sys.argv[1:] if not a.startswith('--')]
if len(args) != 2 or args[0] not in parts:
    sys.exit(__doc__)
part = args[0]
cfg_path, base, cfg, run = load(args[1])
run.mkdir(parents=True, exist_ok=True)
py = cfg['tools']['python']


def sh(*a):
    return subprocess.run(list(a), capture_output=True, text=True, check=True).stdout.strip()


if part in ('inputs', 'kinetics'):
    for s in ['01_inputs', '02_graph']:
        subprocess.run([py, str(steps / f'{s}.py'), str(cfg_path)], check=True)
    if part == 'kinetics':
        subprocess.run([py, str(steps / '03_clades.py'), str(cfg_path), '--submit', '--post'], check=True)

elif part == 'bootstrap':
    subprocess.run([py, str(steps / '03_clades.py'), str(cfg_path), '--bootstrap'], check=True)

elif part == 'export':
    name = f"{cfg['run_name']}_{cfg['clades']['K_type']}"
    files = {
        'input/kinetics.txt': 'data/kinetics.txt',
        'input/day0.csv': 'data/day0.csv',
        'input/graph.csv': 'data/graph_table.csv',
        'input/graph.pdf': 'data/graph.pdf',
        'input/edges_used.csv': 'data/edges_used.csv',
    }
    models = sorted(glob.glob(str(run / 'clades' / 'checkpoints' / name / '*' / 'model_last.pt')))
    if models:
        files['model/model_last.pt'] = Path(models[-1]).relative_to(run)
    for f in ['fit_by_row', 'rates', 'fate_prob', 'divisions', 'rates_ci']:
        files[f'tables/{f}.csv'] = f'tables/{f}.csv'
    for f in sorted((run / 'clades_plots').rglob('*.pdf')):
        files[f'clades_plots/{f.relative_to(run / "clades_plots")}'] = f.relative_to(run)
    out = base / cfg.get('export_dir', 'results') / 'clades'
    n = 0
    for dst, src in files.items():
        if (run / src).exists():
            (out / dst).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(run / src, out / dst)
            n += 1
    print(f'{n} files -> {out}')

else:
    jobs = {}
    f = run / 'clades' / 'jobs.txt'
    if f.exists():
        jobs.update(dict(line.split()[:2] for line in f.read_text().splitlines() if line.strip()))
    if jobs:
        print(sh('sacct', '-X', '-j', ','.join(jobs.values()), '-o', 'JobID,JobName%22,State,Elapsed,End'))
    if (run / 'STATUS.txt').exists():
        print('\n' + (run / 'STATUS.txt').read_text())
    expect = {'data': ['kinetics.txt', 'graph_table.csv'], 'tables': ['fit_by_row.csv', 'fate_prob.csv'],
              'clades_plots': ['mse_corr.pdf', 'mean_division_to_first.pdf']}
    for d, pats in expect.items():
        print(f'{d + "/":14s}' + '  '.join(f'{p} {"ok" if list((run / d).glob(p)) else "-"}' for p in pats))
