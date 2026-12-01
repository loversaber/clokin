#!/usr/bin/env python3
"""Step 3: CLADES fit, then Gillespie simulations and bootstrap, as chained SLURM GPU jobs.

usage: python steps/03_clades.py config.yaml            # write configs + job scripts only
       python steps/03_clades.py config.yaml --submit   # and submit (Gillespie and bootstrap start after
                                                             # the fit succeeds)
       python steps/03_clades.py config.yaml --post     # queue steps 4, 5 (CPU) after the fit, Gillespie
                                                             # and bootstrap (job ids from clades/jobs.txt)
       python steps/03_clades.py config.yaml --bootstrap   # submit only the bootstrap (fit already done)

reads work/data/ (steps 1 and 2) and writes work/clades/:
  fit.json, gillespie.json, bootstrap.json,      CLADES configs (bootstrap only with a clades.bootstrap section) (gillespie.json and bootstrap.json get the fitted
  logger_config.json                             model path at run time)
  fit.sbatch, gillespie.sbatch, bootstrap.sbatch, post.sbatch, *.log   job scripts and logs; post.sbatch runs steps 4
                                                      and 5 and appends a line to work/STATUS.txt
  checkpoints/<name>/<time>/model_last.pt        fitted model (CLADES main.py)
  gillespie/checkpoints/.../models/clone_<i>/    simulations (CLADES main_gillespie.py)
  bootstrap/checkpoints/.../models/<i>/<i>.pt    refitted models (CLADES main_bootstrap.py)
"""
import json
import subprocess
import sys
from pathlib import Path


sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import load, save_config

cfg_path, repo, cfg, run = load(sys.argv[1])
here = Path(__file__).resolve().parent
cl = cfg['clades']
data, out = run / 'data', run / 'clades'
out.mkdir(parents=True, exist_ok=True)
save_config(cfg, out / 'config.yaml')
params = json.load(open(data / 'clades_params.json'))
assert (data / 'graph_table.csv').exists(), 'run step 2 first'
name = f"{cfg['run_name']}_{cl['K_type']}"

json.dump({
    'version': 1, 'disable_existing_loggers': False,
    'formatters': {'simple': {'format': '%(message)s'},
                   'datetime': {'format': '%(asctime)s - %(name)s - %(levelname)s - %(message)s'}},
    'handlers': {'console': {'class': 'logging.StreamHandler', 'level': 'DEBUG', 'formatter': 'simple',
                             'stream': 'ext://sys.stdout'},
                 'info_file_handler': {'class': 'logging.handlers.RotatingFileHandler', 'level': 'INFO',
                                       'formatter': 'datetime', 'filename': 'info.log', 'maxBytes': 10485760,
                                       'backupCount': 20, 'encoding': 'utf8'}},
    'root': {'level': 'INFO', 'handlers': ['console', 'info_file_handler']},
}, open(out / 'logger_config.json', 'w'), indent=1)

fit = {
    'name': name,
    'logger_config_path': str(out / 'logger_config.json'),
    'system': {'gpu_id': 0, 'seed': cl['seed']},
    'arch': {'type': 'ODEBlock', 'args': {'activation': cl['activation'], 'hidden_dim': cl['hidden_dim'],
                                          'K_type': cl['K_type'], 'clipping': cl['clipping']}},
    'base_trainer': {'epochs': cl['epochs'], 'save_dir': str(out), 'verbosity': 2, 'log_interval': cl['log_interval']},
    'user_trainer': {'adjoint': False, 'alphas': cl['alphas'],
                     'no_proliferation_pops': params['no_proliferation_pops'],
                     'no_apoptosis_pops': params['no_apoptosis_pops'],
                     't_observed': params['t_observed'], 'scaling_factor': params['scaling_factor'],
                     'ub_for_prol': cl['ub_for_prol'], 'ub_for_diff': cl['ub_for_diff'],
                     'weighted_rate': cl['weighted_rate']},
    'optimizer': {'learning_rate': cl['learning_rate'], 'scheduler_type': cl['scheduler'], 'lr_decay': cl['lr_decay'],
                  'multistep_milestone': cl['lr_milestones']},
    'data_loader': {'type': 'ClonalTransDataLoader',
                    'args': {'data_dir': str(data), 'num_populations': params['num_populations'],
                             'annots': 'annotations.csv', 'graphs': 'graph_table.csv', 'cell_counts': 'kinetics.txt'}},
}
json.dump(fit, open(out / 'fit.json', 'w'), indent=1)

gl = cl['gillespie']
gil = {
    'name': f'{name}_gillespie', 'logger_config_path': str(out / 'logger_config.json'), 'model_path': '',
    'time_interval': gl['time_interval'], 'concurrent': gl['concurrent'], 'epoch': gl['epoch'],
    't_cutoff': gl['t_cutoff'], 'base_trainer': {'save_dir': str(out / 'gillespie')},
    'init_cluster_index': 'default', 'end_time_point': 'default',
}
json.dump(gil, open(out / 'gillespie.json', 'w'), indent=1)

bs = cl.get('bootstrap')
boot = bs and {
    'name': f'{name}_bootstrap', 'logger_config_path': str(out / 'logger_config.json'), 'calibrate': False,
    'system': {'gpu_id': list(range(bs['gpus'])), 'seed': cl['seed']}, 'base_trainer': {'save_dir': str(out / 'bootstrap')},
    'model_path': '', 'concurrent': bs['concurrent'], 'epoch': bs['epoch'],
}
if bs:
    json.dump(boot, open(out / 'bootstrap.json', 'w'), indent=1)

def head(gpus):  # each GPU comes with 32 CPU cores
    return f"""#!/bin/bash
#SBATCH -A {cl['slurm_gpu_account']}
#SBATCH -p {cl['slurm_gpu_partition']}
#SBATCH --gres=gpu:{gpus}
#SBATCH -N 1
#SBATCH --ntasks-per-node={32 * gpus}
"""


(out / 'fit.sbatch').write_text(head(1) + f"""#SBATCH -J {cfg['run_name']}_fit
#SBATCH -t {cl['fit_hours']}:00:00
#SBATCH -o {out}/fit.%j.log
cd {cl['code_dir']}
{cl['python']} main.py --config {out}/fit.json
""")
(out / 'gillespie.sbatch').write_text(head(gl.get('gpus', 1)) + f"""#SBATCH -J {cfg['run_name']}_gillespie
#SBATCH -t {gl['hours']}:00:00
#SBATCH -o {out}/gillespie.%j.log
ckpt=$(ls -t {out}/checkpoints/{name}/*/model_last.pt | head -1)
[ -z "$ckpt" ] && {{ echo "no fitted model"; exit 1; }}
echo "model: $ckpt"
{cl['python']} -c "import json, sys; f = '{out}/gillespie.json'; d = json.load(open(f)); d['model_path'] = sys.argv[1]; json.dump(d, open(f, 'w'), indent=1)" "$ckpt"
cd {cl['code_dir']}
{cl['python']} main_gillespie.py --config {out}/gillespie.json
""")
if bs: (out / 'bootstrap.sbatch').write_text(head(bs['gpus']) + f"""#SBATCH -J {cfg['run_name']}_bootstrap
#SBATCH -t {bs['hours']}:00:00
#SBATCH -o {out}/bootstrap.%j.log
export OMP_NUM_THREADS=4
ckpt=$(ls -t {out}/checkpoints/{name}/*/model_last.pt | head -1)
[ -z "$ckpt" ] && {{ echo "no fitted model"; exit 1; }}
echo "model: $ckpt"
{cl['python']} -c "import json, sys; f = '{out}/bootstrap.json'; d = json.load(open(f)); d['model_path'] = sys.argv[1]; json.dump(d, open(f, 'w'), indent=1)" "$ckpt"
cd {cl['code_dir']}
{cl['python']} main_bootstrap.py --config {out}/bootstrap.json
""")
tools = cfg['tools']
(out / 'post.sbatch').write_text(f"""#!/bin/bash
#SBATCH -A {tools['slurm_cpu_account']}
#SBATCH -p {tools['slurm_cpu_partition']}
#SBATCH -N 1
#SBATCH -c 32
#SBATCH -J {cfg['run_name']}_post
#SBATCH -t 06:00:00
#SBATCH -o {out}/post.%j.log
{tools['python']} {here}/04_tables.py {cfg_path} && {tools['python']} {here}/05_clades_plots.py {cfg_path}
rc=$?
echo "$(date '+%Y-%m-%d %H:%M') post job $SLURM_JOB_ID ($1): steps 4-5 exit $rc" >> {run}/STATUS.txt
""")
print(f'wrote configs and job scripts in {out}')

if '--submit' in sys.argv:
    fit = subprocess.run(['sbatch', '--parsable', str(out / 'fit.sbatch')], capture_output=True, text=True, check=True).stdout.strip()
    gil = subprocess.run(['sbatch', '--parsable', f'--dependency=afterok:{fit}', str(out / 'gillespie.sbatch')],
                         capture_output=True, text=True, check=True).stdout.strip()
    (out / 'jobs.txt').write_text(f'fit {fit}\ngillespie {gil} (afterok:{fit})\n')
    print(f'submitted fit {fit} and gillespie {gil} (after the fit)')
    if bs:
        bt = subprocess.run(['sbatch', '--parsable', f'--dependency=afterok:{fit}', str(out / 'bootstrap.sbatch')],
                            capture_output=True, text=True, check=True).stdout.strip()
        with open(out / 'jobs.txt', 'a') as f:
            f.write(f'bootstrap {bt} (afterok:{fit})\n')
        print(f'submitted bootstrap {bt} (after the fit)')

if '--bootstrap' in sys.argv:
    bt = subprocess.run(['sbatch', '--parsable', str(out / 'bootstrap.sbatch')], capture_output=True, text=True,
                        check=True).stdout.strip()
    with open(out / 'jobs.txt', 'a') as f:
        f.write(f'bootstrap {bt}\n')
    print(f'submitted bootstrap {bt}')

if '--post' in sys.argv:
    jobs = dict(line.split()[:2] for line in (out / 'jobs.txt').read_text().splitlines() if line.strip())
    lines = []
    for after in [j for j in ['fit', 'gillespie', 'bootstrap'] if j in jobs]:
        jid = subprocess.run(['sbatch', '--parsable', f'--dependency=afterok:{jobs[after]}', str(out / 'post.sbatch'),
                              f'after {after}'], capture_output=True, text=True, check=True).stdout.strip()
        lines.append(f'post_{after} {jid} (afterok:{jobs[after]})')
    with open(out / 'jobs.txt', 'a') as f:
        f.write('\n'.join(lines) + '\n')
    print('submitted', '; '.join(lines))
