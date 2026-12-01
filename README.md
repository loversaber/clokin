# clokin

Clonal kinetics of a clonal (lineage tracing) single-cell dataset, such as LARRY barcoding, with CLADES (Gao, Barile
et al., Nat Commun 2025). From a cell table with clones, cell types and timepoints, clokin:

1. counts the cells of each group of clones (e.g. meta-clones) and of all cells (BG, background) in each population
   at each timepoint, scaled to absolute cell numbers, with the day-0 founders, in the CLADES input format;
2. checks the transition graph between populations;
3. runs CLADES: the NeuralODE fit of the proliferation and differentiation rates, the Gillespie simulations from
   single founder cells and, optionally, the bootstrap, as SLURM GPU jobs;
4. writes tables of the fit, the rates, fate probabilities, divisions and rate intervals;
5. makes the plots of the CLADES package.

The transition graph can come from [clotre](https://github.com/loversaber/clotre), which builds it from CARTA, PAGA
and CoSpar.

## Install

`envs/` has the two environments clokin was run with (Linux x86-64): `<name>.conda.txt` lists the conda packages and
`<name>.pip.txt` the pip packages, all with fixed versions. To install them, and CLADES at the version used:

```bash
for e in main clades; do
  conda create -y -n clokin_$e --file envs/$e.conda.txt
  conda run -n clokin_$e pip install --no-deps -r envs/$e.pip.txt
done
git clone -b v1.2.0 https://github.com/StatBiomed/clonaltrans
```

| environment | used for | main packages |
|---|---|---|
| `clokin_main` | `run.py`, steps 1-3 | python 3.11, pandas, pyyaml |
| `clokin_clades` | CLADES (steps 3-5) | python 3.12, torch 2.4.1 (CUDA 12.4), torchdiffeq 0.2.4 |

Then set in your config the python of each environment (`tools.python`, `clades.python`), the CLADES code folder
(`clades.code_dir` = `clonaltrans/clonaltrans`) and the SLURM accounts and partitions (`tools.slurm_cpu_*`,
`clades.slurm_gpu_*`). The fit uses one GPU; Gillespie runs its simulations as CPU processes (`clades.gillespie`:
`concurrent` at a time, `concurrent` x `epoch` per row); the bootstrap runs `concurrent` x `epoch` refits.

## Run

```bash
conda activate clokin_main
python run.py inputs <config>      # steps 1-2 only (seconds): check the counts and the graph
python run.py kinetics <config>    # steps 1-2, then the GPU jobs; steps 4-5 run after each job
python run.py status <config>
python run.py export <config>      # main results -> results/clades/ next to the config
python run.py bootstrap <config>   # optional: the bootstrap only, for a model already fitted
```

All paths in a config are relative to the config's folder. Outputs go to `work/` there. A config can start with
`base: <other config>` and change only some settings, e.g. a private copy with your `tools` and `clades` paths.

## Example: CLADES cord blood data

`examples/cord_blood/` runs clokin on the human cord blood LARRY data published with CLADES (days 3, 10 and 17;
24,885 cells, 3,246 clones, 12 meta-clones):

> Gao M, Barile M, Chabra S, Haltalli M, Calderbank EF, Chao Y, Zheng W, Wilson NK, Laurenti E, Göttgens B, Huang Y.
> CLADES: a hybrid NeuralODE-Gillespie approach for unveiling clonal cell fate and differentiation dynamics.
> Nat Commun 16 (2025). https://doi.org/10.1038/s41467-025-63150-6

The files in `inputs/` are made by `prepare_input.py` from the processed data on figshare
(https://doi.org/10.6084/m9.figshare.27908142, `CordBlood_Refine`, CC BY 4.0). The config follows the CLADES release
v1.2.0 (github.com/StatBiomed/clonaltrans, `demo/Human_CordBlood` and `config/main_*_cordblood.json`): step 1
rebuilds its input `kinetics_corrected.txt` exactly (all 528 numbers, day 0 included), and the graph is its
`paga_transitions.csv`. Copy `config.yaml`, set the paths, then:

```bash
cd examples/cord_blood
python ../../run.py kinetics config.yaml     # fit about 2 h on one GPU, then Gillespie
python ../../run.py export config.yaml
```

`results/clades/` has the outputs of this run.

## Your data

Three input files and a config (start from `examples/cord_blood/config.yaml`):

| input | content |
|---|---|
| `inputs.cells` (parquet) | one row per cell: clone (`columns.clone`; empty, `nan` or `None` = no barcode), cell type (`columns.celltype`), timepoint (`columns.timepoint`), experiment (`columns.experiment`) |
| `inputs.labels` (csv) | one row per clone: clone (`columns.label_clone`) and its group (`columns.label_group`), e.g. meta-clone |
| `inputs.scaling` (csv or pickle) | experiment x timepoint: absolute cells per sequenced cell |

Settings to choose:

| config | meaning |
|---|---|
| `cell_filter` | cells to keep (column: value); BG uses all kept cells, barcoded or not |
| `timepoints` | timepoint names in the cell table and their days |
| `populations` | populations in model order (cell types merged into each); the first one is the root |
| `no_proliferation` | populations that may not divide (soft penalty), e.g. mature populations |
| `early` | progenitor populations: no apoptosis, and (default) the populations day 0 is split over |
| `graph` | transition graph: `source: [targets]`, or a graph table, e.g. clotre's `transition_graph.csv` |
| `edges_table` | optional: clotre's `candidate_edges.csv`; step 2 marks the edges used |
| `day0_*`, `keep_groups`, `clades_rounding` | day-0 founders, groups to use, rounding (see `steps/01_inputs.py`) |
| `clades.*` | CLADES settings (the example has those of the CLADES cord blood run) |

## Steps

| step | what it does | writes (`work/`) |
|---|---|---|
| 1 | cell counts per row (group of clones, BG), population and timepoint, scaled; day 0 = one founder per clone, split over the progenitor populations as the row's first-timepoint cells | `data/kinetics.txt`, `day0.csv`, `counts_long.csv`, `clades_params.json` |
| 2 | graph table; every population must be reachable from the root | `data/graph_table.csv`, `graph.pdf`, `edges_used.csv` |
| 3 | CLADES configs and SLURM jobs: fit (`main.py`) -> Gillespie (`main_gillespie.py`) and bootstrap (`main_bootstrap.py`) | `clades/` |
| 4 | tables: observed vs predicted cells per row, rates, fate probabilities, divisions, rate intervals | `tables/fit_by_row.csv`, `rates.csv`, `fate_prob.csv`, `divisions.csv`, `rates_ci.csv` |
| 5 | the CLADES package's own plots (fit, rates, divisions), as PDF | `clades_plots/` |

Each step's file header (`steps/*.py`) describes its method and outputs in detail.

## Method used (please cite)

CLADES: Gao M, Barile M, et al. CLADES: a hybrid NeuralODE-Gillespie approach for unveiling clonal cell fate and
differentiation dynamics. Nat Commun 16 (2025). https://doi.org/10.1038/s41467-025-63150-6

## Contact

Qi Liu (lq2021cambridge@gmail.com)
