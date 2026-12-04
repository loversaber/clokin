# clokin

**clo**nal **kin**etics: clokin runs [CLADES](https://github.com/StatBiomed/clonaltrans), a published method that
estimates how fast cells divide, die and differentiate from a clonal (lineage tracing) single-cell dataset, such as
LARRY barcoding. clokin adds no new method of its own: it makes the CLADES input from a table of cells (clone, cell
type, timepoint), runs CLADES as SLURM GPU jobs and collects its results as tables and plots. The transition graph
between cell types can come from [clotre](https://github.com/loversaber/clotre).

## Install

clokin is a set of scripts, not a package: clone it and run `run.py`. One conda environment runs clokin and CLADES:
python 3.12, torch 2.4.1 (CUDA 12.4), torchdiffeq 0.2.4, pandas, pyarrow. The files in `envs/` give the exact
package versions (Linux x86-64 only).

```bash
git clone https://github.com/loversaber/clokin
cd clokin
conda create -y -n clokin --file envs/clokin.conda.txt
conda run -n clokin pip install --no-deps -r envs/clokin.pip.txt
git clone -b v1.2.0 https://github.com/StatBiomed/clonaltrans ../clonaltrans   # CLADES, at the version used
```

Then set in your config the python of the environment (`tools.python`; find it with `conda run -n clokin which
python`), the CLADES code folder (`clades.code_dir`: `../clonaltrans/clonaltrans`) and your SLURM accounts and
partitions.

## Run

```bash
conda activate clokin
python run.py inputs <config>      # steps 1-2 only (seconds): check the cell counts and the graph first
python run.py kinetics <config>    # steps 1-2, then the CLADES jobs on SLURM; steps 4-5 run after them
python run.py status <config>      # progress of a SLURM run: job states, finished steps, outputs made so far
python run.py export <config>      # main results -> results/clades/ next to the config
python run.py bootstrap <config>   # optional: only the bootstrap, for a model already fitted
```

Paths in a config are relative to the config's folder; outputs go to `work/` there.

| step | what it does |
|---|---|
| 1 | cells per group of clones (e.g. meta-clone) and BG (all cells), population and timepoint, scaled to absolute numbers; day-0 founders: the CLADES input |
| 2 | transition graph; every population must be reachable from the root |
| 3 | CLADES as SLURM GPU jobs: fit -> Gillespie simulations and (optional) bootstrap |
| 4 | tables of the fit, rates, fate probabilities, divisions and rate intervals |
| 5 | the plots of the CLADES package, as PDF |

## Example: CLADES cord blood data

`examples/cord_blood/` runs clokin on the human cord blood LARRY data published with CLADES (days 3, 10 and 17;
24,885 cells, 3,246 clones). It is set up as the CLADES release v1.2.0: step 1 rebuilds its input exactly, and the
graph is its graph. The inputs are already in the repo (made by `examples/cord_blood/prepare_input.py` from
figshare https://doi.org/10.6084/m9.figshare.27908142, CC BY 4.0; graph and settings from clonaltrans v1.2.0, MIT
licence). Set the paths in `examples/cord_blood/config.yaml`, then:

```bash
cd examples/cord_blood
python ../../run.py kinetics config.yaml    # fit about 2 h on one GPU, then Gillespie about 1.5 h
python ../../run.py export config.yaml
```

`results/clades/` has the outputs of this run (no bootstrap).

## Your data

Copy `examples/cord_blood/config.yaml` and change these settings; the others can stay (see the comments in
`config.yaml`):

| config | what to set | example (cord blood) |
|---|---|---|
| `inputs` | cell table (parquet: clone, cell type, timepoint, experiment), clone -> meta-clone labels (csv), scaling factors (csv) | `inputs/` |
| `timepoints` | timepoint names in the cell table and their days | `Day3: 3`, `Day10: 10`, `Day17: 17` |
| `populations` | populations (cell types merged into each); the first one is the root | 12 cell types, root `HSC/MPP 1` |
| `no_proliferation`, `early` | populations that may not divide; progenitors (no apoptosis) | mature types; HSC/MPP, MEMP, NMP, Early Erythroid |
| `graph` | transition graph: `source: [targets]`, or a graph table such as clotre's `transition_graph.csv` | the CLADES graph |

Remove `keep_groups`, `day0_*` and `clades_rounding`: they only make the example match the CLADES release.

## Results

| file in `results/clades/` | content |
|---|---|
| `input/` | the CLADES input (`kinetics.txt`, `day0.csv`) and the graph (`graph.csv`, `.pdf`) |
| `model/model_last.pt` | the fitted CLADES model |
| `tables/fit_by_row.csv` | observed vs predicted cells per meta-clone and timepoint |
| `tables/rates.csv` | fitted differentiation and net growth rates |
| `tables/fate_prob.csv` | Gillespie: share of founder cells that reach each population |
| `tables/divisions.csv` | Gillespie: mean divisions from the founder to each population |
| `tables/rates_ci.csv` | optional (bootstrap): 95% intervals of the rates |
| `clades_plots/` | the CLADES plots (fit, rates, divisions) |

## Citation

If you use clokin, please cite the method it runs, CLADES (Gao, Barile et al., Nat Commun 2025), and this
repository (https://github.com/loversaber/clokin). A manuscript that uses clokin is in preparation; once it is
published, we would be grateful if you also cite it.

## Contact

Qi Liu (lq2021cambridge@gmail.com)
