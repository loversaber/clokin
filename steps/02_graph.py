#!/usr/bin/env python3
"""Step 2: transition graph for CLADES from the `graph` section of the config.

`graph` lists the edges (source: [targets]), or is the path of a graph table (populations x populations, 1 = source
-> target; e.g. the transition_graph.csv of clotre, or a CLADES graph table).
Optional `edges_table`: a table of candidate edges with evidence (clotre candidate_edges.csv: source, target, status,
clonal_share, paga, ...); it is copied with a column `use` (1 = in the graph), and its clonal shares decide under
which parent a population is drawn in graph.pdf.

usage: python steps/02_graph.py config.yaml

writes work/data/graph_table.csv (populations x populations, 1 = source -> target), work/data/graph.pdf (the graph as
a hierarchy tree) and, with edges_table, work/data/edges_used.csv.
Every population other than the root (the first population) must be reachable from the root.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import load
import hierarchy_plot

cfg_path, repo, cfg, run = load(sys.argv[1])
pops = list(cfg['populations'])
(run / 'data').mkdir(parents=True, exist_ok=True)

if isinstance(cfg['graph'], str):
    g = pd.read_csv(repo / cfg['graph'], index_col=0).loc[pops, pops].astype(float).astype(int)
    np.fill_diagonal(g.values, 0)
    order = [(a, b) for a in pops for b in pops if g.loc[a, b]]
    print(f"graph: {cfg['graph']}")
else:
    g = pd.DataFrame(0, index=pops, columns=pops, dtype=int)
    order = []
    for a, bs in cfg['graph'].items():
        for b in bs:
            assert a in pops and b in pops, f'unknown population in graph: {a} -> {b}'
            assert a != b, f'self edge {a}'
            g.loc[a, b] = 1
            order.append((a, b))

seen, todo = {pops[0]}, [pops[0]]
while todo:
    a = todo.pop()
    for b in g.columns[g.loc[a] == 1]:
        if b not in seen:
            seen.add(b)
            todo.append(b)
unreached = [p for p in pops if p not in seen]
assert not unreached, f'not reachable from {pops[0]}: {unreached}'
g.to_csv(run / 'data' / 'graph_table.csv')
used = set(order)
print(f'{len(used)} edges, all {len(pops)} populations reachable from {pops[0]}')

share = None
if cfg.get('edges_table'):
    edges = pd.read_csv(repo / cfg['edges_table'])
    edges = edges.drop(columns=[c for c in ['use'] if c in edges])
    share = {(e.source, e.target): (np.inf if np.isnan(e.clonal_share) else e.clonal_share) for e in edges.itertuples()}
    edges['use'] = [int((a, b) in used) for a, b in zip(edges.source, edges.target)]
    extra = used - set(zip(edges.source, edges.target))
    if extra:
        edges = pd.concat([edges, pd.DataFrame([{'source': a, 'target': b, 'status': 'not a candidate', 'use': 1}
                                                for a, b in sorted(extra)])], ignore_index=True)
    edges.to_csv(run / 'data' / 'edges_used.csv', index=False)
    pd.set_option('display.width', 200)
    print(edges.groupby(['status', 'use']).size().unstack(fill_value=0).to_string())
    weak = edges[(edges.use == 1) & ~edges.status.isin(['agree'])]
    print('\nused edges without clonal + PAGA agreement:')
    print(weak[['source', 'target', 'status', 'clonal_share', 'paga']].to_string(index=False))

hierarchy_plot.draw(order, pops[0], cfg.get('hierarchy_order', pops), cfg.get('abbr', {}), cfg.get('colors', {}),
                    run / 'data' / 'graph.pdf', 'HSPC differentiation hierarchy tree (graph used by CLADES)', share)
