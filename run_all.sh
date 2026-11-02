#!/usr/bin/env bash
# Reproduce every number, table and figure of the paper (about 20 minutes on a laptop).
set -e
cd "$(dirname "$0")/src"
python3 run_all.py            # damage cases, four masks, LP optimum            -> data/results.json
python3 make_figures.py; python3 fly_figure.py; python3 steps_figures.py
python3 hop_sweep.py          # communication radius 0..5                        -> data/hop_sweep.json
python3 new_figures.py
python3 minimax.py; python3 minimax2.py; python3 self_broadcast.py   # brain-level reweighting -> data/minimax*.json
python3 fig13.py
for L in uniform mid_bottom three_bottom; do python3 generalise.py $L; done   # other load cases
python3 make_tables.py        # LaTeX table bodies                               -> tex/
python3 clarity_figures.py; python3 theory_fig.py; python3 fix_figures.py ; python3 fig14_grid.py
