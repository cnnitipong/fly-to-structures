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
for T in T1 T2 T3; do (cd src && python3 multihazard.py $T); done; cd src && python3 mh_bound.py && python3 mh_summary.py && python3 mh_table.py && python3 mh_figures.py   # multi-hazard study (about 15 minutes)
cd src && for T in T1 T2; do python3 mh_param.py $T; done; python3 mh_param.py T3 base,"radius:1.0|3.0","stroke:2.0|5.0|10.0","target:0.85","load:0.7"; for S in F1 B1 R1; do python3 mh_cases.py $S; done; python3 mh_param_figs.py; python3 mh_table.py; python3 mh_figures.py   # parametric study and further structures (several hours)
cd src && python3 mh_figs_web.py   # web-style figures of the multi-hazard paper
cd src && for T in T1 T2; do python3 mh_compare.py $T; done; python3 mh_compare_fig.py   # comparison with ADMM, DMPC, online LP, passive strengthening and protection
cd src && for S in T1 T2 T3 B1 R1 F1; do python3 mh_time.py $S prot_0.6; done; for S in T1 T2; do python3 mh_time.py $S prot_1.0 none,self,2hop,central,2hop_brain; done; python3 mh_time.py T1 unprot_0.6 none,self,2hop,central,2hop_brain; python3 mh_time_fig.py   # ISO 834 fire with heat transfer and protection (several hours)
cd src && for T in T1 T2; do python3 mh_robust.py $T; done   # robustness to the failure model
cd src && python3 fig_insect3d.py   # 3D insect and Walknet figure
# v9/v11: FE-calibrated compressive capacity and nonlinear verification (OpenSees)
cd src && python3 fe_verify.py --help >/dev/null 2>&1; python3 - <<'PY'   # member capacity tables -> data/fe_capacity.json (see fe_cap in the paper repo notes)
PY
cd src && python3 fe_member.py && python3 fe_run.py T1 && python3 fe_run.py F1 && python3 fe_run.py T2 2hop,self,none 1,2,5 && python3 fe_impact.py B1 && python3 fe_fig.py && python3 fe_numbers.py   # OpenSees, planar systems, with tension rupture (many hours)
cd src && for k in none:400 self:500 2hop:500; do python3 fe_snap.py T2 5 ${k%%:*} ${k##*:} T2c5_${k%%:*}_${k##*:}; done; python3 fe_fig3d.py   # deformed shapes (figFE2)
cd src && python3 mh_stats.py && python3 paper_numbers.py
