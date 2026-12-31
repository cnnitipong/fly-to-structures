#!/usr/bin/env bash
# Rebuild every result, table and figure. The first block takes about 20 minutes;
# the multi-hazard and OpenSees blocks take several hours.
set -e
cd "$(dirname "$0")/src"

# single member loss
python3 run_all.py
python3 make_figures.py; python3 fly_figure.py; python3 steps_figures.py
python3 hop_sweep.py
python3 new_figures.py
python3 minimax.py; python3 minimax2.py; python3 self_broadcast.py
python3 fig13.py
for L in uniform mid_bottom three_bottom; do python3 generalise.py $L; done
python3 make_tables.py
python3 clarity_figures.py; python3 theory_fig.py; python3 fix_figures.py; python3 fig14_grid.py

# impact, fire and cooling
for T in T1 T2 T3; do python3 multihazard.py $T; done
python3 mh_bound.py; python3 mh_summary.py; python3 mh_table.py; python3 mh_figures.py
for T in T1 T2; do python3 mh_param.py $T; done
python3 mh_param.py T3 base,"radius:1.0|3.0","stroke:2.0|5.0|10.0","target:0.85","load:0.7"
for S in F1 B1 R1; do python3 mh_cases.py $S; done
python3 mh_param_figs.py; python3 mh_table.py; python3 mh_figures.py
python3 mh_figs_web.py
for T in T1 T2; do python3 mh_compare.py $T; done; python3 mh_compare_fig.py
for S in T1 T2 T3 B1 R1 F1; do python3 mh_time.py $S prot_0.6; done
for S in T1 T2; do python3 mh_time.py $S prot_1.0 none,self,2hop,central,2hop_brain; done
python3 mh_time.py T1 unprot_0.6 none,self,2hop,central,2hop_brain; python3 mh_time_fig.py
for T in T1 T2; do python3 mh_robust.py $T; done
python3 mh_prototype.py; for S in T1 T2 T3 R1 F1; do python3 mh_diagnosis.py $S; done
python3 fig_insect3d.py; python3 truss_figures.py

# OpenSees (needs requirements-fe.txt)
python3 fe_member.py
python3 fe_run.py T1; python3 fe_run.py F1; python3 fe_run.py T2 2hop,self,none 1,2,5
python3 fe_impact.py B1; python3 fe_fig.py; python3 fe_numbers.py
for k in none:400 self:500 2hop:500; do python3 fe_snap.py T2 5 ${k%%:*} ${k##*:} T2c5_${k%%:*}_${k##*:}; done
python3 fe_fig3d.py; python3 fe_fig_ansys.py; python3 fe_macros.py

python3 mh_stats.py; python3 paper_numbers.py
