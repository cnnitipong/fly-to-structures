# fly-to-structures

Code and data for our work on damage-adaptive steel trusses controlled the way an insect coordinates its legs. Every member carries an actuator, and each actuator reacts only to the overload of the members within one or two joints of it. There is no central controller.

Interactive version: https://nitipong.com/fly-to-structures

![A truss loses one member and its neighbours become overloaded](figures/panels/figOV_a.png)

## Running it

```bash
git clone https://github.com/cnnitipong/fly-to-structures.git
cd fly-to-structures
pip install -r requirements.txt      # numpy, scipy, matplotlib
pytest -q
./run_all.sh                         # all results and figures; the multi-hazard and OpenSees parts take hours
```

The OpenSees check needs `pip install -r requirements-fe.txt` (Python 3.12).

## Model

Member forces are linear in the actuator elongations,

$$\mathbf f=\mathbf f_d+\mathbf S\boldsymbol\delta,\qquad \mathbf S=\mathbf K_m\mathbf B\mathbf K^{-1}\mathbf B^{\mathsf T}\mathbf K_m-\mathbf K_m .$$

After a member is lost, member $k$ looks at the overloads $e_j=\max(0,r_j-r^\ast)$ of the members $j$ within $h$ joints and updates its own actuator,

$$\delta_k\leftarrow\mathrm{clip}\Big(\delta_k-\gamma\,\frac{\sum_{j} e_j\,\mathrm{sgn}(f_j)\,S_{jk}/f_{a,j}}{\sum_{j}(S_{jk}/f_{a,j})^2}\Big).$$

We compare $h=0$ (self-only), 1, 2 and all members against the LP optimum. A single broadcast of the largest overload, $e_j=o_j(o_j/o_{\max})^{p-2}$, plays the part of the brain.

![Method](figures/panels/figMETH.png)

## Results, single member loss

Mean distance from the best possible peak ratio over the hard cases:

| | self-only | 1-hop | 2-hop | all |
|---|---|---|---|---|
| tip load, T1 and T2 | 0.57 | 0.31 | 0.09 | 0.10 |
| tip load, with broadcast ($p=16$) | 0.13 | 0.04 | 0.03 | 0.04 |
| other load cases on T2 | 0.36 | 0.17 | 0.07 | 0.09 |
| other load cases, with broadcast | 0.08 | 0.04 | 0.03 | 0.03 |

Listening two joints away is enough; going further does not help. Two-hop control needs 51 to 77 % fewer links than centralised control.

## Results, impact then fire then cooling

An impact removes a member, the zone around it is heated (EN 1993-1-2, S355) and then cools. Members rupture in tension or buckle, one at a time, so failures can cascade. We ran this on six trusses (61 to 338 members), with a parametric study, ISO 834 heating with protection, and comparisons with strengthening, fire protection, centralised LP, DMPC and ADMM.

![Survival against fire temperature](figures/panels/figMH_c.png)

| Mean over cases | no control | self-only | 2-hop | centralised | LP bound |
|---|---|---|---|---|---|
| members lost to the impact, T1 / T2 / T3 | 4.5 / 10.6 / 17.1 | 2.8 / 3.0 / 0 | 2.8 / 2.8 / 0 | 2.4 / 2.8 / 0 | |
| highest fire survived (°C), T1 / T2 / T3 | 20 / 260 / 20 | 288 / 235 / 457 | 450 / 412 / 514 | 450 / 403 / 507 | 530 / 567 / 600 |

The planar systems T1, T2 and F1 were rerun in OpenSees with fibre beam-column elements (`src/fe_verify.py`, `src/fe_run.py`). 49 of 60 critical temperatures agree with the linear model within 50 °C. The spatial OpenSees model stops converging at about 180 °C, so it is not used.

![OpenSees results](figures/panels/figFE2.png)

## Files

```
src/model.py           truss, sensitivity matrix S, hop masks, control law
src/run_all.py         single member loss on T1, T2, T3 (results.json)
src/minimax*.py        broadcast reweighting
src/multihazard.py     impact, fire and cooling with rupture and buckling
src/mh_*.py            bound, parametric study, further structures, comparisons, ISO 834, figures
src/fe_*.py            OpenSees model and its figures
tex/                   manuscripts and table bodies
data/                  computed results (JSON)
web/index.html         the interactive model
```

## Credits

The control idea draws on NeuroMechFly v2 (Wang-Chen et al., Nature Methods 2024), the FlyWire connectome (Dorkenwald et al., Nature 2024) and Walknet (Schilling et al., Biological Cybernetics 2013).

Nitipong Praphaphankul and Chavanont Khosakitchalert, Chulalongkorn University. MIT licence.
