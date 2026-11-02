<p align="center"><img src="figures/panels/figOV_a.png" width="88%" alt="A truss loses one member and its neighbours become overloaded"></p>

<h1 align="center">fly-to-structures</h1>
<p align="center"><b>Neighbour-coupled local control for damage-adaptive trusses, inspired by the fly brain and insect leg coordination</b></p>

<p align="center">
<a href="https://nitipong.com/fly-to-structures"><img src="https://img.shields.io/badge/live%20demo-nitipong.com-DE5C8E" alt="live demo"></a>
<img src="https://img.shields.io/badge/python-3.10%2B-141414" alt="python">
<img src="https://img.shields.io/badge/deps-numpy%20%7C%20scipy%20%7C%20matplotlib-6b6b6b" alt="dependencies">
<img src="https://img.shields.io/badge/license-MIT-6b6b6b" alt="MIT">
<a href="https://github.com/cnnitipong/fly-to-structures/actions"><img src="https://github.com/cnnitipong/fly-to-structures/actions/workflows/tests.yml/badge.svg" alt="tests"></a>
</p>

<p align="center"><a href="https://nitipong.com/fly-to-structures">Interactive model</a> · <a href="#quick-start">Quick start</a> · <a href="#method">Method</a> · <a href="#results">Results</a> · <a href="#citation">Citation</a></p>

## Contents
1. [Why](#why) 2. [Quick start](#quick-start) 3. [Method](#method) 4. [Results](#results) 5. [Repository](#repository) 6. [Web model](#web-model) 7. [Citation](#citation)

## Why
When a member of an adaptive truss fails, its neighbours are overloaded. Most adaptive structures recover with a central controller that holds a model of the whole structure. A fruit fly coordinates six legs without one: the brain sends a few descending signals and each leg reacts to signed signals from its neighbours. This repository transfers that organisation to a truss in which every member has a force sensor and a length actuator.

| Question | Answer from the study |
|---|---|
| Does self-only control work? | Only when the damage is easy (best possible peak ratio below 0.9). |
| How far must a member listen? | Two joints. Beyond two hops the result does not improve. |
| What does the brain level add? | One broadcast of the worst overload brings 1-hop and 2-hop control within 0.03 to 0.04 of the best possible result. |

## Quick start
```bash
git clone https://github.com/cnnitipong/fly-to-structures.git
cd fly-to-structures
pip install -r requirements.txt
pytest -q          # two checks: properties of S and one result of the paper
./run_all.sh       # reproduces every number, table and figure (about 20 minutes)
```

## Method
```mermaid
flowchart LR
  A[Size members<br/>80% utilised] --> B[Remove one member]
  B --> C[Sensitivities S<br/>f = f_d + S delta]
  C --> D[Choose who listens<br/>h = 0, 1, 2 or all]
  D --> E[Local update of each actuator<br/>optional brain broadcast]
  E --> F[Compare with the LP optimum]
```

<p align="center"><img src="figures/panels/figMETH.png" width="92%" alt="Method at a glance"></p>

**Structure.** Member forces depend linearly on the actuator elongations,

$$\mathbf f=\mathbf f_d+\mathbf S\boldsymbol\delta,\qquad \mathbf S=\mathbf K_m\mathbf B\mathbf K^{-1}\mathbf B^{\mathsf T}\mathbf K_m-\mathbf K_m ,$$

where $\mathbf S$ is symmetric (Maxwell reciprocity) and negative semidefinite.

**Local law.** Member $k$ hears the overload signals $e_j$ of the members $j\in\mathcal N_h(k)$ within $h$ joints and takes a scaled step,

$$\delta_k\leftarrow\mathrm{clip}\Big(\delta_k-\gamma\,\frac{\sum_{j\in\mathcal N_h(k)} e_j\,\mathrm{sgn}(f_j)\,S_{jk}/f_{a,j}}{\sum_{j\in\mathcal N_h(k)}(S_{jk}/f_{a,j})^2}\Big),\qquad e_j=\max(0,r_j-r^\ast).$$

**Brain level** (from the complete male fly CNS connectome, brain plus nerve cord). One broadcast of the worst overload $o_{\max}$ reweights the signals, $e_j=o_j(o_j/o_{\max})^{p-2}$, which is gradient descent on $\sum_j o_j^{\,p}$ and approaches the minimax optimum as $p$ grows.

**Best possible result.** The LP optimum $t^\ast=\min t$ subject to $|f_{d,j}+\mathbf s_j^{\mathsf T}\boldsymbol\delta|\le t\,f_{a,j}$ and $|\delta_k|\le\delta_{\max,k}$ (solved with HiGHS).

**Why two hops.** The influence of an actuator decays geometrically, $|S_{jk}|/|S_{kk}|\approx0.53\times0.36^{h}$, and the two-hop direction stays a descent direction (cosine with the gradient at least 0.74 in all sampled states).

## Results
<p align="center"><img src="figures/panels/figOV_c.png" width="42%" alt="Result for the marginal case"> <img src="figures/panels/fig11_a.png" width="42%" alt="Two hops are enough"></p>

| Mean distance from the best possible peak ratio, hard cases | self-only | 1-hop | 2-hop | all members |
|---|---|---|---|---|
| tip load, T1 and T2 (6 cases), no brain | 0.57 | 0.31 | 0.09 | 0.10 |
| tip load, with brain broadcast, $p=16$ | 0.13 | 0.04 | 0.03 | 0.04 |
| three other load cases on T2 (14 cases), no brain | 0.36 | 0.17 | 0.07 | 0.09 |
| three other load cases, with brain broadcast, $p=16$ | 0.08 | 0.04 | 0.03 | 0.03 |

Two-hop control needs 51 to 77 percent fewer communication links than centralised control. On the redundant spatial truss every scheme recovers and coupling is not needed.

## Repository
```
src/model.py            truss model, sensitivities, hop masks, local control law
src/run_all.py          damage cases on T1, T2, T3 with four masks and the LP optimum
src/run_all_helpers.py  member sizing and LP optimum
src/minimax*.py         brain-level reweighting (p = 2, 4, 8, 16)
src/generalise.py       other load cases on T2
src/hop_sweep.py        communication radius 0 to 5
src/*figures*.py        every figure panel of the paper -> figures/panels/
src/make_tables.py      LaTeX table bodies -> tex/
data/                   all computed results (JSON)
web/index.html          interactive model (single file)
tests/                  pytest checks
```

## Web model
The same model runs in the browser at **https://nitipong.com/fly-to-structures**: choose the truss, the damaged member, how far members listen and the brain exponent $p$, and watch the stress state recover. Its results match the Python code exactly (for example T2, member 33: 1-hop 1.099, 2-hop 1.063, centralised 1.061). See `docs/DEPLOY.md`.

## Citation
```bibtex
@unpublished{praphaphankul2026fly,
  author = {Praphaphankul, Nitipong and Khosakitchalert, Chavanont},
  title  = {Neighbour-coupled local control for damage-adaptive truss structures inspired by the fly brain and insect leg coordination},
  note   = {Manuscript in preparation},
  year   = {2026},
  url    = {https://github.com/cnnitipong/fly-to-structures}
}
```

Built on NeuroMechFly v2 (Wang-Chen et al., *Nature Methods* 2024), the FlyWire connectome (Dorkenwald et al., *Nature* 2024), the male CNS connectome (Berg et al., *Cell* 2026) and Walknet (Cruse 1990; Schilling et al. 2013).

MIT licence · Nitipong Praphaphankul ([ORCID](https://orcid.org/0000-0003-0301-2026)) and Chavanont Khosakitchalert ([ORCID](https://orcid.org/0000-0002-1115-7009), corresponding, Chavanont.K@chula.ac.th) · Architectural Intelligence Research Group, Faculty of Architecture, Chulalongkorn University
