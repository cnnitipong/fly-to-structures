# Fly to Structures: project overview (handoff note)

Last updated: 3 November 2026. Read this first; it is self-contained.

## 1. What the project is
The project applies the control organisation of the fruit fly (NeuroMechFly v2, the FlyWire connectome, the male CNS connectome of Berg et al., Cell 2026, and the Walknet leg-coordination rules of Cruse) to adaptive structures. A truss is modelled with a force sensor and a length actuator in every member. Each member corrects its own actuator from its own overload and the signed overload signals of the members within one or two joints, so no central computer is needed. An optional "brain" node broadcasts the worst overload, which reweights the local signals.

- **Authors:** Nitipong Praphaphankul (ORCID 0000-0003-0301-2026) and Chavanont Khosakitchalert (corresponding author, Chavanont.K@chula.ac.th, ORCID 0000-0002-1115-7009).
- **Affiliation:** Architectural Intelligence Research Group, Faculty of Architecture, Chulalongkorn University, 254 Phayathai Road, Pathumwan, Bangkok 10330, Thailand.
- **Code:** https://github.com/cnnitipong/fly-to-structures (MIT licence). The repository is still to be created and uploaded from the zip.
- **Web model:** https://nitipong.com/fly-to-structures. The page is a single HTML file in the repo `cnnitipong/webpage` under `fly-to-structures/index.html` and is deployed by Vercel.

## 2. The two papers (companion pair; each cover letter declares the other)

| | Paper A | Paper B |
|---|---|---|
| Journal | *Structures* (Elsevier), original research | *Engineering Structures*, special issue "Structural Performance, Protection and Recovery under Multi-Hazard Extreme Events", article type "VSI: Multi-Hazard", deadline 31 July 2027 |
| Title | Neighbour-coupled local control of damage-adaptive trusses inspired by fly leg coordination | Fly-inspired neighbour-coupled actuation arrests cascading failure of adaptive trusses under sequential impact and fire |
| Content | Derives the control law and its theory; single-member loss | Impact, then fire, then cooling, with cascading failures; cites Paper A for the method and does not repeat its results |
| Current version | v9: 22 double-spaced pages before references, 10 figures, 2 tables, abstract 249 words | v10 (8 Nov 2026): 28 pages before references (limit 30), 9 figures, 2 tables, abstract 250 words, ~5800 body words. Earlier v6: 29 pages, 12 figures, 2 tables, abstract 246 words; web-style figures, short captions, comparison with alternative strategies, verification against EN 1993-1-2 |
| Source | `paper/tex/main.tex` | `paper/tex_es/main.tex` |
| Older versions | v8 in `paper/tex/main_v8.tex` | v1 in `paper/tex_es/main_v1.tex`; v2 had no parametric study |

Both papers meet the author guides checked on 2 November 2026:
- elsarticle `review` class option, which gives double spacing, plus continuous line numbers;
- CRediT statement, competing interests, funding, data availability and generative-AI declaration, in that order, before the references;
- highlights of 3 to 5 bullets, each at most 85 characters, in a separate file;
- keywords within the limits (at most 7 for Engineering Structures);
- British English throughout.

Still to be confirmed by the authors:
- the CRediT roles (drafted);
- funding (the "no specific grant" sentence is used);
- the AI-declaration wording.

Still to do before submission:
- three suggested reviewers (*Structures*);
- the online competing-interest form;
- a Zenodo DOI for the dataset reference.

## 3. Model and method (both papers)
**Truss model**
- Linear pin-jointed truss: f = f_d + S·δ, with S = K_m B K⁻¹ Bᵀ K_m − K_m.
- S is symmetric (Maxwell reciprocity) and negative semidefinite.

**Control law**
- Masked, scaled descent step: δ_k ← clip(δ_k − γ·Σ_j e_j sgn(f_j) S_jk / f_a,j ÷ Σ_j (S_jk / f_a,j)², ±δmax).
- Overload: e_j = max(0, r_j − r*).
- Settings: γ = 0.2, target r* = 0.95, stroke 5 yield elongations.
- Masks: self-only, 1-hop and 2-hop (members sharing joints), and all members (centralised).

**Brain-level broadcast**
- e_j ← o_j (o_j / o_max)^(p−2), with p = 16. This is p-norm descent, which approaches minimax as p grows.

**Optimum (linear programme, HiGHS)**
- min t subject to |f_d + Sδ| ≤ t·f_a and |δ| ≤ δmax.
- A damage case is recoverable when t* ≤ 1.

**Trusses and damage**
- Cantilevers sized fully stressed at 80 % utilisation with a minimum area of 25 % of the largest; tip load.
- T1: planar 7×4 grid, 81 members.
- T2: planar 13×5 grid, 208 members.
- T3: spatial 7×3×3 grid, 338 members.
- Damage: one of the 12 most loaded members is removed (area × 10⁻³); mirror-image members are de-duplicated.
- Cases: 10 on T1, 8 on T2 and 7 on T3.

**Theory**
- Influence decays with hop distance h: |S_jk|/|S_kk| ≈ 0.53 × 0.36^h, with R² = 0.98.
- The cosine between the local step and the true descent direction averages 0.27, 0.64, 0.85 and 0.93 for 0, 1, 2 and 3 hops. Its minimum at 2 hops is 0.74.
- Self-only control stalls only when the remaining overloaded members are at their actuator stroke.

## 4. Key results
### Paper A
- If the LP optimum is at most 0.9, every controller recovers the truss.
- In the marginal band (LP 0.9–1.0) on T2, self-only control stalls at 1.29 while 2-hop reaches 1.013 and centralised 1.012. 2-hop needs 51 % (T1) to 77 % (T2) fewer links than centralised.
- The brain broadcast with p = 16 shrinks the mean gap to the LP optimum in the hard cases:
  - 1-hop: from 0.31 to 0.04;
  - 2-hop: from 0.09 to 0.03.
- The same holds under 3 further load cases.
- On T3, coupling is not needed after a single member loss.

### Paper B (multi-hazard)
**Model** (`src/multihazard.py`)
- Sequence:
  1. Impact.
  2. 360 control steps.
  3. Fire within 1.5 bays of the impact, rising to θmax (400–700 °C) in 8 increments.
  4. Cooling in 8 increments.
  - Each increment is followed by 120 control steps and a failure check.
- Steel S355 to EN 1993-1-2:
  - yield strength k_y, stiffness k_E and thermal strain;
  - compression capacity k_y·χ_fi(θ)/χ_fi(20), with slenderness λ̄ = 0.5.
- Failure: rupture in tension above f_u/f_y = 1.32; buckling in compression above capacity; members fail one at a time.
- Collapse: displacement above 100 × the intact value, or more than 15 % of members failed.
- Ideal bound: `src/mh_bound.py` (LP).

**Results**
- Without control, the impact alone fails 4.5 / 10.6 / 17.1 members (T1 / T2 / T3) and collapses 20 / 38 / 57 % of cases.
- Any controller arrests the impact cascade in the recoverable cases, except T2 member 33 (a marginal case).
- Mean highest fire temperature survived, recoverable cases (T1 / T2 / T3, °C):

| Controller | T1 | T2 | T3 |
|---|---|---|---|
| No control | 20 | 260 | 20 |
| Self-only | 288 | 235 | 457 |
| 1-hop | 394 | 428 | 514 |
| 2-hop | 450 | 412 | 514 |
| Centralised | 450 | 403 | 507 |
| 2-hop + brain | 440 | 403 | 486 |
| Ideal (LP bound) | 530 | 567 | 600 |

- Thermal expansion alone is fully compensable: the ideal bound survives up to 700 °C. The strength loss of the heated zone sets the limit.
- The brain broadcast does not help under fire: it leaves no margin for the next temperature increment.
- Controlled survivors end with 0 failed members besides the removed one and keep λ/λ0 = 0.83. Re-tuning the actuators restores 1.01–1.07 of the intact capacity.


### Paper B, v3 additions: six structures and a parametric study
**Critical temperature** = highest fire temperature on the grid 300–700 °C (steps of 50) survived with every lower one survived; 20 °C if the truss collapses at the impact or at 300 °C. Base values (mh_param base runs):

| Truss | none | self | 1-hop | 2-hop | centralised | 2-hop + brain | ideal |
|---|---|---|---|---|---|---|---|
| T1 | 152 | 420 | 460 | 450 | 450 | 440 | 530 |
| T2 | 260 | 235 | 428 | 412 | 403 | 403 | 567 |
| T3 | 20 | 457 | 514 | 514 | 507 | 486 | 600 |

**Further structures** (`src/mh_cases.py`, data `mhc_*.json`):
- B1, crossed-diagonal Pratt bridge, 61 members: every impact case is beyond repair, yet nothing collapses (one diagonal ruptures). Critical temperature: none 330, self 398, 2-hop 442 °C.
- R1, space grid roof, 288 members: uncontrolled impact collapses 83 % of cases (23.7 members failed); self-only and 1-hop collapse 25 %; 2-hop, centralised and brain 0 %. Critical temperature: self 198, 2-hop 374, centralised 414, brain 438, ideal 546 °C.
- F1, braced frame, 78 members: uncontrolled impact collapses 100 %, controllers 25 %. Critical temperature: self 294, 2-hop 349, ideal 412 °C.

**Parametric study** (`src/mh_param.py`, data `mhp_T1/T2/T3(b).json`): nine parameters, one at a time, on T1 and T2, with a subset on T3.
- Governing:
  - load ratio in fire: T2 2-hop 412 → 625 → 700 °C at 1.0 / 0.7 / 0.5;
  - fraction actuated: 412 → 332 → 252 °C at 1.0 / 0.5 / 0.25; self-only falls below no control;
  - response time (30 steps per increment): 370 °C, centralised 315, brain 273;
  - sensor noise of 10 %: 340 °C.
- Minor: zone radius, stroke (matters only for self-only), heating increments, target (r* = 0.85 helps the brain: 420 °C), slenderness.
- Over all runs, failed members at the critical temperature: uncontrolled 6.9 / 16.2 (T1 / T2), self-only 3.8 / 7.4, 2-hop 0.7 / 0.4.

**Figures:** `figMH_g` (parametric grid), `figMH_h` (structures), `figMH_i` (sensitivity). **Table:** `table_cases.tex`.

The web page has sliders for zone radius, load ratio, stroke, target, slenderness and actuated fraction, plus cards for the six structures and nine parameters.


**v4 figure style:** Paper B figures use the web style. `src/webstyle.py` defines it:
- colours: ink #141414, pink #DE5C8E for overload and key series, light grids;
- font: Inter;
- truss drawings as on the web: tension solid, compression dashed, pink over the limit, open circles on actuated members, heated zone as a pink band.

`src/mh_figs_web.py` makes all Paper B figures. Three of them are new in v4:
- `figMH_j`: theory — thermal strain is reversible by actuation, strength loss is not;
- `figMH_k`: failure cascade without control vs stress states with two-hop control, T2 member 103 at 450 °C;
- `figMH_l`: scatter of critical temperature over all cases of the six structures, and repair demand against load ratio.

`figMETH_B` is the control-loop figure with Paper B's equation numbers. Paper A stays greyscale.


**v6 comparison with alternative strategies** (`src/mh_compare.py`, data `mhx_T1/T2.json`, figure `figMH_m`), recoverable cases of T1 / T2. Mean critical temperature in °C, with mean failed members in brackets:

| Strategy | T1 | T2 |
|---|---|---|
| Two-hop law | 450 (0) | 412 (0) |
| Online centralised LP, intact | 460 (0) | 412 (0) |
| Online centralised LP, computer lost at fire onset | 76 | 243 |
| Heated members lose their devices: two-hop | 238 | 218 |
| Heated members lose their devices: centralised LP | 172 | 252 |
| ADMM, same message rounds | 460 (0) | 252 (3 of 6 collapse at the impact) |
| ADMM, quarter of the rounds | more failures | more failures |
| Sequential DMPC (two-hop) | 360 | 75 (5 of 6 collapse) |
| Passive ×1.25 / ×1.5 / ×2 steel | 400 / 490 / 580 (7–8) | 508 / 533 / 608 (11–14) |
| Fire protection, η = 0.5 | 444 | 423 (2 of 6 impact collapses) |

- Strengthening cannot stop thermal failures: restrained thermal forces scale with stiffness, so their ratio to capacity does not fall.
- Verification: the single-member critical temperature matches the EN 1993-1-2 clause 4.2.4 formula within 5 °C (μ0 = 0.8: 491 vs 496 °C; 0.7: 526 vs 526; 0.5: 590 vs 585).
- Jacobi (parallel) DMPC and full-move Gauss–Seidel diverged in tests; only sequential single-variable DMPC was kept.

### Paper B, v7 (revision after three simulated reviews, `tex_es/REVIEWS_v6.md`, `tex_es/RESPONSE_v7.md`)
- **New Fig. 1:** 3D insect with Walknet rules and the truss analogue (`src/fig_insect3d.py`, figINSECT).
- **New Sec. 4.8, time-domain fire** (`src/mh_time.py`, `mh_time_fig.py`, figMH_n, data `mht_*.json`):
  - ISO 834 heating then EN 1991-1-2 Annex A cooling; EN 1993-1-2 4.2.5.1 and 4.2.5.2 steel temperatures.
  - CHS sections with D/t = 20, A_p/V from 89 to 177 1/m; 20 mm protection.
  - 3 m bays, 8000 mm2 largest member, stroke 25 to 36 mm, one control step every 2.5 s.
- **Results, protected, load ratio 0.6.** Mean fire resistance in minutes (T1, T2, T3, B1, R1, F1):

  | Controller | T1 | T2 | T3 | B1 | R1 | F1 |
  |---|---|---|---|---|---|---|
  | none | 54 | 80 | 34 | 61 | 19 | 2 |
  | self | 57 | 100 | 90 | 64 | 50 | 46 |
  | 2-hop | 78 | 145 | 214 (lower bound) | 66 | 80 | 60 |
  | central | 78 | 125 | 214 | 66 | 88 | 60 |

  - Damage-free resistance with 2-hop control is 1.4 to 2.7 times that of self-only control on five systems.
  - Paired win / tie / loss of 2-hop control:

    | Against | Fire resistance | Damage-free resistance |
    |---|---|---|
    | none | 39 / 13 / 0 | not stated |
    | self | 30 / 22 / 0 | 37 / 15 / 0 |
    | central | 1 / 48 / 3 | not stated |
    | brain | 2 / 47 / 3 | not stated |
    | online LP | 1 / 31 / 1 | not stated |

- **Other loads and protection.**
  - Full load, T1 and T2: none 6 and 28 min; self 30 and 25 min; 2-hop 39 and 40 min.
  - Unprotected T1: none 5 min, self 7 min, 2-hop 10 min.
- **New Sec. 4.9, robustness** (`src/mh_robust.py`, `mhr_*.json`):
  - Rupture ratio 1.0, 1.15 or 1.32: 2-hop control moves by 10 C or less; the ranking holds.
  - Collapse threshold 30 percent: no change.
  - Post-buckling residual of 30 percent: self-only control survives 20 to 46 C hotter than 2-hop (480 vs 460 C on T1, 483 vs 437 C on T2) but with 2.3 to 3.4 times more failed members. Reported openly.
- **Text changes.**
  - Communication and computation stated for each method; rejected ADMM and DMPC settings listed.
  - Physical scale given in Sec. 3; novelty versus the companion paper stated.
- **Removed:** figMH_e and figMH_i.
- **Length:** abstract 246 words; 33 pages before references (review option).
- **Outputs:** `outputs/final/..._v7.pdf` and `_v7_Overleaf.zip`; user folder `1_EngStruct_MultiHazard_v7`.

### Paper B v8 and Paper A v10 (citation audit, 5 Nov 2026)
- Rule adopted: cite only works whose PDF is in `3_source_papers` (or `3_source_papers/Additional`), standards excepted.
- Paper B: 14 references without a PDF removed (list in `tex_es/refs_unused_noPDF.bib`), 24 checked works added from the Additional folder; every claim attached to a citation was checked against the PDF text.
- Paper A v10: sobek2001, siljak1991 and durr2004 removed from the citations (no PDF); berg2026 metadata confirmed from the Cell PDF (189, 5504-5526, doi 10.1016/j.cell.2026.08.015); demko1984 PDF now on file.
- Paper B text rewritten for a plainer, human voice; figure citation order checked (all 11 figures cited in order); abstract 248 words; 35 pages before references in review layout.
- ADMM now has no citation because Boyd et al. 2011 has no PDF on file (free download); add it back when downloaded.
- Spreadsheet `3_source_papers/FlyToStructures_citation_pdfs_v5.xlsx`: cited list with PDF file names, removed list with replacements, and the downloaded-but-unused files with reasons.
- Figures 7, 8, 10 and 11 redrawn (bridge loads, stacked scatter, hatched T2 bars, counts in bars).

### Paper B v9 (8 Nov 2026): OpenSees verification and capacity correction (`tex_es/RESPONSE_v9.md`)
- **OpenSees model** (`src/fe_verify.py`, `fe_run.py`, `fe_member.py`, `fe_fig.py`, Fig. 12): corotational fibre beams with Steel01Thermal, bow L/1000, cold actuator segment with InitStrainMaterial, alternate-path removal in 40 steps, fire in 5 C steps, closed-loop controller.
  - 24 of 34 critical temperatures within 50 C of the linear model, mean difference 2 C (T1 all cases, F1 five cases, T2 two cases).
  - Control arrests the cascade in OpenSees too, but the advantage of two-hop over self-only shrinks (buckled members keep load).
- **Compressive capacity corrected:** `multihazard.kc` is now the OpenSees member resistance relative to 20 C (`data/fe_capacity.json`, slenderness 0.2/0.5/1.0); old relative EN factor kept as `kc_en`. Rupture limit follows EN 1993-1-2 Annex A (`multihazard.ru`). Grid 150 to 700 C. All analyses rerun; v8 data in `data/v8/`.
- **New headline numbers (v9):**

  | Truss | none | self | 2-hop | central | ideal |
  |---|---|---|---|---|---|
  | T1 | 174 | 330 | 370 | 390 | 430 |
  | T2 | 257 | 257 | 395 | 395 | 500 |
  | T3 | 39 | 357 | 393 | 393 | 536 |
  | B1 | 189 | 225 | 229 | 229 | n/a |
  | R1 | 20 | 163 | 251 | 285 | 462 |
  | F1 | 20 | 169 | 174 | 186 | 217 |

  - 2-hop minus self over 51 cases: +48 C [28, 71], p = 6e-5.
  - ISO 834 protected at load ratio 0.6: +27 min [17, 39] over self-only; never shorter (31/20/0).
- **Statistics:** `src/mh_stats.py` -> `data/mh_stats.json`. All text numbers: `src/paper_numbers.py`.
- **Length:** 41 pages before references (review layout); abstract 250 words.

### Paper B v10 (8 Nov 2026): length compliance (RESPONSE_v10.md)
- Eng Struct limit: 30 pages (12 pt, double spacing) excluding references. v9 had 38; v10 has 28 (refs start p. 29).
- Removed figMETH_B, figMH_a, figMH_c/d, figMH_l; Figs 2 and 3 side by side; large figures 0.6 to 0.86 text width; float fractions relaxed.
- Text condensed from 8178 to ~5800 words; numbers unchanged. Full v9 text kept as tex_es/main_v9_full.tex.
- The v9 Overleaf zip was empty; v10 zip rebuilt and tested.

### Paper B v11 (9 Nov 2026): OpenSees with rupture on all planar systems, mechanism fix (RESPONSE_v11.md)
- Linear model bug fixed: failed members at 1e-3 stiffness could hold up a mechanism below the 100x displacement criterion. Now collapse if failed set leaves a mechanism (check with 1e-8 stiffness). Whole linear pipeline rerun; old data in data/v9b/.
- New headline: uniform fire 2-hop vs self +72 C [46,100] over 39 cases (p=2e-5); ISO 834 +39 min [27,54], 35/39 longer, none shorter. B1: every impact case collapses under every controller (no fire cases). Strengthening: only x2 steel matches 2-hop, with 3-4 failed members.
- OpenSees (fe_verify.py): tension rupture removes member (force ramped out), snap-through removal, Penalty constraints for partly fixed joints (B1). Planar systems: T1 all, F1 all, T2 cases 1,2,5, B1 impact 36 runs. 39/51 within 50 C, mean +21 C; 2-hop > none in 15/17; 2-hop vs self 3/13/1, +15 C. figFE2 = deformed shapes (T2 case 103).
- 3D (T3, R1) attempted but impractical (static Newton fails each step, 10-40 min/run); stated as limitation.
- 29.3 pages before references (limit 30). Abstract 247 words.

## 5. Where everything is
**User folder:** `/Users/pp/Documents/Personal/CU/Research/Fly to Structures/`
- `1_current_submission_v1` … `v9_Structures`: Paper A PDFs and Overleaf zips. The latest is v9.
- `1_EngStruct_MultiHazard_v1` … `v6`: Paper B. The latest is v6 (adds the comparison with other strategies).
- `2_code_and_data/fly-to-structures-github.zip`: the full repository. It contains:
  - `src/`, `data/*.json`, `figures/panels/`, `web/index.html` and `tests/` (4 pytest tests);
  - the CI workflow, README, LICENSE and CITATION.cff;
  - `run_all.sh`, which reproduces everything.
- `3_source_papers`: the downloaded PDFs, SOURCE_PAPERS_NOTES.md and the citation spreadsheet.
- `4_web/fly-to-structures/index.html`: the live web model.
- `fly-brain-to-structures-notes.md`: the detailed working log, sections 1 to 16.

**Key scripts in `src/`**
- Core: `model.py` (Truss, sensitivities, hop masks, control), `run_all.py` + `run_all_helpers.py`, `minimax*.py` (brain broadcast), `generalise.py`, `hop_sweep.py`.
- Tables: `make_tables.py`.
- Figures: `fix_figures.py`, `fig14_grid.py`.
- Multi-hazard: `multihazard.py`, `mh_bound.py`, `mh_summary.py`, `mh_table.py`, `mh_figures.py`, `mh_param.py`, `mh_cases.py`, `mh_param_figs.py`, `mh_compare.py`, `mh_compare_fig.py`, `webstyle.py`, `mh_figs_web.py`.

**Web model**
- Sections: idea; input; model; control law; results; 06 multi-hazard; code.
- The JavaScript port matches the Python results exactly. Examples:
  - T2 member 33: 1-hop 1.099, 2-hop 1.063, centralised 1.061;
  - multi-hazard, T2 member 103 at 450 °C: no control fails 23 members, every controller fails 0.

## 6. House style and working preferences
- Use few tokens; work fast; verify every number against the data before reporting.
- Figures: greyscale, no overlapping text or arrows, every panel checked. No supplementary material: everything goes in the main text.
- Prose: plain; no em dashes or arrows in prose; avoid "genuinely", "honestly" and "straightforward".
- The web page follows the nitipong.com style: fonts Newsreader / Inter / JetBrains Mono, pink #DE5C8E, sharp corners.

## 7. Known limits and next steps
**Model limits:**
- The analysis is quasi-static and linear.
- The impact is an instantaneous member loss.
- The fire heats a uniform zone, with no heat transfer.
- The actuators are assumed protected during the fire.
- Every member is actuated.

**Future work:**
- a consensus term between neighbours to reduce actuation;
- a model-based second stage after the local response;
- dynamic and nonlinear analysis;
- partial actuation;
- an experimental prototype.

**Publication steps:**
1. Create the GitHub repository and upload the zip.
2. Deploy the web page.
3. Get a Zenodo DOI.
4. Confirm the declarations.
5. Submit Paper A first, then Paper B.
