import sys, json, pathlib, numpy as np
ROOT = pathlib.Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT / "src"))
from model import Truss, hop_mask, control

def damaged_T1(e=27):
    R = json.load(open(ROOT / "data" / "results.json"))["T1"]
    T = Truss(tuple(R["shape"]), R["load_nodes"]); A = np.array(R["A"]); Ad = A.copy(); Ad[e] *= 1e-3
    return T, A, Ad, R

def test_sensitivity_is_symmetric_negative_semidefinite():
    T, A, Ad, _ = damaged_T1(); S = T.sens(Ad)
    assert np.abs(S - S.T).max() < 1e-8 * np.abs(S).max()
    assert np.linalg.eigvalsh((S + S.T) / 2).max() < 1e-8 * np.abs(S).max()
    assert (np.diag(S) < 0).all()

def test_two_hop_result_matches_paper():
    T, A, Ad, R = damaged_T1(27); act = Ad > 1e-2 * A; fd = T.forces(Ad); S = T.sens(Ad)
    o = control(fd, S, Ad, 1.0, hop_mask(T.NB, 2), active=act, dmax=5.0 * T.L)
    ref = [c for c in R["cases"] if c["removed"] == 27][0]["2hop"]["final"]
    assert abs(o["final"] - ref) < 1e-6


def test_en1993_fire_factors():
    import multihazard as mh
    assert abs(float(mh.ky(500)) - 0.78) < 1e-12 and abs(float(mh.kE(600)) - 0.31) < 1e-12
    assert abs(float(mh.kc(20)) - 1.0) < 1e-12 and float(mh.kc(600)) < float(mh.ky(600))
    assert abs(float(mh.eth(600.0)) * mh.EPSY - (1.2e-5*600 + 0.4e-8*600**2 - 2.416e-4)) < 1e-12


def test_multihazard_case():
    """T2, member 103 removed, 450 C fire: no control collapses (11 failures leave a mechanism); two-hop control has no failure (paper, Fig. residual state)."""
    import json, numpy as np, multihazard as mh
    from model import Truss, hop_mask
    r = mh.R['T2']; T = Truss(tuple(r['shape']), r['load_nodes']); A = np.array(r['A']); FS = mh.Fast(T)
    f0, u, S0, fL0 = FS.solve(A / T.L, np.zeros(T.M)); X = T.nodes; mid = (X[T.el[:, 0]] + X[T.el[:, 1]]) / 2
    zone = np.where(np.linalg.norm(mid - mid[103], axis=1) <= 1.5)[0]; zone = zone[zone != 103]
    o0 = mh.simulate(T, FS, A, 103, zone, 450, None, 2, np.abs(u).max())
    o2 = mh.simulate(T, FS, A, 103, zone, 450, hop_mask(T.NB, 2), 2, np.abs(u).max())
    assert o0['collapse'] and len(o0['failed']) == 11 and len(o2['failed']) == 0 and not o2['collapse']
