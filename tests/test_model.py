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
