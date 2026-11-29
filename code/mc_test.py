"""Robustness of the Raman-to-vacuum ratio to an avoided mode crossing (device A of Table 1, shock time 2.49 fs).
A crossing is modeled as a shift of the resonance frequency of one comb mode of the simulation grid
(units of kappa/2 in the normalized LLE). We report the vacuum part (with the Raman shift), the Raman/vacuum
ratio R and the total, relative to the case without crossing, at low offset (omega = 1e-3 kappa/2).
Offsets are counted toward the red: a positive offset (in THz) is a positive mode number, which lies below the pump
(the soliton's spectral center moves to positive mode numbers under the Raman drag); +1 THz is 1 THz below the pump."""
import numpy as np, json, sys, warnings; warnings.filterwarnings("ignore")
import lle_mc
from lle_full_mc import SolitonFR
from final_raman import raman_ratio, device, DEV
from silica_models import fR_cal
from ssfs import tauR_ssfs
TR, b2, L, kap, dw, ts = DEV["fig2a"]
D, S, st, dw = device(TR, b2, L, kap, dw, ts)
fr = 2.49e-15/tauR_ssfs(ts, "HC")*fR_cal("HC")
N = int(sys.argv[1]) if len(sys.argv) > 1 else 512
SET = sys.argv[2] if len(sys.argv) > 2 else "main"
cases = [(None, 0.0)] + ([(f, s) for f in (1.0, -1.5, 2.5) for s in (-6.0, -2.0, 2.0, 6.0)] if SET == "main" else [(f, s) for f in (0.5, 1.0) for s in (-20.0, 20.0)])
out = dict(device="A (fig2a)", Delta=D, s_tau=st, fR=fr, N=N, rows=[])
for fTHz, sh in cases:
    lle_mc.MC["k0"] = None if fTHz is None else 2*np.pi*fTHz*1e12/st; lle_mc.MC["shift"] = sh
    try:
        s = SolitonFR(D, S, st, "HC", fr, N=N, L=20.0)
        v, r = raman_ratio(s, st, "HC", fr, 300.0)[0]
        ev = np.linalg.eigvals(s.J); unstable = int(np.sum(ev.real > 1e-6))
        row = dict(f_THz=fTHz, shift_kappa=sh/2, vac=v, R=r, total=v*(1 + r), residual=float(s.residual), drift=float(s.v), n_unstable=unstable)
    except Exception as e:
        row = dict(f_THz=fTHz, shift_kappa=sh/2, error=str(e))
    out["rows"].append(row); print(json.dumps(row), flush=True)
b = out["rows"][0]
for r_ in out["rows"]:
    if "vac" in r_: r_.update(vac_rel=r_["vac"]/b["vac"], R_rel=r_["R"]/b["R"], total_rel=r_["total"]/b["total"])
json.dump(out, open(f"mc_test_N{N}_{SET}.json", "w"), indent=1)
