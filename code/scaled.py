"""Raman response scaled down so the soliton self-frequency shift matches the shock time measured
in silica wedge resonators (Yi et al. 2016: about 1.8 fs). Scales f_R (noise and deterministic shift)."""
import numpy as np, json, warnings; warnings.filterwarnings("ignore")
from final_raman import raman_ratio, device, DEV
from lle_full import SolitonFR
from silica_models import fR_cal
te = json.load(open("taueff.json")); out = {}
for m in ("HC", "LA"):
    sig = 1.8/te[m]["tau_eff_fs"]; fr = sig*fR_cal(m); out[m] = dict(scale=sig, fR=fr)
    for name in ("fig2a", "fig2b"):
        D, S, st, dw = device(*DEV[name])
        v0 = raman_ratio(SolitonFR(D, S, st, m, 0.0), st, m, 0.0, 300.0)[0][0]
        s = SolitonFR(D, S, st, m, fr); v, r = raman_ratio(s, st, m, fr, 300.0)[0]
        out[m][name] = dict(total_over_vac0=v*(1 + r)/v0, raman_over_vac=r, vac_over_vac0=v/v0, v_drift=s.v)
        print(m, name, out[m][name], flush=True)
json.dump(out, open("scaled.json", "w"), indent=1)
