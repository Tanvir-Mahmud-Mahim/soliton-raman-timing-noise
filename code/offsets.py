"""Raman excess versus offset frequency in the window where Ref. [Bao 2021] compared data and theory
(about 10 kHz to 1 MHz; below 10 kHz the motion is suppressed by trapping). For devices A and B:
total noise of the full model / vacuum-only model at each offset, for shock times 1.8, 2.49, 2.7 fs."""
import numpy as np, json, sys, warnings; warnings.filterwarnings("ignore")
from final_raman import raman_ratio, device, DEV
from lle_full import SolitonFR
from silica_models import fR_cal
from ssfs import tauR_ssfs
F = [1e4, 3e4, 1e5, 3e5, 1e6]; out = {}
for name in sys.argv[1:]:
    D, S, st, dw = device(*DEV[name]); kap = DEV[name][3]
    ts = np.sqrt(DEV[name][2]/DEV[name][0]*DEV[name][1]/(2*dw)); tm = tauR_ssfs(ts, "HC")
    wn = tuple(2*2*np.pi*f/kap for f in F)
    s0 = SolitonFR(D, S, st, "HC", 0.0); r0 = raman_ratio(s0, st, "HC", 0.0, 300.0, omegas=wn)
    rec = dict(kappa_MHz=kap/2/np.pi/1e6, offsets_Hz=F, rows=[])
    for tmeas in (1.8e-15, 2.49e-15, 2.7e-15):
        fr = tmeas/tm*fR_cal("HC"); s = SolitonFR(D, S, st, "HC", fr); rr = raman_ratio(s, st, "HC", fr, 300.0, omegas=wn)
        rec["rows"].append(dict(tauR_fs=tmeas*1e15, total_over_vaconly=[v*(1 + r)/r0[i][0] for i, (v, r) in enumerate(rr)]))
    out[name] = rec; print(name, json.dumps(rec), flush=True)
json.dump(out, open("offsets.json", "w"), indent=1)
