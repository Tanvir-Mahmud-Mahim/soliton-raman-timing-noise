"""Temperature and loss-rate predictions for the 21.9 GHz device with the HC response scaled so that its
self-frequency-shift shock time equals 2.49 fs (measured in silica resonators, Yi et al. 2017)."""
import numpy as np, json, sys, warnings; warnings.filterwarnings("ignore")
from final_raman import raman_ratio, device, DEV
from lle_full import SolitonFR
from silica_models import fR_cal
from ssfs import tauR_ssfs
TMEAS = 2.49e-15
task = sys.argv[1]
TR, b2, L, kap0, _, ts0 = DEV["fig2a"]; vg = L/TR; dw = vg*b2/(2*ts0**2)
fr = TMEAS/tauR_ssfs(ts0, "HC")*fR_cal("HC")
if task == "temperature":
    D, S, st, _ = device(*DEV["fig2a"])
    v0 = raman_ratio(SolitonFR(D, S, st, "HC", 0.0), st, "HC", 0.0, 300.0)[0][0]
    s = SolitonFR(D, S, st, "HC", fr); Ts = [0, 4, 20, 50, 77, 100, 150, 200, 250, 300, 350, 400]
    res = [raman_ratio(s, st, "HC", fr, float(T))[0] for T in Ts]
    w = np.logspace(-2, 2.3, 120)
    r300 = raman_ratio(s, st, "HC", fr, 300.0, omegas=tuple(w)); r0 = raman_ratio(s, st, "HC", fr, 0.0, omegas=tuple(w))
    vz = raman_ratio(SolitonFR(D, S, st, "HC", 0.0), st, "HC", 0.0, 300.0, omegas=tuple(w))
    out = dict(fR=fr, T=Ts, total_over_vac0=[v*(1 + r)/v0 for v, r in res], raman_over_vac=[r for v, r in res],
               spectrum=dict(w_over_kappa=(w/2).tolist(), vac=[a for a, b in r300], raman300=[a*b for a, b in r300],
                             raman0=[a*b for a, b in r0], vac_noRaman=[a for a, b in vz]))
else:
    rows = []
    for kM in (1.05, 1.5, 2.1, 3.0, 4.2, 6.0, 8.4):
        kap = 2*np.pi*kM*1e6; D = 2*dw/kap; S = np.sqrt(8*D)/(np.pi*0.85); st = np.sqrt(kap*TR/(b2*L))
        v0, _ = raman_ratio(SolitonFR(D, S, st, "HC", 0.0), st, "HC", 0.0, 300.0)[0]
        s = SolitonFR(D, S, st, "HC", fr); v, r = raman_ratio(s, st, "HC", fr, 300.0)[0]
        rows.append(dict(kappa_MHz=kM, Delta=D, vac0_phys=v0/st, total_phys=v*(1 + r)/st, raman_over_vac=r,
                         vac_over_vac0=v/v0, gold=s.goldstone_residual())); print(rows[-1], flush=True)
    out = dict(fR=fr, rows=rows)
json.dump(out, open(f"final_cal_{task}.json", "w"), indent=1); print("done", task)
