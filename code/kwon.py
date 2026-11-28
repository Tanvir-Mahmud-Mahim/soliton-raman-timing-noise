"""Absolute comparison with the free-running repetition-rate phase noise of a silica wedge soliton comb:
Kwon et al., Nat. Commun. 13, 381 (2022): ~22 GHz, intrinsic Q 2.5e8, D2/2pi = 13.3 kHz, detuning 16 MHz,
measured L(100 kHz) = -141 dBc/Hz. Loaded linewidth and gamma are not stated: we scan kappa and use
gamma = 2.7 /W/km (value used by Bao et al. for a silica wedge of the same size). Predicted noise scales
linearly with gamma. Raman part calibrated to the measured silica-resonator shock time 2.49 fs (also 1.8, 2.7)."""
import numpy as np, json, sys, warnings; warnings.filterwarnings("ignore")
from final_raman import raman_ratio
from lle_full import SolitonFR
from silica_models import fR_cal
from ssfs import tauR_ssfs
HB = 1.054571817e-34
fc = 22e9; TR = 1/fc; L = np.pi*3e-3; vg = L/TR; w0 = 2*np.pi*193.4e12; gam = 2.7e-3
D1 = 2*np.pi*fc; D2 = 2*np.pi*13.3e3; b2 = D2/(vg*D1**2); dw = 2*np.pi*16e6
f_off = 1e5; Lmeas = -141.0
St_meas_1s = 2*10**(Lmeas/10)/(2*np.pi*fc)**2
out = dict(beta2_ps2_per_km=b2*1e27, tau_s_fs=np.sqrt(vg*b2/(2*dw))*1e15, St_meas_one_sided=St_meas_1s, rows=[])
ts = np.sqrt(vg*b2/(2*dw)); tm = tauR_ssfs(ts, "HC")
for kM in [float(x) for x in sys.argv[1:]]:
    kap = 2*np.pi*kM*1e6; D = 2*dw/kap; S = np.sqrt(8*D)/(np.pi*0.85); st = np.sqrt(kap*TR/(b2*L))
    wn = 2*2*np.pi*f_off/kap
    eps2 = 2*gam*L*HB*w0*st/(kap*TR)
    s0 = SolitonFR(D, S, st, "HC", 0.0); v0n = raman_ratio(s0, st, "HC", 0.0, 300.0, omegas=(wn,))[0][0]
    # v0n = w^2 S (vacuum units, continuum) at normalized offset wn -> physical two-sided S_t
    S0_two = (v0n/wn**2)*eps2*2/(kap*st**2)
    row = dict(kappa_MHz=kM, Delta=D, vac_only_two_sided=S0_two, vac_only_one_sided=2*S0_two)
    for tmeas in (1.8e-15, 2.49e-15, 2.7e-15):
        fr = tmeas/tm*fR_cal("HC"); s = SolitonFR(D, S, st, "HC", fr)
        v, r = raman_ratio(s, st, "HC", fr, 300.0, omegas=(wn,))[0]
        row[f"total_one_sided_tau{tmeas*1e15:.2f}"] = 2*(v/wn**2)*eps2*2/(kap*st**2)*(1 + r)
    row["meas_over_vaconly"] = St_meas_1s/row["vac_only_one_sided"]
    out["rows"].append(row); print(json.dumps(row), flush=True)
json.dump(out, open("kwon.json", "w"), indent=1)
