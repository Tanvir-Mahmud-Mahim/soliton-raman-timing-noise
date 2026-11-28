"""Absolute timing-noise prediction for a silica soliton comb from stated device parameters.
Usage: python absolute.py NAME fc_GHz diameter_mm D2_kHz detuning_MHz kappa_MHz gamma_per_W_km offsets_kHz(comma)
Outputs one-sided timing PSD S_t (s^2/Hz) at each offset: vacuum-only and full model (Raman part calibrated to the
measured silica-resonator shock times 1.8, 2.49, 2.7 fs). The linear-response spectrum is evaluated at each offset,
so the cavity filtering at offsets comparable to the linewidth is included."""
import numpy as np, json, sys, warnings; warnings.filterwarnings("ignore")
from final_raman import raman_ratio
from lle_full import SolitonFR
from silica_models import fR_cal
from ssfs import tauR_ssfs
HB = 1.054571817e-34
name, fcG, dmm, D2k, dwM, kM, gkm, offs = sys.argv[1:9]
TAUS = [float(x)*1e-15 for x in (sys.argv[9] if len(sys.argv) > 9 else "1.8,2.49,2.7").split(",")]
fc = float(fcG)*1e9; TR = 1/fc; L = np.pi*float(dmm)*1e-3; vg = L/TR; w0 = 2*np.pi*193.4e12
gam = float(gkm)*1e-3; D1 = 2*np.pi*fc; D2 = 2*np.pi*float(D2k)*1e3; b2 = D2/(vg*D1**2)
dw = 2*np.pi*float(dwM)*1e6; kap = 2*np.pi*float(kM)*1e6; f_list = [float(x)*1e3 for x in offs.split(",")]
ts = np.sqrt(vg*b2/(2*dw)); tm = tauR_ssfs(ts, "HC")
D = 2*dw/kap; S = np.sqrt(8*D)/(np.pi*0.85); st = np.sqrt(kap*TR/(b2*L))
import os
if os.environ.get('PUMP_F2'): S = np.sqrt(float(os.environ['PUMP_F2']))   # physical pump (normalized f^2) if given
eps2 = 2*gam*L*HB*w0*st/(kap*TR)
g_per_photon = gam*HB*w0*vg**2/L
wns = tuple(2*2*np.pi*f/kap for f in f_list)
out = dict(pump_S=S, name=name, inputs=dict(fc_GHz=float(fcG), diameter_mm=float(dmm), D2_kHz=float(D2k), detuning_MHz=float(dwM),
           kappa_MHz=float(kM), gamma_per_W_km=float(gkm)), tau_s_fs=ts*1e15, FWHM_fs=1.7627*ts*1e15, Delta=D,
           dw_over_kappa=dw/kap, g_rad_per_s=g_per_photon, rows=[])
s0 = SolitonFR(D, S, st, "HC", 0.0); r0 = raman_ratio(s0, st, "HC", 0.0, 300.0, omegas=wns)
sols = {}
for tmeas in TAUS:
    fr = tmeas/tm*fR_cal("HC"); s = SolitonFR(D, S, st, "HC", fr); sols[tmeas] = raman_ratio(s, st, "HC", fr, 300.0, omegas=wns)
for i, (f, wn) in enumerate(zip(f_list, wns)):
    conv = eps2*2/(kap*st**2)/wn**2*2
    row = dict(offset_kHz=f/1e3, vac_only=r0[i][0]*conv)
    for tmeas, rr in sols.items():
        v, r = rr[i]; row[f"total_tau{tmeas*1e15:.2f}"] = v*conv*(1 + r); row[f"ratio_tau{tmeas*1e15:.2f}"] = v*(1+r)/r0[i][0]
    out["rows"].append(row)
print(json.dumps(out, indent=1)); json.dump(out, open(f"abs_{name}.json", "w"), indent=1)
