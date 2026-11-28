"""Device-calibrated predictions: scale the HC response (f_R) so that its self-frequency-shift shock time at
the device's soliton width equals a value measured in silica disk/wedge resonators:
1.8 fs (Yi et al., Opt. Lett. 41, 3419 (2016)), 2.49 fs (Yi et al., Nat. Commun. 8, 14869 (2017)),
2.7 fs (Yang et al., Nat. Commun. 12, 1442 (2021)). Both the noise and the deterministic shift are scaled."""
import numpy as np, json, sys, warnings; warnings.filterwarnings("ignore")
from final_raman import raman_ratio, device, DEV
from lle_full import SolitonFR
from silica_models import fR_cal
from ssfs import tauR_ssfs
name = sys.argv[1]; vac0 = json.load(open("final_devices.json"))[name]["vac0"]
D, S, st, dw = device(*DEV[name]); kap = DEV[name][3]
ts = np.sqrt(DEV[name][2]/DEV[name][0]*DEV[name][1]/(2*dw))
tm = tauR_ssfs(ts, "HC"); out = dict(tau_s_fs=ts*1e15, tauR_model_fs=tm*1e15, dw_over_kappa=dw/kap, rows=[])
for tmeas in (1.8e-15, 2.49e-15, 2.7e-15):
    sig = tmeas/tm; fr = sig*fR_cal("HC"); s = SolitonFR(D, S, st, "HC", fr)
    row = dict(tauR_meas_fs=tmeas*1e15, scale=sig, fR=fr, gold=s.goldstone_residual())
    for T in (300.0, 77.0, 0.0):
        v, r = raman_ratio(s, st, "HC", fr, T)[0]
        row[f"{T:g}K"] = dict(raman_over_vac=r, vac_over_vac0=v/vac0, total_over_vac0=v*(1 + r)/vac0)
    row["law_R_300K"] = 32/5*1.380649e-23*300/1.054571817e-34*tmeas*dw/kap
    out["rows"].append(row); print(name, json.dumps(row)[:400], flush=True)
json.dump(out, open(f"calib_{name}.json", "w"), indent=1)
