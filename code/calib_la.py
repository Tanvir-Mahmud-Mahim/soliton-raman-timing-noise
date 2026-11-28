"""Model independence: same as calib.py but with the Lin-Agrawal (LA) response scaled to the measured shock
times, for one device. If the noise in the relevant band is fixed by the shock time, HC and LA must agree."""
import numpy as np, json, sys, warnings; warnings.filterwarnings("ignore")
from final_raman import raman_ratio, device, DEV
from lle_full import SolitonFR
from silica_models import fR_cal
from ssfs import tauR_ssfs
name = sys.argv[1]; m = sys.argv[2] if len(sys.argv) > 2 else "LA"
vac0 = json.load(open("final_devices.json"))[name]["vac0"]
D, S, st, dw = device(*DEV[name]); kap = DEV[name][3]
ts = np.sqrt(DEV[name][2]/DEV[name][0]*DEV[name][1]/(2*dw))
tm = tauR_ssfs(ts, m); hc = json.load(open(f"calib_{name}.json"))
out = dict(model=m, tau_s_fs=ts*1e15, tauR_model_fs=tm*1e15, rows=[])
for j, tmeas in enumerate((1.8e-15, 2.49e-15, 2.7e-15)):
    fr = tmeas/tm*fR_cal(m); s = SolitonFR(D, S, st, m, fr)
    v, r = raman_ratio(s, st, m, fr, 300.0)[0]
    tot = v*(1 + r)/vac0; tot_hc = hc["rows"][j]["300K"]["total_over_vac0"]
    row = dict(tauR_meas_fs=tmeas*1e15, fR=fr, raman_over_vac=r, total_over_vac0=tot, total_HC=tot_hc, rel_diff=tot/tot_hc - 1)
    out["rows"].append(row); print(json.dumps(row), flush=True)
json.dump(out, open(f"calib_{m}_{name}.json", "w"), indent=1)
