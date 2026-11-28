"""Device predictions: thermal-Raman / vacuum timing-diffusion ratio (low offset) for the silica
wedge resonators of Bao et al., Nat. Phys. 17, 462 (2021), Methods parameters, with the
Hollenbeck-Cantrell (HC) and Lin-Agrawal (LA) silica Raman responses, each with f_R calibrated to the measured peak gain.
Also the closed-form law R/V = (32/5)(k_B T tau_R/hbar)(dw/kappa)."""
import numpy as np, json, warnings; warnings.filterwarnings("ignore")
import raman_noise as rn, glaw
from silica_models import imh, first_moment, fR_cal
HB, KB = rn.HB, rn.KB
dev = {  # name: (T_R, |beta2|, L, kappa, dw or None, tau_s or None)
 "Bao simulation set": (40.96e-12, 22e-27, 9.4e-3, 2*np.pi*2.1e6, 2*np.pi*29e6, None),
 "Bao Fig.2a (21.9 GHz)": (46e-12, 21e-27, 9.4e-3, 2*np.pi*2.1e6, None, 131e-15),
 "Bao Fig.2b (9.4 GHz)": (107e-12, 33e-27, 22e-3, 2*np.pi*0.8e6, None, 245e-15),
 "Bao Fig.3d (9.4 GHz)": (107e-12, 35e-27, 22e-3, 2*np.pi*1.5e6, None, 188e-15),
}
out = {}
for name, (TR, b2, L, kap, dw, ts) in dev.items():  # all four devices
    vg = L/TR
    if dw is None: dw = vg*b2/(2*ts**2)
    ts = np.sqrt(vg*b2/(2*dw))
    D = 2*dw/kap; S = np.sqrt(8*D)/(np.pi*0.85); s_tau = np.sqrt(kap*TR/(b2*L))
    rec = dict(Delta=D, dw_over_kappa=dw/kap, tau_s_fs=ts*1e15)
    for m in ("HC", "LA"):
        fr = fR_cal(m); model = (lambda Om, n=m, f=fr: f*imh(n, Om)); tR = fr*first_moment(m)
        for T in ((300.0, 77.0, 4.0) if m == "HC" else (300.0,)):
            r, _ = rn.ratio(D, S, s_tau, T=T, model=model, omegas=(1e-3,))
            rec[f"{m}_{T:g}K"] = r[0]
        rec[f"{m}_law_300K"] = 32/5*KB*300*tR/HB*dw/kap
        rec[f"G_{m}_300K"] = glaw.G(ts, 300.0, m); rec[f"G_{m}_77K"] = glaw.G(ts, 77.0, m); rec[f"G_{m}_0K"] = glaw.G(ts, 0.0, m)
    out[name] = rec
    print(name, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in rec.items()}, flush=True)
json.dump(out, open("predictions.json", "w"), indent=1)
