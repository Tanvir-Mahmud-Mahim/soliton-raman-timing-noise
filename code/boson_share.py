"""Share of the Raman drag (shock time) and of the Raman noise factor G that comes from the
low-frequency 'Boson peak' term of the Lin-Agrawal (LA) silica response.
LA: h = (1-fb) h_BW + fb h_b (fb = 0.21, tau_b = 96 fs); Lin & Agrawal attribute h_b to the Boson peak.
Both the drag and the noise are linear in Im h, so each splits exactly into the two parts."""
import numpy as np, json
from silica_models import t, h_BW, fR_cal
import glaw
HB, KB = 1.054571817e-34, 1.380649e-23
Om = glaw.Om
fb, tb = 0.21, 96e-15
hbw = h_BW(t); hbw = hbw/np.trapezoid(hbw, t)
hb = (2*tb - t)/tb**2*np.exp(-t/tb); hb = hb/np.trapezoid(hb, t)
def imh_of(h): return np.array([np.trapezoid(h*np.sin(o*t), t) for o in Om])
fr = fR_cal("LA")
parts = {"BW part": fr*(1-fb)*imh_of(hbw), "Boson-peak part": fr*fb*imh_of(hb)}
peak_b = Om[np.argmax(parts["Boson-peak part"])]/2/np.pi
def tau(ImH, ts):
    w = np.sinh(np.pi*Om*ts/2)**2
    return np.trapezoid(Om**3*ImH/w, Om)/np.trapezoid(Om**4/w, Om)
def G(ImH, ts, T=300):
    n = 1/np.expm1(HB*Om/(KB*T)) if T > 0 else 0*Om
    return 3*np.pi*ts**5*2*np.trapezoid(Om**4*ImH*(n+0.5)/np.sinh(np.pi*Om*ts/2)**2, Om)
out = {"fR_LA": fr, "boson_term_peak_THz": peak_b, "rows": []}
for ts in (118e-15, 131e-15, 188e-15, 245e-15):
    tb_, tl_ = tau(parts["Boson-peak part"], ts), tau(parts["BW part"], ts)
    gb, gl = G(parts["Boson-peak part"], ts), G(parts["BW part"], ts)
    gb0, gl0 = G(parts["Boson-peak part"], ts, 0), G(parts["BW part"], ts, 0)
    r = dict(tau_s_fs=ts*1e15, tauR_total_fs=(tb_+tl_)*1e15, tauR_boson_fs=tb_*1e15, boson_share_tauR=tb_/(tb_+tl_),
             G300_total=gb+gl, boson_share_G300=gb/(gb+gl), boson_share_G0=gb0/(gb0+gl0))
    out["rows"].append(r); print({k: round(v, 3) for k, v in r.items()})
print("Boson-term Im h peak at", round(peak_b/1e12, 2), "THz")
json.dump(out, open("boson_share.json", "w"), indent=1)
