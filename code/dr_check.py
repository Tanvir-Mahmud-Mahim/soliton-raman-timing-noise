"""Effect of the deterministic Raman (self-frequency shift) term on vacuum and Raman-noise diffusion,
Bao Fig.2a device. d_R = tau_R s_tau with tau_R = f_R <t> (HC, calibrated)."""
import numpy as np, json, warnings; warnings.filterwarnings("ignore")
import raman_noise as rn
from lle import Soliton
from silica_models import imh, fR_cal, first_moment
fr = fR_cal("HC"); HC = lambda Om: fr*imh("HC", Om); tR = fr*first_moment("HC")
TR, b2, L, kap, ts = 46e-12, 21e-27, 9.4e-3, 2*np.pi*2.1e6, 131e-15
vg = L/TR; dw = vg*b2/(2*ts**2); D = 2*dw/kap; S = np.sqrt(8*D)/(np.pi*0.85); st = np.sqrt(kap*TR/(b2*L))
out = dict(tau_R_fs=tR*1e15, s_tau=st, Delta=D)
for dR in (0.0, 0.5*tR*st, tR*st):
    s = Soliton(Delta=D, S=S, N=1024, L=20.0, dR=dR)
    h1, h2 = s.response_rows(1e-3); vac = np.real(np.sum(abs(h1)**2 + abs(h2)**2))*1e-6/(s.L/s.N)
    r, _ = rn.ratio(D, S, st, T=300.0, model=HC, omegas=(1e-3,), dR=dR)
    out[f"dR={dR:.4g}"] = dict(vac_w2S=vac, ratio=r[0], residual=s.residual, v=s.v)
    print(f"d_R={dR:.4g}: vacuum w^2S={vac:.4f}, Raman/vac={r[0]:.3f}, drift v={s.v:.4g}, res={s.residual:.1e}", flush=True)
json.dump(out, open("dr_check.json", "w"), indent=1)
