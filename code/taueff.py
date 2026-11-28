"""Effective Raman shock time of the full-response models for the 21.9 GHz device soliton:
the d_R (shock) value that gives the same soliton drift v as the full delayed response.
Compared with the shock time measured from the soliton self-frequency shift in silica wedge
resonators (Yi et al., Opt. Lett. 41, 3419 (2016): tau_R ~ 1.8 fs)."""
import numpy as np, json, warnings; warnings.filterwarnings("ignore")
from lle import Soliton
from lle_full import SolitonFR
from silica_models import fR_cal, first_moment
from scipy.optimize import brentq
TR, b2, L, kap, ts = 46e-12, 21e-27, 9.4e-3, 2*np.pi*2.1e6, 131e-15
vg = L/TR; dw = vg*b2/(2*ts**2); D = 2*dw/kap; S = np.sqrt(8*D)/(np.pi*0.85); st = np.sqrt(kap*TR/(b2*L))
out = {}
vshock = {}
def v_of(tau_fs):
    if tau_fs not in vshock: vshock[tau_fs] = Soliton(Delta=D, S=S, N=1024, L=20.0, dR=tau_fs*1e-15*st).v
    return vshock[tau_fs]
for tau in (0.5, 1.0, 1.8, 2.5, 3.0, 4.0, 5.0):
    print("shock tau_R", tau, "fs -> v", v_of(tau), flush=True)
out["shock_v"] = vshock
for m in ("HC", "LA"):
    s = SolitonFR(D, S, st, m, fR_cal(m)); taus = sorted(vshock); vs = [vshock[t] for t in taus]
    teff = float(np.interp(s.v, vs, taus))
    out[m] = dict(v_full=s.v, tau_eff_fs=teff, tau_first_moment_fs=fR_cal(m)*first_moment(m)*1e15)
    print(m, out[m], flush=True)
json.dump(out, open("taueff.json", "w"), indent=1)
