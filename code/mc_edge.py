"""Eigenvalues near zero for the strong crossing at +0.5 THz, shift -10 kappa (device A, 2.49 fs, N=512)."""
import numpy as np, json, warnings; warnings.filterwarnings("ignore")
import lle_mc
from lle_full_mc import SolitonFR
from final_raman import device, DEV
from silica_models import fR_cal
from ssfs import tauR_ssfs
TR, b2, L, kap, dw, ts = DEV["fig2a"]; D, S, st, dw = device(TR, b2, L, kap, dw, ts)
fr = 2.49e-15/tauR_ssfs(ts, "HC")*fR_cal("HC"); out = {}
for f, sh in ((0.5, -20.0), (1.0, -20.0), (None, 0.0)):
    lle_mc.MC["k0"] = None if f is None else 2*np.pi*f*1e12/st; lle_mc.MC["shift"] = sh
    s = SolitonFR(D, S, st, "HC", fr, N=512, L=20.0); ev = np.linalg.eigvals(s.J); ev = ev[np.argsort(-ev.real)]
    k = np.fft.fftfreq(512, d=20/512)*2*np.pi
    out[str(f)] = dict(top_eigs=[[float(e.real), float(e.imag)] for e in ev[:6]], k_shifted=float(k[np.argmin(np.abs(k - (lle_mc.MC["k0"] or 0)))]),
                       Delta=D, peak=float(np.abs(s.A).max()), bg=float(np.abs(s.A[0])))
    print(f, json.dumps(out[str(f)]), flush=True)
json.dump(out, open("mc_edge.json", "w"), indent=1)
