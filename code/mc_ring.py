"""Avoided mode crossing on a full-round-trip grid: every grid mode is one physical comb mode (device A of
Table 1, shock time 2.49 fs). One physical mode at a chosen frequency offset gets a resonance shift
(units of kappa/2 in the normalized LLE). Reports the vacuum part (with the Raman shift), the Raman/vacuum
ratio R and the total, at low offset. Usage: python mc_ring.py N case1 case2 ...  with case = fTHz:shift or 'none'.
Offsets are counted toward the red: a positive offset (in THz) is a positive mode number, which lies below the pump
(the soliton's spectral center moves to positive mode numbers under the Raman drag); +1 THz is 1 THz below the pump."""
import numpy as np, json, sys, os, time, warnings; warnings.filterwarnings("ignore")
import lle_mc
from lle_full_mc import SolitonFR
from final_raman import raman_ratio, device, DEV
from silica_models import fR_cal
from ssfs import tauR_ssfs
TR, b2, L, kap, dw, ts = DEV["fig2a"]; D, S, st, dw = device(TR, b2, L, kap, dw, ts)
fr = 2.49e-15/tauR_ssfs(ts, "HC")*fR_cal("HC")
N = int(sys.argv[1]); Lbox = TR*st          # box = one round trip, so grid spacing = one free spectral range
out = dict(device="A (fig2a)", Delta=D, s_tau=st, fR=fr, N=N, L_box=Lbox, grid_step_over_FSR=(2*np.pi/Lbox)*st/(2*np.pi)*TR, rows=[])
for case in sys.argv[2:]:
    t0 = time.time()
    if case == "none": f, sh = None, 0.0
    else: f, sh = (float(x) for x in case.split(":"))
    lle_mc.MC["k0"] = None if f is None else 2*np.pi*f*1e12/st; lle_mc.MC["shift"] = sh
    try:
        s = SolitonFR(D, S, st, "HC", fr, N=N, L=Lbox)
        v, r = raman_ratio(s, st, "HC", fr, 300.0)[0]
        peak = float(np.abs(s.A).max()); bg = float(np.abs(s.A_bg)) if np.isscalar(s.A_bg) else float(np.abs(s.A_bg).max())
        row = dict(f_THz=f, shift_kappa=sh/2, vac=v, R=r, total=v*(1 + r), residual=float(s.residual), drift=float(s.v), peak=peak, bg=bg, seconds=time.time() - t0)
    except Exception as e:
        row = dict(f_THz=f, shift_kappa=sh/2, error=repr(e))
    out["rows"].append(row); print(json.dumps(row), flush=True)
    json.dump(out, open(f"mc_ring_N{N}{os.environ.get('TAG', '')}.json", "w"), indent=1)
