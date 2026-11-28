"""Final device predictions with the full delayed Raman response (deterministic self-frequency
shift included) plus thermal + zero-point Raman noise. Writes final.json.
'total_over_vac0' = (vacuum + Raman-noise diffusion, with Raman response) / (vacuum diffusion without
any Raman), i.e. relative to the vacuum-only model used to interpret the measurements."""
import numpy as np, json, sys, warnings; warnings.filterwarnings("ignore")
import raman_noise as rn
from lle_full import SolitonFR
from silica_models import imh, fR_cal
def raman_ratio(s, s_tau, model, fR, T, omegas=(1e-3,)):
    c = 2*rn.Fspec(s.k*s_tau, T, lambda Om: fR*imh(model, Om))
    C = (s.U.conj().T @ np.diag(c) @ s.U).real
    B = np.vstack([np.diag(1j*s.A), np.diag(-1j*s.A.conj())])
    SR = s.W @ (B @ C @ B.conj().T) @ s.W.conj().T
    out = []
    for w in omegas:
        h1, h2 = s.response_rows(w); h = np.concatenate([h1, h2]); v = np.real(h @ h.conj())
        out.append((v*w*w/(s.L/s.N), np.real(h @ SR @ h.conj())/v))
    return out
def device(TR, b2, L, kap, dw=None, ts=None):
    vg = L/TR
    if dw is None: dw = vg*b2/(2*ts**2)
    D = 2*dw/kap
    return D, np.sqrt(8*D)/(np.pi*0.85), np.sqrt(kap*TR/(b2*L)), dw
DEV = {"sim":   (40.96e-12, 22e-27, 9.4e-3, 2*np.pi*2.1e6, 2*np.pi*29e6, None),
       "fig2a": (46e-12, 21e-27, 9.4e-3, 2*np.pi*2.1e6, None, 131e-15),
       "fig2b": (107e-12, 33e-27, 22e-3, 2*np.pi*0.8e6, None, 245e-15),
       "fig3d": (107e-12, 35e-27, 22e-3, 2*np.pi*1.5e6, None, 188e-15)}
task = sys.argv[1] if __name__ == "__main__" else ""
out = {}
if task == "devices":
    for name, p in DEV.items():
        D, S, st, dw = device(*p); rec = dict(Delta=D, dw_over_kappa=dw/p[3])
        s0 = SolitonFR(D, S, st, "HC", 0.0)
        v0 = raman_ratio(s0, st, "HC", 0.0, 300.0)[0][0]; rec["vac0"] = v0
        for m in ("HC", "LA"):
            fr = fR_cal(m); s = SolitonFR(D, S, st, m, fr)
            rec[f"{m}_residual"] = s.residual; rec[f"{m}_goldstone"] = s.goldstone_residual()
            for T in ((300.0, 77.0, 4.0, 0.0) if m == "HC" else (300.0, 0.0)):
                v, r = raman_ratio(s, st, m, fr, T)[0]
                rec[f"{m}_{T:g}K"] = dict(vac=v, raman_over_vac=r, total_over_vac0=v*(1 + r)/v0, vac_over_vac0=v/v0)
        out[name] = rec; print(name, json.dumps(rec)[:600], flush=True)
elif task == "temperature":
    D, S, st, dw = device(*DEV["fig2a"]); fr = fR_cal("HC")
    s0 = SolitonFR(D, S, st, "HC", 0.0); v0 = raman_ratio(s0, st, "HC", 0.0, 300.0)[0][0]
    s = SolitonFR(D, S, st, "HC", fr); Ts = [0, 4, 20, 50, 77, 100, 150, 200, 250, 300, 350, 400]
    res = [raman_ratio(s, st, "HC", fr, float(T))[0] for T in Ts]
    out = dict(T=Ts, total_over_vac0=[v*(1 + r)/v0 for v, r in res], raman_over_vac=[r for v, r in res])
    w = np.logspace(-2, 2, 25); res = raman_ratio(s, st, "HC", fr, 300.0, omegas=tuple(w))
    out["offset"] = dict(w_over_kappa=(w/2).tolist(), raman_over_vac=[r for v, r in res])
elif task == "coupling":
    TR, b2, L, kap0, _, ts = DEV["fig2a"]; fr = fR_cal("HC"); vg = L/TR; dw = vg*b2/(2*ts**2)
    rows = []
    for kM in (1.05, 1.5, 2.1, 3.0, 4.2, 6.0, 8.4):
        kap = 2*np.pi*kM*1e6; D = 2*dw/kap; S = np.sqrt(8*D)/(np.pi*0.85); st = np.sqrt(kap*TR/(b2*L))
        N = 1024
        s0 = SolitonFR(D, S, st, "HC", 0.0, N=N); v0, _ = raman_ratio(s0, st, "HC", 0.0, 300.0)[0]
        s = SolitonFR(D, S, st, "HC", fr, N=N); v, r = raman_ratio(s, st, "HC", fr, 300.0)[0]
        # physical diffusion: w^2 S_phys = c' * hbar w0 (gamma L/T_R) / s_tau ; gamma L/T_R common -> use c'/s_tau
        rows.append(dict(kappa_MHz=kM, Delta=D, peak0=float(np.max(np.abs(s0.A))**2), peak=float(np.max(np.abs(s.A))**2), gold=s.goldstone_residual(), res=s.residual, vac0_phys=v0/st, total_phys=v*(1 + r)/st, raman_over_vac=r, vac_over_vac0=v/v0))
        print(rows[-1], flush=True)
    out = dict(rows=rows)
if task: json.dump(out, open(f"final_{task}.json", "w"), indent=1)
if task: print("done", task)
