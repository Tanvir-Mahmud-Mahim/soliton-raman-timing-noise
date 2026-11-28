"""Extra computations for the paper. Writes extra.json."""
import numpy as np, json, warnings; warnings.filterwarnings("ignore")
import raman_noise as rn
from silica_models import imh, fR_cal
import glaw
HB, KB = rn.HB, rn.KB
FRHC = fR_cal("HC"); HC = lambda Om: FRHC*imh("HC", Om)
def dev(TR, b2, L, kap, ts):
    vg = L/TR; dw = vg*b2/(2*ts**2); D = 2*dw/kap
    return D, np.sqrt(8*D)/(np.pi*0.85), np.sqrt(kap*TR/(b2*L)), dw
out = {}
# (a) offset dependence, Bao Fig.2a device
D, S, st, dw = dev(46e-12, 21e-27, 9.4e-3, 2*np.pi*2.1e6, 131e-15)
w = np.logspace(-2, 2, 25)                       # normalized offset, units kappa/2
r, _ = rn.ratio(D, S, st, T=300.0, model=HC, omegas=tuple(w))
out["offset"] = dict(w_over_kappa=(w/2).tolist(), ratio=r.tolist(), Delta=D); print("offset done", r[[0, 12, 24]], flush=True)
# (b) temperature: law and exact spot checks
Ts = list(range(0, 401, 10))
out["temperature"] = dict(T=Ts, ratio_law=[dw/(2*np.pi*2.1e6)*glaw.G(131e-15, T, "HC") for T in Ts])
ex = {}
for T in (150.0, 200.0):
    ex[str(T)] = rn.ratio(D, S, st, T=T, model=HC, omegas=(1e-3,))[0][0]
out["temperature"]["exact"] = ex; print("temperature done", ex, flush=True)
# (c) coupling: fixed pulse (dw fixed), vary kappa
kaps = np.linspace(0.5, 10, 39)*2*np.pi*1e6
out["coupling"] = dict(kappa_MHz=(kaps/2/np.pi/1e6).tolist(), ratio_law=(dw/kaps*glaw.G(131e-15, 300, "HC")).tolist())
exk = {}
for kM in (1.05, 4.2):
    kap = 2*np.pi*kM*1e6; Dk = 2*dw/kap; stk = np.sqrt(kap*46e-12/(21e-27*9.4e-3))
    exk[str(kM)] = rn.ratio(Dk, np.sqrt(8*Dk)/(np.pi*0.85), stk, T=300.0, model=HC, omegas=(1e-3,), N=1024 if Dk < 30 else 2048, L=20.0)[0][0]
out["coupling"]["exact"] = exk; print("coupling done", exk, flush=True)
# (d) grid convergence
gc = {}
for N, L in ((512, 20.0), (1024, 20.0), (2048, 30.0)):
    gc[f"{N}_{L:g}"] = rn.ratio(D, S, st, T=300.0, model=HC, omegas=(1e-3,), N=N, L=L)[0][0]
out["grid"] = gc; print("grid done", gc, flush=True)
# (e) band contributions (cumulative fraction of G), HC 300 K, 131 fs
Om = glaw.Om; n = 1/np.expm1(HB*Om/(KB*300)); F = glaw.IMH["HC"]*(n + 0.5)
integ = Om**4*F/np.sinh(np.pi*Om*131e-15/2)**2
cum = np.cumsum(integ)/np.sum(integ)
out["band"] = {f"{c}THz": float(np.interp(2*np.pi*c*1e12, Om, cum)) for c in (0.25, 0.5, 1, 2, 3, 4, 6, 8)}
out["zero_point_fraction_300K"] = glaw.G(131e-15, 0, "HC")/glaw.G(131e-15, 300, "HC")
print("band", out["band"], flush=True)
# (f) Bao Fig.3d device
D3, S3, st3, dw3 = dev(107e-12, 35e-27, 22e-3, 2*np.pi*1.5e6, 188e-15)
out["fig3d"] = dict(Delta=D3, dw_over_kappa=dw3/(2*np.pi*1.5e6),
                    HC_300K=rn.ratio(D3, S3, st3, T=300.0, model=HC, omegas=(1e-3,))[0][0],
                    G_law=dw3/(2*np.pi*1.5e6)*glaw.G(188e-15, 300, "HC"))
print("fig3d", out["fig3d"], flush=True)
json.dump(out, open("extra.json", "w"), indent=1)
