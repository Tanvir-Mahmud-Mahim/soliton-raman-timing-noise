"""Independent check 2: stochastic simulation of the full nonlinear LLE with
(a) vacuum additive noise only, (b) thermal Raman multiplicative phase noise only.
Written from scratch (split-step); only the initial steady state comes from lle.py.
Diffusion coefficients from the growth of the ensemble variance of the soliton centroid."""
import numpy as np, sys, json, time
from lle import Soliton
import raman_noise as rn

def run(D, S, s_tau, kind, M=400, N=256, L=10.0, dt=1e-3, T_end=60.0, eps=1e-4, seed=0, Temp=300.0):
    s = Soliton(Delta=D, S=S, N=N, L=L)
    rng = np.random.default_rng(seed)
    k = s.k; dtau = L/N
    lin = np.exp((-1 - 1j*D - 1j*k**2)*dt)
    A = np.tile(s.A, (M, 1)).astype(complex)
    c = 2*rn.Fspec(k*s_tau, Temp, rn.imh_blowwood)       # Raman spectrum, vacuum units
    amp = np.sqrt(eps*dt/dtau)
    ph = np.exp(2j*np.pi*s.tau/L)
    nsteps = int(T_end/dt); rec = int(0.5/dt); ts, var, traj = [], [], []
    def centroid(A):
        w = np.abs(A - s.A_bg)**2
        z = np.sum(w*ph, axis=1)/np.sum(w, axis=1)
        return np.angle(z)*L/(2*np.pi)
    for n in range(nsteps):
        P = np.abs(A)**2
        phase = P*dt
        if kind == "raman":
            w = rng.standard_normal((M, N))
            phase = phase + amp*np.real(np.fft.ifft(np.sqrt(c)*np.fft.fft(w, axis=1), axis=1))
        A = A*np.exp(1j*phase)
        A = np.fft.ifft(lin*np.fft.fft(A, axis=1), axis=1) + S*dt
        if kind == "vac":
            A = A + amp*np.sqrt(0.5)*(rng.standard_normal((M, N)) + 1j*rng.standard_normal((M, N)))
        if (n+1) % rec == 0:
            tc = centroid(A); ts.append((n+1)*dt); var.append(np.var(tc)); traj.append(tc)
    ts, var = np.array(ts), np.array(var)
    sel = ts > (5 if T_end > 10 else 0)
    slope = np.polyfit(ts[sel], var[sel], 1)[0]
    X = np.array(traj)[ts > 2]                     # (time, walker), spacing 0.5
    lags = np.arange(4, 21); msd = [np.mean((X[l:] - X[:-l])**2) for l in lags]
    slope_msd = np.polyfit(lags*0.5, msd, 1)[0]
    np.save(f"traj_{kind}_D{D:g}_s{seed}.npy", np.array(traj))
    return slope_msd/eps, ts.tolist(), (var/eps).tolist(), slope/eps

if __name__ == "__main__":
    D = float(sys.argv[1]); seed = int(sys.argv[2]); M = int(sys.argv[3]) if len(sys.argv) > 3 else 400; TE = float(sys.argv[4]) if len(sys.argv) > 4 else 60.0
    NN = int(sys.argv[5]) if len(sys.argv) > 5 else 256; LL = float(sys.argv[6]) if len(sys.argv) > 6 else 10.0; DT = float(sys.argv[7]) if len(sys.argv) > 7 else 1e-3
    S = np.sqrt(8*D)/(np.pi*0.85)
    s_tau = np.sqrt(2*np.pi*1.9e6*40.96e-12/(22e-27*9.4e-3))
    t0 = time.time(); out = {}
    for kind in ("vac", "raman"):
        sl, ts, v, slv = run(D, S, s_tau, kind, M=M, T_end=TE, N=NN, L=LL, dt=DT, seed=seed + (0 if kind == "vac" else 1000))
        out[kind] = sl; out[kind+"_var"] = v; out[kind+"_varslope"] = slv
        print(kind, "MSD slope/eps =", sl, "var-growth slope/eps =", slv, "var/eps at t=10,20,..:", np.round(np.array(v)[19::20], 3), f"({time.time()-t0:.0f}s)", flush=True)
    out["ts"] = ts; out["ratio"] = out["raman"]/out["vac"]
    print("Raman/vac diffusion ratio:", out["ratio"])
    out["grid"] = dict(N=NN, L=LL, dt=DT, M=M, T_end=TE)
    json.dump(out, open(f"mc_raman_D{D:g}_s{seed}_N{NN}.json", "w"))
