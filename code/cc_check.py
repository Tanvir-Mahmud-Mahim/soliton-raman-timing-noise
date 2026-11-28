"""Independent check 1: collective-coordinate (momentum-kick) estimate of the
Raman/vacuum timing-diffusion ratio. Uses only the steady soliton profile, not the
Jacobian or response machinery of lle.py / raman_noise.py.
Model: phase noise xi kicks soliton momentum P=Im int A* dA/dtau by dP = -int xi d|A|^2/dtau;
P relaxes at rate 2 (t in units 2/kappa); timing velocity = 2P/E.
Low-offset: w^2 S_tau -> S_K/E^2.  Vacuum: S_K = 2 int|dA/dtau|^2 (frequency kick, Gordon-Haus)
plus direct centroid kick 2 int tau^2|u|^2/E^2."""
import numpy as np, warnings; warnings.filterwarnings("ignore")
from lle import Soliton
import raman_noise as rn
from silica_models import imh

def cc_ratio(D, S, s_tau, model, T=300.0, N=1024, L=20.0):
    s = Soliton(Delta=D, S=S, N=N, L=L)
    A = s.A; u = A - s.A_bg; dt = s.L/s.N
    E = np.sum(np.abs(u)**2)*dt
    W = np.fft.fft(np.abs(A)**2)*dt
    F = rn.Fspec(s.k*s_tau, T, model)
    SKR = np.sum(np.abs(W)**2*s.k**2*2*F)/s.L
    dA = np.fft.ifft(1j*s.k*np.fft.fft(A))
    tc = np.sum(s.tau*np.abs(u)**2)*dt/E
    vac_freq = 2*np.sum(np.abs(dA)**2)*dt/E**2
    vac_dir = 2*np.sum((s.tau-tc)**2*np.abs(u)**2)*dt/E**2
    exact, _ = rn.ratio(D, S, s_tau, T=T, model=model, N=N, L=L, omegas=(1e-3,))
    return SKR/E**2, vac_freq, vac_dir, exact[0]

if __name__ == "__main__":
    s_bao = np.sqrt(2*np.pi*1.9e6*40.96e-12/(22e-27*9.4e-3))
    cases = [("BW D=6", 6.0, None, s_bao, rn.imh_blowwood), ("BW D=16", 16.0, None, s_bao, rn.imh_blowwood),
             ("BW D=30.5", 30.53, 6.47, s_bao, rn.imh_blowwood),
             ("HC D=30.5", 30.53, 6.47, s_bao, lambda Om: 0.18*imh("HC", Om))]
    for lab, D, S, st, m in cases:
        S = S or np.sqrt(8*D)/(np.pi*0.85)
        R, vf, vd, ex = cc_ratio(D, S, st, m)
        print(f"{lab:10s}: CC Raman/vac = {R/(vf+vd):.3f} (Raman/GH-only {R/vf:.3f}); exact linear = {ex:.3f}; "
              f"vac: freq {vf:.4g}, direct {vd:.4g}")
