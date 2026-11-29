"""Independent check of the vacuum timing diffusion with sqzcomb (https://github.com/TaN-MM-Org/sqzcomb):
its Newton soliton solver and its linearized drift matrix replace our lle.py; the diffusion is taken
from the left null vector (translation mode) of that matrix. Same normalized LLE as the paper:
  dA/dt = (-1 - i Delta) A + i d^2A/dtau^2 + i|A|^2 A + S + F,  <F F*> = delta(t-t') delta(tau-tau').
sqzcomb uses theta = 2 pi tau / L on its grid, so alpha = Delta, F = S, d2 = -2 (2 pi / L)^2.
Diffusion D: Var(tau_c) grows as D t, D = 2 sum_j |v_j|^2 / dtau, with v the left null vector of the
real-space drift matrix normalized to v^T (dA/dtau, dA*/dtau) = -1. Compared with the exact linear theory
of the paper (validation.json: 0.352 at Delta = 6, N = 128, L = 8; 0.624 at Delta = 16, N = 128, L = 6)."""
import json, numpy as np
from sqzcomb.soliton import newton_state, soliton_seed
from sqzcomb.linearize import fluctuation_matrix
out = {}
for D, N, L, ref in ((6.0, 128, 8.0, 0.352), (16.0, 128, 6.0, 0.624)):
    S = np.sqrt(8*D)/(np.pi*0.85); d2 = -2*(2*np.pi/L)**2
    psi = newton_state(soliton_seed(N, S, D, (d2,)), S, D, (d2,), tol=1e-10)
    psi = psi[0] if isinstance(psi, tuple) else psi
    M, modes = fluctuation_matrix(psi, D, (d2,))
    theta = 2*np.pi*np.arange(N)/N; k = modes
    T = np.exp(1j*np.outer(theta, k))                      # a(theta_j) = sum_k a_k e^{i k theta_j}
    T2 = np.block([[T, np.zeros_like(T)], [np.zeros_like(T), T.conj()]])
    Mr = T2 @ M @ np.linalg.inv(T2)
    w, VL = np.linalg.eig(Mr.T)                            # left eigenvectors: v^T Mr = w v^T
    i0 = np.argmin(np.abs(w)); v = VL[:, i0]
    kk = 2*np.pi*np.fft.fftfreq(N, d=L/N)
    dpsi = np.fft.ifft(1j*kk*np.fft.fft(psi))              # d psi / d tau
    v = -v/(v @ np.concatenate([dpsi, dpsi.conj()]))
    v1, v2 = v[:N], v[N:]
    dtau = L/N
    Dx = 2*np.sum(np.abs(v1)**2)/dtau                      # equals 2 sum |v2|^2/dtau when v2 = conj(v1)
    out[f"Delta{D:g}"] = dict(N=N, L=L, pump_S=S, zero_eigenvalue=abs(w[i0]), v2_equals_conj_v1=float(np.max(np.abs(v2 - v1.conj()))),
                              D_sqzcomb=float(Dx), D_paper=ref, rel_diff=float(Dx/ref - 1),
                              stable=bool(np.sort(w.real)[-2] < 0))
print(json.dumps(out, indent=1)); json.dump(out, open("sqz_crosscheck.json", "w"), indent=1)
