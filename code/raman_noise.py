"""Thermal + quantum Raman (phonon) noise vs loss-vacuum noise in soliton timing.
Raman Langevin term (Drummond & Corney, JOSA B 18, 139 (2001), Eq. 6.16, symmetric ordering):
  dA/dT += i A xi_R,   <xi_R(Om,T) xi_R*(Om',T')> = 2 hbar w0 g_P f_R |Im h(Om)| [n_th(|Om|)+1/2] d(T-T') d(Om-Om'),
  g_P = gamma L / T_R.  In LLE-normalized units (A' = A sqrt(2 gamma L/(kappa T_R)), t' = kappa T/2,
  tau' = tau s_tau) its strength relative to the loss-vacuum noise <F F*> = hbar w0 kappa/2 is
  2 F(Om),  F(Om) = f_R |Im h(Om)| [n_th(|Om|) + 1/2],  Om = k s_tau (physical angular frequency).
"""
import numpy as np, warnings, sys
warnings.filterwarnings("ignore")
from lle import Soliton
HB, KB = 1.054571817e-34, 1.380649e-23

def imh_lorentz(Om, fR=0.22, nuR=14e12, fwhm=5e12):
    W, G = 2*np.pi*nuR, np.pi*fwhm       # G = half width (rad/s)
    h = (W**2 + G**2)/(W**2 + G**2 - Om**2 - 2j*G*Om)    # damped oscillator, h(0)=1
    return fR*np.abs(h.imag)

def imh_blowwood(Om, fR=0.18, t1=12.2e-15, t2=32e-15):
    W, G = 1/t1, 1/t2
    h = (W**2 + G**2)/(W**2 + G**2 - Om**2 - 2j*G*Om)
    return fR*np.abs(h.imag)

def Fspec(Om, T, model):
    Om = np.abs(Om) + 1e-3
    n = 1/np.expm1(HB*Om/(KB*T)) if T > 0 else 0*Om
    return model(Om)*(n + 0.5)

def ratio(Delta, S, s_tau, T=300.0, model=imh_lorentz, N=1024, L=20.0, dR=0.0, omegas=(1e-3,)):
    s = Soliton(Delta=Delta, S=S, N=N, L=L, dR=dR)
    assert s.residual < 1e-8 and s.goldstone_residual() < 1e-2
    Om = s.k*s_tau
    c = 2*Fspec(Om, T, model)                       # per-grid covariance of xi in vacuum units
    U = s.U
    C = (U.conj().T @ np.diag(c) @ U).real           # real-space covariance (circulant)
    A = s.A
    B = np.vstack([np.diag(1j*A), np.diag(-1j*A.conj())])   # forcing [dA; dA*] = B xi
    SR = s.W @ (B @ C @ B.conj().T) @ s.W.conj().T
    out = []
    for w in omegas:
        h1, h2 = s.response_rows(w); h = np.concatenate([h1, h2])
        vac = np.real(h @ h.conj())
        ram = np.real(h @ SR @ h.conj())
        out.append(ram/vac)
    F0 = Fspec(np.array([2*np.pi*1e9]), T, model)[0]
    return np.array(out), F0

if __name__ == "__main__":
    # Bao et al. 2021 Supplementary simulation set: L=9.4 mm, T_R=40.96 ps, kappa=2pi*1.9 MHz,
    # beta2=-22 ps^2/km  -> s_tau = sqrt(kappa T_R/(|beta2| L))
    sims = {"Bao sim (Delta=30.5)": (30.53, 6.47, 2*np.pi*1.9e6, 40.96e-12, 22e-27, 9.4e-3)}
    # Table S1 sets (no detuning given): Delta inferred from tau via tau^2 = v_g|b2|/(2 dw)
    for name, TR, b2, L, tau, kap in (("Fig.2A 21.9 GHz", 46e-12, 21e-27, 9.4e-3, 131e-15, 2*np.pi*2.1e6),
                                      ("Fig.2B 9.4 GHz", 107e-12, 33e-27, 22e-3, 245e-15, 2*np.pi*0.8e6)):
        vg = L/TR; dw = vg*b2/(2*tau**2); D = 2*dw/kap
        sims[name] = (D, np.sqrt(8*D)/(np.pi*0.85), kap, TR, b2, L)
    for name, (D, S, kap, TR, b2, L) in sims.items():
        s_tau = np.sqrt(kap*TR/(b2*L))
        for mname, model in (("Lorentz(Bao)", imh_lorentz), ("Blow-Wood", imh_blowwood)):
            r, F0 = ratio(D, S, s_tau, model=model, omegas=(1e-3, 4*D/np.pi, 30*D))
            r0, _ = ratio(D, S, s_tau, T=0.0, model=model, omegas=(1e-3,))
            print(f"{name:22s} Delta={D:5.1f} {mname:12s} F(0)={F0:.4f}: Raman/vacuum at low offset {r[0]:.2f} "
                  f"(T=0: {r0[0]:.3f}), at w_x {r[1]:.2f}, high {r[2]:.2f}; 3.2*F0*Delta={3.2*F0*D:.2f}")
