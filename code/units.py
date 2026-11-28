"""Physical-unit conversion of the normalized timing PSD, checked against
Bao et al., Nat. Phys. 17, 462 (2021), Eq. (1), using their simulation
parameters (Supplementary: L = 9.4 mm, T_R = 40.96 ps, kappa = 2pi*1.9 MHz,
kappa_e = 2pi*0.6 MHz, beta2 = -22 ps^2/km, gamma = 2.7 /W/km,
P_in = 156 mW, delta_omega = 2pi*29 MHz, omega0 = 2pi*193 THz)."""
import numpy as np
from lle import Soliton
HB = 1.054571817e-34

def phys(L, TR, kappa, kappa_e, beta2, gamma, Pin, dw, w0):
    s_tau = np.sqrt(kappa*TR/(abs(beta2)*L))              # dtau'/dt
    Delta = 2*dw/kappa
    S = (2/kappa)*np.sqrt(kappa_e*Pin/TR)*np.sqrt(2*gamma*L/(kappa*TR))
    eps2 = 2*gamma*L*HB*w0*s_tau/(kappa*TR)                 # symmetrized vacuum, <F F*> = hbar w0 kappa/2
    return dict(s_tau=s_tau, Delta=Delta, S=S, eps2=eps2)

def bao_eq1(w, w0, kappa, E, tau, beta2, vg):
    return HB*w0*kappa/(E*w**2)*(np.pi**2*tau**2/12 + beta2**2*vg**2/(3*tau**2*(w**2+kappa**2))
                                 + w*abs(beta2)*vg/(w**2+kappa**2))

if __name__ == "__main__":
    P = dict(L=9.4e-3, TR=40.96e-12, kappa=2*np.pi*1.9e6, kappa_e=2*np.pi*0.6e6,
             beta2=-22e-27, gamma=2.7e-3, Pin=0.156, dw=2*np.pi*29e6, w0=2*np.pi*193e12)
    p = phys(**P)
    print("normalized Delta = %.2f, S = %.2f" % (p['Delta'], p['S']))
    Lw = 20.0
    s = Soliton(Delta=p['Delta'], S=p['S'], N=1024, L=Lw)
    print("residual %.1e goldstone %.1e" % (s.residual, s.goldstone_residual()))
    dtau = s.L/s.N
    As = s.A - s.A_bg
    eta_num = np.sqrt(np.max(np.abs(As))**2/2)
    tau_phys = 1/(eta_num*p['s_tau'])
    E = (P['kappa']*P['TR']/(2*P['gamma']*P['L']))*np.sum(np.abs(As)**2)*dtau/p['s_tau']
    vg = P['L']/P['TR']
    print("soliton: tau = %.1f fs (sech), E = %.1f pJ  (Bao analytic set: 120 fs, 140 pJ)" % (tau_phys*1e15, E*1e12))
    for f in (1e3, 1e4, 1e5, 1e6, 1e7, 3e7, 1e8):
        w = 2*np.pi*f
        wn = 2*w/P['kappa']
        Sn = s.timing_psd([wn], lambda x: np.eye(2*s.N))[0]*p['eps2']/dtau
        Sphys = 2/(P['kappa']*p['s_tau']**2)*Sn
        Sb = bao_eq1(w, P['w0'], P['kappa'], E, tau_phys, P['beta2'], vg)
        print(f"f = {f:8.0e} Hz: model {Sphys:.3e} s^2/Hz, Bao Eq.(1) {Sb:.3e}, ratio {Sphys/Sb:.3f}")
