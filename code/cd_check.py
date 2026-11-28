"""Cross-check against Corney and Drummond, 'Quantum noise in optical fibers II: Raman jitter in soliton
communications' (arXiv:quant-ph/9912096; J. Opt. Soc. Am. B 18, 153 (2001)).
1) Their single-Lorentzian Raman model (Sec. 4C: F1 = 0.7263, delta1 = 20e12 /s, Omega1 = 75.4e12 rad/s) has
   Raman fraction f = F1*d*W/(d^2+W^2) and shock time tau_R = f * <t> with <t> = 2d/(d^2+W^2).
   The low-frequency (classical) limit of their fluorescence function F = (1/2)[n_th+1/2] alpha^R, with
   alpha^R = 2 Im h~ (fraction included), is F(0) = (k_B T/hbar) tau_R. They print F(0) = 4.6e-2 at 300 K.
2) Long-pulse limit of Eq. (3) of the paper: G -> 3*pi*int Omega^4 dOmega / sinh^2(pi Omega tau_s/2) * tau_s^5 * Phi0
   = (32/5) Phi0, checked numerically here; and their I(t0->inf) = (4/15) F(0) checked by quadrature.
3) Mapping: their Gordon-Haus noise (gain + loss, strength (aG+aA)/(2n)) -> resonator vacuum noise (loss only,
   aA/(2n)); their loss per dispersion length aA -> kappa*T0 with delta_omega = 1/(2 T0). Their Eq. (5.1) ratio
   6 I/aG then becomes R = 12 I/aA = (48/15) F(0) * 2 delta_omega/kappa = (32/5)(k_B T/hbar) tau_R delta_omega/kappa."""
import numpy as np, json
from scipy.integrate import quad
HB, KB, T = 1.054571817e-34, 1.380649e-23, 300.0
F1, d, W = 0.7263, 20e12, 75.4e12
f = F1*d*W/(d**2 + W**2); tbar = 2*d/(d**2 + W**2); tauR = f*tbar
F0 = KB*T/HB*tauR
# numerical low-frequency limit of (1/2)(n_th+1/2)*2*Im h~(w) with h(t) = F1 d exp(-d t) sin(W t)
w = 1e9; hw = F1*d*W/((d - 1j*w)**2 + W**2); n = 1/np.expm1(HB*w/(KB*T))
F0_num = 0.5*(n + 0.5)*2*hw.imag
# long-pulse limit of Eq. (3): coefficient c in G = c*Phi0 (tau_s = 1)
c = 3*np.pi*quad(lambda x: (x**4/np.sinh(np.pi*x/2)**2) if x != 0 else 0.0, -40, 40, limit=400)[0]
# I(t0 -> inf) / F(0) = int tanh^2 sech^4
I_over_F = quad(lambda t: np.tanh(t)**2/np.cosh(t)**4, -40, 40)[0]
out = dict(raman_fraction=f, mean_delay_fs=tbar*1e15, tauR_fs=tauR*1e15, F0_from_tauR=F0, F0_numeric=F0_num,
           F0_printed=4.6e-2, G_long_pulse_coeff=c, G_coeff_expected=32/5, I_over_F0=I_over_F, I_expected=4/15,
           mapped_coeff=12*I_over_F*2, note="mapped_coeff should equal 32/5 = 6.4")
print(json.dumps(out, indent=1)); json.dump(out, open("cd_check.json", "w"), indent=1)
