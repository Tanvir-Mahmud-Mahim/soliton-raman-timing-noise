"""Allan deviation of the vacuum-only model of Bao et al. (Nat. Phys. 17, 462 (2021)) for their 9.4 GHz device,
from their Eq. (S1), sigma(tau) = sqrt(2 * int_0^fh 4 S_t(f) sin^4(pi f tau)/(pi f tau)^2 df), fh = 10 MHz, with S_t from
their Eq. (1) (bao_eq1 in units.py, evaluated at omega = 2 pi f) and their stated parameters (Table S1: T_R = 107 ps,
beta2 = -33 ps^2/km, L = 22 mm, tau = 245 fs, E = 100 pJ, kappa = 2 pi 0.8 MHz). The factor 4 is theirs (two solitons,
single-sided spectra). Compared by eye with the solid 1x line of their Fig. 1f: about 0.20 fs at 1 us and 0.64 fs at
10 us (read from the published figure, a few percent accuracy)."""
import numpy as np, json
from units import bao_eq1
w0, kap = 2*np.pi*193.4e12, 2*np.pi*0.8e6
S = lambda f: bao_eq1(2*np.pi*f, w0, kap, 100e-12, 245e-15, -33e-27, 22e-3/107e-12)
fs = np.logspace(0, 7, 200001); out = {}
for tA in (1e-6, 2e-6, 10e-6, 30e-6):
    sig = np.sqrt(2*np.trapezoid(4*S(fs)*np.sin(np.pi*fs*tA)**4/(np.pi*fs*tA)**2, fs))
    out[f"{tA*1e6:g}us"] = dict(allan_fs=sig*1e15, sigma2_over_tau_ps2_per_s=sig**2/tA/1e-24)
    print(f"{tA*1e6:5g} us: {sig*1e15:.3f} fs")
json.dump(out, open("bao_allan_check.json", "w"), indent=1)
