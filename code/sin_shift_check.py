"""Silicon nitride shock time implied by a measured self-frequency shift on the platform of Liu et al.
(Nat. Photonics 14, 486 (2020)). Their sample B (same 1.70 x 0.95 um cross-section and 19.6 GHz rate as sample A,
loaded linewidth kappa/2pi = 27 MHz, 3 dB bandwidth 26.9 nm, 94.6 fs pulses) showed a Raman self-frequency shift of
about 4.9 nm (their Methods). D1/2pi = 19.6 GHz and D2/2pi = 63.3 kHz (their Fig. 1d). The shock-term shift is
Omega = 8 tau_R D2 / (15 kappa D1^2 tau_s^4) (Yi et al. 2017; Yang et al. 2021, Eq. 21). The shock time of a given
response depends on the pulse width; we carry the value to the 131.6 fs width of sample A with the HC response shape
(tauR_ssfs). This neglects recoil from dispersive waves and mode crossings, which can change the shift (Yi et al. 2017),
so it is a rough estimate. Also gives the shift that 0.64 and 0.73 fs would predict for sample B."""
import numpy as np, json
from ssfs import tauR_ssfs
c, lam = 299792458.0, 1559.4e-9
D1, D2 = 2*np.pi*19.6e9, 2*np.pi*63.3e3
kapB, tsB, shiftB = 2*np.pi*27e6, 94.6e-15/1.7627, 4.9e-9
ratio = tauR_ssfs(tsB, "HC")/tauR_ssfs(131.6e-15, "HC")
Om = 2*np.pi*c*shiftB/lam**2
tau_at_B = Om*15*kapB*D1**2*tsB**4/(8*D2)
out = dict(tau_s_B_fs=tsB*1e15, width_ratio=ratio, tauR_at_B_fs=tau_at_B*1e15, tauR_at_A_fs=tau_at_B/ratio*1e15,
           predicted_shift_B_nm={f"{t:.2f}": (8*t*1e-15*ratio*D2/(15*kapB*D1**2*tsB**4))/(2*np.pi)*lam**2/c*1e9 for t in (0.64, 0.73)})
print(json.dumps(out, indent=1)); json.dump(out, open("sin_shift_check.json", "w"), indent=1)
