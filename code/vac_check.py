"""Vacuum part vs the analytic model of Bao et al. (Nat. Phys. 17, 462 (2021), Eq. 1), using the
simulation parameters stated in their Methods: L = 9.4 mm, T_R = 40.96 ps, kappa = 2pi 2.1 MHz,
kappa_e = 2pi 0.7 MHz, beta2 = -22 ps^2/km, gamma = 2.7 /W/km, P_in = 156 mW, dw = 2pi 29 MHz."""
import numpy as np, json
from lle import Soliton
from units import phys, bao_eq1
P = dict(L=9.4e-3, TR=40.96e-12, kappa=2*np.pi*2.1e6, kappa_e=2*np.pi*0.7e6, beta2=-22e-27,
         gamma=2.7e-3, Pin=0.156, dw=2*np.pi*29e6, w0=2*np.pi*193e12)
p = phys(**P); s = Soliton(Delta=p['Delta'], S=p['S'], N=1024, L=20.0)
dtau = s.L/s.N; As = s.A - s.A_bg
I = np.abs(As)**2; tt = np.arange(s.N)*dtau; i0 = int(I.argmax()); h = I.max()/2
r = i0
while I[r] > h: r += 1
l = i0
while I[l] > h: l -= 1
xr = tt[r-1] + (h-I[r-1])/(I[r]-I[r-1])*dtau; xl = tt[l] + (h-I[l])/(I[l+1]-I[l])*dtau
# tau_s = sech width fitted to the half-maximum full width of the computed pulse (FWHM = 1.7627 tau_s)
tau = (xr-xl)/1.7627/p['s_tau']
tau_peak = 1/(np.sqrt(I.max()/2)*p['s_tau'])   # width read from the peak amplitude, for comparison
tau_energy = np.sum(I)*dtau/(2*I.max())/p['s_tau']   # width read from energy and peak
E = (P['kappa']*P['TR']/(2*P['gamma']*P['L']))*np.sum(np.abs(As)**2)*dtau/p['s_tau']
out = dict(Delta=p['Delta'], S=p['S'], tau_fs=tau*1e15, tau_peak_fs=tau_peak*1e15, tau_energy_fs=tau_energy*1e15, E_pJ=E*1e12, rows=[])
for f in (1e3, 1e4, 1e5, 3e5, 1e6, 3e6, 1e7):
    w = 2*np.pi*f; Sn = s.timing_psd([2*w/P['kappa']], lambda x: np.eye(2*s.N))[0]*p['eps2']/dtau
    Sp = 2/(P['kappa']*p['s_tau']**2)*Sn; Sb = bao_eq1(w, P['w0'], P['kappa'], E, tau, P['beta2'], P['L']/P['TR'])
    Sbp = bao_eq1(w, P['w0'], P['kappa'], E, tau_peak, P['beta2'], P['L']/P['TR'])
    out["rows"].append(dict(f=f, model=Sp, eq1=Sb, ratio=Sp/Sb, ratio_peakwidth=Sp/Sbp)); print(f"{f:.0e} Hz  ratio {Sp/Sb:.3f}")
print("Delta %.2f S %.2f tau %.1f fs E %.1f pJ" % (p['Delta'], p['S'], tau*1e15, E*1e12))
json.dump(out, open("vac_check.json", "w"), indent=1)
