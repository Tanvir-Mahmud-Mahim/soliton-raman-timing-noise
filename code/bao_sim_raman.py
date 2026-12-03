"""Raman noise implied by the Raman response that Bao et al. used in their own simulations.
Nat. Phys. 17, 462 (2021), Methods: delayed Raman response with a Lorentzian gain spectrum centred at 14 THz,
3 dB bandwidth 5 THz, f_R = 0.15 (the arXiv version gives f_R = 0.22); quantum (vacuum) noise only.
We model this response as a damped oscillator, h(t) ~ exp(-G t) sin(W t) with W = 2 pi 14 THz and G = pi 5 THz
(half width at half maximum of the gain peak), normalized to unit area, and apply the fluctuation-dissipation
theorem to it. Outputs: shock time at the simulated soliton width, exact G, the simple law, and the full model
(steady shift included) for their simulation parameters (device "sim")."""
import numpy as np, json, warnings; warnings.filterwarnings("ignore")
import silica_models as sm
from silica_models import t, h_BW
W, G = 2*np.pi*14e12, np.pi*5e12
h = h_BW(t, t1=1/W, t2=1/G); sm.MODELS["BAOSIM"] = h/np.trapezoid(h, t)
from final_raman import raman_ratio, device, DEV
from lle_full import SolitonFR
HB, KB = 1.054571817e-34, 1.380649e-23
nu = np.linspace(1e9, 40e12, 8000); Om = 2*np.pi*nu
out = {"note": "Bao et al. simulation response: Lorentzian gain at 14 THz, 3 dB width 5 THz; damped-oscillator model"}
peak = nu[np.argmax(sm.imh("BAOSIM", Om))]; out["gain_peak_THz"] = peak/1e12
D, S, st, dw = device(*DEV["sim"]); kap = DEV["sim"][3]
ts = np.sqrt(DEV["sim"][2]/DEV["sim"][0]*DEV["sim"][1]/(2*dw)); out["tau_s_fs"] = ts*1e15; out["dw_over_kappa"] = dw/kap
vac0 = json.load(open("final_devices.json"))["sim"]["vac0"]
for fR in (0.15, 0.22):
    ImH = fR*sm.imh("BAOSIM", Om)
    w = np.sinh(np.pi*Om*ts/2)**2
    tauR = np.trapezoid(Om**3*ImH/w, Om)/np.trapezoid(Om**4/w, Om)
    def Gx(T):
        n = 1/np.expm1(HB*Om/(KB*T)) if T > 0 else 0*Om
        return 3*np.pi*ts**5*2*np.trapezoid(Om**4*ImH*(n + 0.5)/w, Om)
    s = SolitonFR(D, S, st, "BAOSIM", fR)
    row = dict(fR=fR, tauR_fs=tauR*1e15, G300=Gx(300.0), law_R=Gx(300.0)*dw/kap, gold=s.goldstone_residual())
    for T in (300.0, 0.0):
        v, r = raman_ratio(s, st, "BAOSIM", fR, T)[0]
        row[f"{T:g}K"] = dict(raman_over_vac=r, vac_over_vac0=v/vac0, total_over_vac0=v*(1 + r)/vac0)
    out[f"fR{fR}"] = row; print(json.dumps(row), flush=True)
json.dump(out, open("bao_sim_raman.json", "w"), indent=1)
print("gain peak", out["gain_peak_THz"], "THz; tau_s", out["tau_s_fs"], "fs; dw/kappa", out["dw_over_kappa"])
