"""Can a soliton exist in the resonator of Jeong et al. (Optica 7, 1108 (2020)) for a given loaded linewidth?
Stated: intrinsic Q = 1.06e8, pump 40 mW (taken as the power in the coupling fiber), Kerr shift per photon
g = 1.6e-3 rad/s, wavelength 1550 nm. Normalized LLE (Herr et al. 2014): f^2 = 8 g kappa_ex P /(kappa^3 hbar w0),
zeta = 2 dw/kappa; single solitons exist only for zeta < pi^2 f^2 / 8. kappa = kappa_0 + kappa_ex."""
import numpy as np, json
HB = 1.054571817e-34; c = 299792458.0
w0 = 2*np.pi*c/1550e-9; Q0 = 1.06e8; k0 = w0/Q0; g = 1.6e-3; P = 0.040
def margin(kap, dw):
    kex = kap - k0
    if kex <= 0: return -np.inf
    f2 = 8*g*kex*P/(kap**3*HB*w0); zeta = 2*dw/kap
    return np.pi**2*f2/8 - zeta            # > 0: soliton allowed
out = dict(kappa0_MHz=k0/2/np.pi/1e6, f2_at_stated_linewidth=None, cases={})
kap_s = 1.2e7                                   # stated full linewidth, rad/s
kex = kap_s - k0; out["f2_at_stated_linewidth"] = 8*g*kex*P/(kap_s**3*HB*w0); out["zeta_stated"] = 2*2*np.pi*7.0e6/kap_s
grid = 2*np.pi*np.linspace(1.83, 20, 20000)*1e6
for name, dwM in (("stated 7.0 MHz", 7.0), ("width 16.0 MHz", 16.0)):
    ok = [k for k in grid if margin(k, 2*np.pi*dwM*1e6) > 0]
    out["cases"][name] = dict(allowed_kappa_MHz=[min(ok)/2/np.pi/1e6, max(ok)/2/np.pi/1e6] if ok else None)
best = max(grid, key=lambda k: 8*g*(k - k0)*P/(k**3*HB*w0)); out["max_f2"] = 8*g*(best - k0)*P/(best**3*HB*w0); out["kappa_at_max_f2_MHz"] = best/2/np.pi/1e6
print(json.dumps(out, indent=1)); json.dump(out, open("jeong_power.json", "w"), indent=1)
# smallest fiber pump power that allows the 16 MHz detuning at the best coupling
def pmin(dw):
    best = np.inf
    for k in grid:
        kex = k - k0
        if kex <= 0: continue
        # zeta < pi^2 f^2/8  ->  P > zeta*8/pi^2 * kappa^3 hbar w0 / (8 g kex)
        best = min(best, (2*dw/k)*8/np.pi**2*k**3*HB*w0/(8*g*kex))
    return best
out["min_power_mW_for_16MHz"] = pmin(2*np.pi*16e6)*1e3; out["min_power_mW_for_7MHz"] = pmin(2*np.pi*7e6)*1e3
print("Pmin 16 MHz (mW):", out["min_power_mW_for_16MHz"], " Pmin 7 MHz:", out["min_power_mW_for_7MHz"])
json.dump(out, open("jeong_power.json", "w"), indent=1)
# Alternative reading: 40 mW is the power absorbed by the resonator; fiber power = P / (4 eta (1 - eta))
def margin_abs(kap, dw):
    kex = kap - k0
    if kex <= 0: return -np.inf
    eta = kex/kap; Pf = P/(4*eta*(1 - eta))
    f2 = 8*g*kex*Pf/(kap**3*HB*w0); return np.pi**2*f2/8 - 2*dw/kap
alt = {}
for name, dwM in (("stated 7.0 MHz", 7.0), ("width 16.0 MHz", 16.0)):
    ok = [k for k in grid if margin_abs(k, 2*np.pi*dwM*1e6) > 0]
    alt[name] = [min(ok)/2/np.pi/1e6, max(ok)/2/np.pi/1e6] if ok else None
eta_s = (kap_s - k0)/kap_s; alt["fiber_power_mW_at_stated_linewidth"] = P/(4*eta_s*(1 - eta_s))*1e3
alt["absorbed_fraction_at_allowed_edges"] = [4*((k - k0)/k)*(1 - (k - k0)/k) for k in (2*np.pi*2.56e6, 2*np.pi*6.36e6)]
out["if_40mW_is_absorbed"] = alt; print(json.dumps(alt, indent=1)); json.dump(out, open("jeong_power.json", "w"), indent=1)
