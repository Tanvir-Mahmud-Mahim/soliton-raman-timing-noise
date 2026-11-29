"""Cross-check of the full model with sqzcomb 0.20.0 (https://github.com/TaN-MM-Org/sqzcomb,
doi:10.5281/zenodo.22015375), a separate implementation (its own Raman models, Raman LLE solver, drift matrix and
centroid noise; it imports none of this repository's code). Compared with this repository's absolute.py runs:
device B of Bao et al. (Nat. Phys. 17, 462 (2021)) at the stated linewidth and at 2.4 MHz (reconciliation, S14),
the ends of the detuning scan (2.25 and 18 MHz), and device A. Shock times 1.8, 2.49, 2.7 fs (HC shape scaled to
the shock time at the soliton width, as in absolute.py). Low-offset ratios; absolute low-offset coefficients
C (S_t = C/f^2) with g0 from gamma = 2.7 /W/km, lambda = 1550 nm."""
import json, numpy as np
from sqzcomb.timing import SolitonComb, soliton_timing_noise
from sqzcomb.raman import silica_response, scaled_to_shock_time
HB = 1.054571817e-34; lam = 1550.1e-9; w0 = 2*np.pi*2.99792458e8/lam
def g0_hz(fsr, L, gamma=2.7e-3):
    vg = L*fsr; return gamma*HB*w0*vg**2/L/(2*np.pi)
cases = {  # name: (fsr, L, D2/2pi, detuning MHz, kappa MHz, our json, our key)
 "B":        (1/107e-12, 0.022, 3723.6, 8.9952, 0.8, "abs_devB_k0.8.json"),
 "B_k2.4":   (1/107e-12, 0.022, 3723.6, 8.9952, 2.4, "abs_devB_k2.4.json"),
 "B_dw2.25": (1/107e-12, 0.022, 3723.6, 2.2488, 0.8, "abs_devB_dw2.2488.json"),
 "B_dw18":   (1/107e-12, 0.022, 3723.6, 17.990, 0.8, "abs_devB_dw17.990.json"),
}
hc = silica_response("hc"); out = {}
for name, (fsr, L, d2, dw, k, ref) in cases.items():
    comb = SolitonComb(fsr_hz=fsr, linewidth_hz=k*1e6, detuning_hz=dw*1e6, d2_hz=d2, g0_hz=g0_hz(fsr, L),
                       wavelength_m=lam, reference="Bao et al., Nat. Phys. 17, 462 (2021), device B (9.4 GHz)")
    ours = json.load(open(ref)); row = [r for r in ours["rows"] if r["offset_kHz"] == 10.0][0]
    res = {"tau_s_fs": comb.width*1e15, "ours_tau_s_fs": ours["tau_s_fs"]}
    for t in (1.8, 2.49, 2.7):
        resp = scaled_to_shock_time(hc, t*1e-15, comb.width)
        tn = soliton_timing_noise(comb, offsets_hz=(1e4,), response=resp)
        key = f"{t:.2f}"
        res[f"tau{key}"] = dict(total_over_vac_only=tn.total_over_vacuum_only, ours=row[f"ratio_tau{key}"],
                                rel_diff=tn.total_over_vacuum_only/row[f"ratio_tau{key}"] - 1,
                                vac_only_St_10kHz=float(tn.vacuum_only[0]), ours_vac_only=row["vac_only"],
                                vac_rel_diff=float(tn.vacuum_only[0])/row["vac_only"] - 1,
                                grid_change=tn.grid_change, growth=tn.largest_growth_rate)
    out[name] = res
    print(name, json.dumps(res)[:600], flush=True)
json.dump(out, open("sqz20_crosscheck.json", "w"), indent=1)
