"""Detuning-scan test for device B: can readings of the low-offset timing noise at several detunings,
with NO absolute calibration, tell the vacuum-only model from the full model?
Inputs: full-model runs for device B of Bao et al. (Nat. Phys. 17, 462 (2021)), kappa/2pi = 0.8 MHz, offset 10 kHz
(abs_devB_dw*.json and abs_devB_k0.8.json from absolute.py). A reading is ln S(x) at detuning x, with a Gaussian
error sigma (= relative error of S). Each model is fitted with a free overall scale lnA, so any calibration factor
(time scale, pulse energy, nonlinearity) drops out; only how the noise changes with detuning is tested.
Uses labplan (https://github.com/TaN-MM-Org/labplan): labplan.fit and labplan.goodness_of_fit (chi-squared p-value).
Power = fraction of simulated data sets for which the wrong model is rejected at p < 0.01."""
import json, glob, numpy as np
from labplan import Model, fit, goodness_of_fit
runs = {}
for f in glob.glob("abs_devB_dw*.json") + ["abs_devB_k0.8.json"]:
    d = json.load(open(f)); row = [r for r in d["rows"] if r["offset_kHz"] == 10.0][0]
    runs[d["inputs"]["detuning_MHz"]] = (row, d["tau_s_fs"], d["dw_over_kappa"])
X = np.array(sorted(runs)); v = np.array([runs[x][0]["vac_only"] for x in X])
out = {"detunings_MHz": X.tolist(), "tau_s_fs": [runs[x][1] for x in X], "dw_over_kappa": [runs[x][2] for x in X],
       "kappa_MHz": 0.8, "offset_kHz": 10.0, "vac_exponent": float(np.polyfit(np.log(X), np.log(v), 1)[0])}
rng = np.random.default_rng(1)
for t in ("1.80", "2.49", "2.70"):
    rat = np.array([runs[x][0][f"ratio_tau{t}"] for x in X])
    tot = v*rat
    out[f"ratio_tau{t}"] = rat.tolist()
    out[f"total_exponent_tau{t}"] = float(np.polyfit(np.log(X), np.log(tot), 1)[0])
    out[f"ends_ratio_tau{t}"] = float(tot[-1]/tot[0]); out["ends_ratio_vac"] = float(v[-1]/v[0])
    for name, truth, shape in (("vacuum-only fitted to full-model data", np.log(tot), np.log(v)),
                               ("full model fitted to vacuum-only data", np.log(v), np.log(tot))):
        m = Model(name=name, f=lambda th, x, shape=shape: th[0] + np.interp(x[:, 0], X, shape),
                  param_names=("lnA",), reference="this work (device B of Bao et al. 2021, full-model runs)")
        # designs: all detunings, and the five at or below the published operating point (8.995 MHz),
        # which need no more pump power than the published measurement
        for dname, sel in (("all", X > 0), ("upto9MHz", X <= 9.0)):
            Xs, tr = X[sel], truth[sel]
            for sig in (0.05, 0.1, 0.2):
                # noise-free expectation of chi-squared, from a labplan fit of the exact predicted readings
                r0 = fit(m, Xs[:, None], tr, [0.0], sigmas=sig); g0 = goodness_of_fit(r0)
                rej = 0; nmc = 1000
                for _ in range(nmc):
                    y = tr + sig*rng.standard_normal(Xs.size)
                    g = goodness_of_fit(fit(m, Xs[:, None], y, [0.0], sigmas=sig))
                    rej += g["p_value"] < 0.01
                out[f"tau{t}|{name}|{dname}|sigma{sig}"] = dict(n=int(Xs.size), chi2_expected=g0["chi2"], dof=g0["dof"],
                                                                p_expected=g0["p_value"], power_p001=rej/nmc)
print(json.dumps(out, indent=1)); json.dump(out, open("plan_detuning.json", "w"), indent=1)
