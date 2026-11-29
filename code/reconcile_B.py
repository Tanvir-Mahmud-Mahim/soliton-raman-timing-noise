"""What would make the full model agree with the device-B data of Bao et al. (Nat. Phys. 17, 462 (2021))?
Bao et al. report that the measured spectrum matches their vacuum-only model computed with the stated
parameters (kappa/2pi = 0.8 MHz, E = 100 pJ, tau_s = 245 fs, beta2 = -33 ps^2/km). Here 'agreement' means:
full-model total = vacuum-only model at the stated parameters (10 kHz offset; 30 and 100 kHz give the same).
(1) Loaded linewidth: full-model runs at kappa/2pi = 0.8, 1.6, 2.4, 3.2 MHz with the detuning fixed
    (abs_devB_k*.json); the kappa at which total/vac(0.8 MHz) = 1, by log-log interpolation.
(2) Pulse energy: the vacuum and Raman parts both scale as 1/E at fixed width and detuning, so E would have to be
    (total/vac) times the stated 100 pJ. The stated 100 pJ equals the soliton energy 2|beta2|/(gamma tau_s) for
    gamma = 2.7 /W/km, so this is the same as gamma being that many times smaller.
(3) Time scale of the timing measurement: sqrt(total/vac) (the spectrum scales as its square)."""
import json, numpy as np
ks = (0.8, 1.6, 2.4, 3.2); d = {k: json.load(open(f"abs_devB_k{k}.json")) for k in ks}
vac0 = d[0.8]["rows"][0]["vac_only"]; out = {"stated_kappa_MHz": 0.8, "stated_E_pJ": 100.0,
       "E_from_soliton_relation_pJ": 2*33e-27/(2.7e-3*245e-15)*1e12}
for t in ("1.80", "2.49", "2.70"):
    tot = np.array([d[k]["rows"][0][f"total_tau{t}"]/vac0 for k in ks])
    lk = np.log(ks); i = np.where(tot < 1)[0][0]
    kneed = float(np.exp(np.interp(0.0, [np.log(tot[i]), np.log(tot[i-1])], [lk[i], lk[i-1]])))
    out[f"tau{t}"] = dict(total_over_vac_vs_kappa=dict(zip([str(k) for k in ks], tot.round(4).tolist())),
                          kappa_needed_MHz=kneed, kappa_factor=kneed/0.8, energy_factor=float(tot[0]),
                          timescale_factor=float(np.sqrt(tot[0])))
    out[f"tau{t}"]["vac_scaling_check"] = {str(k): d[k]["rows"][0]["vac_only"]/vac0 for k in ks}
print(json.dumps(out, indent=1)); json.dump(out, open("reconcile_B.json", "w"), indent=1)
