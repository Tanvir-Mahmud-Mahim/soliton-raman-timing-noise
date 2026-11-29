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

# Same factors measured against Eq. (1) of Bao et al. evaluated with the stated parameters, the curve the data were
# compared with (Table S1 of their supplement: T_R = 107 ps, beta2 = -33 ps^2/km, L = 22 mm, tau = 245 fs, E = 100 pJ,
# kappa = 2pi 0.8 MHz). Our one-sided vacuum-only spectrum is compared with 2 x Eq. (1) (Eq. (1) is two-sided; vac_check.py).
from units import bao_eq1
w0 = 2*np.pi*193.4e12; kapB = 2*np.pi*0.8e6
eq1 = {r["offset_kHz"]: 2*bao_eq1(2*np.pi*r["offset_kHz"]*1e3, w0, kapB, 100e-12, 245e-15, -33e-27, 22e-3/107e-12)
       for r in d[0.8]["rows"]}
out["vac_over_eq1"] = {str(k): r["vac_only"]/eq1[r["offset_kHz"]] for k, r in zip(eq1, d[0.8]["rows"])}
for t in ("1.80", "2.49", "2.70"):
    tot = np.array([d[k]["rows"][0][f"total_tau{t}"] for k in ks])/eq1[d[0.8]["rows"][0]["offset_kHz"]]
    lk = np.log(ks); i = np.where(tot < 1)[0][0]
    kneed = float(np.exp(np.interp(0.0, [np.log(tot[i]), np.log(tot[i-1])], [lk[i], lk[i-1]])))
    out[f"tau{t}"]["vs_eq1"] = dict(kappa_needed_MHz=kneed, kappa_factor=kneed/0.8, energy_factor=float(tot[0]),
                                    timescale_factor=float(np.sqrt(tot[0])))
# energy and width of our device-B soliton (vacuum-only model, gamma = 2.7 /W/km), and the part of the gap they explain
from final_raman import device, DEV
from lle import Soliton
TRb, b2b, Lb, kb, dwb, tsb = DEV["fig2b"]; Db, Sb, stb, _ = device(TRb, b2b, Lb, kb, dwb, tsb)
sb = Soliton(Delta=Db, S=Sb, N=1024, L=20.0); dtb = sb.L/sb.N; Ib = np.abs(sb.A - sb.A_bg)**2; ttb = np.arange(sb.N)*dtb
i0 = int(Ib.argmax()); hb = Ib.max()/2; r_ = i0
while Ib[r_] > hb: r_ += 1
l_ = i0
while Ib[l_] > hb: l_ -= 1
fw = (ttb[r_-1] + (hb-Ib[r_-1])/(Ib[r_]-Ib[r_-1])*dtb) - (ttb[l_] + (hb-Ib[l_])/(Ib[l_+1]-Ib[l_])*dtb)
tau_own = fw/1.7627/stb; E_own = (kb*TRb/(2*2.7e-3*Lb))*np.sum(Ib)*dtb/stb
own = bao_eq1(2*np.pi*1e4, w0, kapB, E_own, tau_own, -33e-27, 22e-3/107e-12)/bao_eq1(2*np.pi*1e4, w0, kapB, 100e-12, 245e-15, -33e-27, 22e-3/107e-12)
out["own_soliton"] = dict(E_pJ=E_own*1e12, tau_fs=tau_own*1e15, eq1_own_over_stated=own,
                          rest={k: v/own for k, v in out["vac_over_eq1"].items()})
print(out["own_soliton"])
print(json.dumps({k: out[k] for k in out if k == "vac_over_eq1"}), {t: out[f"tau{t}"]["vs_eq1"] for t in ("1.80", "2.49", "2.70")})
json.dump(out, open("reconcile_B.json", "w"), indent=1)
