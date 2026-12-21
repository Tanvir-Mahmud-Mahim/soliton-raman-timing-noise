"""Zero-point part of the Raman timing noise expressed through the self-frequency shift.
Exact identity (sech soliton, same weight as the shock time):
  G(T) = (32/5) tau_R <Om (n_th + 1/2)>_w ,  w(Om) = Om^3 f_R Im h(Om) / sinh^2(pi Om tau_s/2)
so at T = 0:  G0 = (16/5) tau_R Om_bar, Om_bar = <Om>_w (mean angular frequency of the vibrations that cause the shift).
Also tests the simple interpolation G(T) ~ (32/5) tau_R sqrt((kT/hbar)^2 + (Om_bar/2)^2), with Om_bar from the weight
and with the width-only estimate Om_bar = c/tau_s, c = 2 I5/(pi I4) = 1.5248 (I_n = int_0^inf x^n/sinh^2 x dx), which is exact
when f_R Im h is proportional to Om over the soliton band; then G0 = (16/5) c tau_R/tau_s = 4.879 tau_R/tau_s."""
from scipy.integrate import quad
import numpy as np, json
import glaw, ssfs
HB, KB = 1.054571817e-34, 1.380649e-23
Om = glaw.Om
def weights(ts, m):
    w = Om**3*glaw.IMH[m]/np.sinh(np.pi*Om*ts/2)**2
    return w/np.trapezoid(w, Om)
I5 = quad(lambda x: x**5/np.sinh(x)**2, 1e-9, 60)[0]; I4 = quad(lambda x: x**4/np.sinh(x)**2, 1e-9, 60)[0]
C = 2*I5/(np.pi*I4)
out = {"c": C}
for m in ("HC", "LA"):
    for ts_fs in (118, 131, 188, 245):
        ts = ts_fs*1e-15; w = weights(ts, m); tR = ssfs.tauR_ssfs(ts, m)
        Ob = np.trapezoid(w*Om, Om)
        row = {"tauR_fs": tR*1e15, "Ombar_over_2pi_THz": Ob/2/np.pi/1e12, "Tstar_K": HB*Ob/(2*KB)}
        for T in (0, 4, 20, 50, 77, 150, 300):
            n = 1/np.expm1(HB*Om/(KB*T)) if T > 0 else 0*Om
            ident = 32/5*tR*np.trapezoid(w*Om*(n+0.5), Om)
            simple = 32/5*tR*np.sqrt((KB*T/HB)**2 + (Ob/2)**2)
            width = 32/5*tR*np.sqrt((KB*T/HB)**2 + (C/ts/2)**2)
            row[f"T{T}"] = {"G": glaw.G(ts, T, m), "identity": ident, "simple": simple, "simple_err_pct": 100*(simple/glaw.G(ts, T, m)-1),
                            "width_only": width, "width_only_err_pct": 100*(width/glaw.G(ts, T, m)-1)}
        out[f"{m}_{ts_fs}"] = row
        print(m, ts_fs, f"tauR={tR*1e15:.2f} fs  Ombar/2pi={Ob/2/np.pi/1e12:.2f} THz  T*={HB*Ob/(2*KB):.0f} K  "
              + " ".join(f"T{T}: G={row[f'T{T}']['G']:.3f} id={row[f'T{T}']['identity']:.3f} simp_err={row[f'T{T}']['simple_err_pct']:+.1f}%" for T in (0, 77, 300)))
rows = [v for k, v in out.items() if k != "c"]
out["max_err_simple_pct"] = max(abs(r[k]["simple_err_pct"]) for r in rows for k in r if k.startswith("T") and k != "Tstar_K")
out["max_err_width_only_pct"] = max(abs(r[k]["width_only_err_pct"]) for r in rows for k in r if k.startswith("T") and k != "Tstar_K")
print("c =", C, "max errors (%):", out["max_err_simple_pct"], out["max_err_width_only_pct"])
json.dump(out, open("zp_law.json", "w"), indent=1)
