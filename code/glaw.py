"""General law (collective coordinates, sech soliton):
   R/V = (dw/kappa) * G(tau_s, T),
   G = 3 pi tau_s^5 * int_{-inf}^{inf} dOm Om^4 F(Om,T) / sinh^2(pi Om tau_s / 2),
   F(Om,T) = f_R |Im h(Om)| (n_th + 1/2)   [proportional to the spontaneous Raman spectrum].
Low-frequency limit F -> k_B T tau_R/hbar gives G = (32/5) k_B T tau_R / hbar."""
import numpy as np, json
from silica_models import imh, first_moment, fR_cal
HB, KB = 1.054571817e-34, 1.380649e-23
nu = np.linspace(1e9, 40e12, 8000); Om = 2*np.pi*nu
IMH = {m: fR_cal(m)*imh(m, Om) for m in ("HC", "LA", "BW")}
def G(ts, T, m):
    n = 1/np.expm1(HB*Om/(KB*T)) if T > 0 else 0*Om
    F = IMH[m]*(n + 0.5)
    integ = Om**4*F/np.sinh(np.pi*Om*ts/2)**2
    return 3*np.pi*ts**5*2*np.trapezoid(integ, Om)
if __name__ == "__main__":
    for ts, dk, ex in ((117.7e-15, 13.81, {"HC":10.464,"LA":9.528}), (131e-15, 9.476, {"HC":7.28,"LA":6.598}),
                       (245e-15, 11.244, {"HC":0,"LA":0})):
        for m in ("HC", "LA"):
            print(f"tau_s={ts*1e15:.0f} fs {m}: G300={G(ts,300,m):.3f} -> law R/V={dk*G(ts,300,m):.2f}; "
                  f"G77={G(ts,77,m):.3f} G4={G(ts,4,m):.3f} G0={G(ts,0,m):.3f}")
    tab = {m: {str(T): [G(t*1e-15, T, m) for t in range(50, 501, 10)] for T in (300, 77, 4, 0)} for m in IMH}
    tab["tau_s_fs"] = list(range(50, 501, 10))
    json.dump(tab, open("glaw.json", "w"), indent=1)
