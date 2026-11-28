"""Raman self-frequency-shift (SSFS) shock time of a sech soliton and its link to the Raman timing noise.
tau_R^SSFS(tau_s) = f_R int Om^3 Im h /sinh^2(pi Om tau_s/2) dOm / int Om^4 /sinh^2(...) dOm
(the shock-term value that gives the same frequency drift as the full response).
Classical limit of the noise factor: G -> (32/5) (k_B T/hbar) tau_R^SSFS(tau_s); the exact G differs by the
weighted quantum factor q = <(x/2)coth(x/2)>, x = hbar Om/k_B T."""
import numpy as np, json
from silica_models import imh, fR_cal
import glaw
HB, KB = 1.054571817e-34, 1.380649e-23
Om = glaw.Om
def tauR_ssfs(ts, m):
    w = Om**4/np.sinh(np.pi*Om*ts/2)**2
    return np.trapezoid(Om**3*glaw.IMH[m]/np.sinh(np.pi*Om*ts/2)**2, Om)/np.trapezoid(w, Om)
def G_classical(ts, T, m):
    return 32/5*KB*T/HB*tauR_ssfs(ts, m)
if __name__ == "__main__":
    out = {"tau_s_fs": list(range(80, 401, 10))}
    for m in ("HC", "LA", "BW"):
        out[m] = dict(tauR=[tauR_ssfs(t*1e-15, m)*1e15 for t in out["tau_s_fs"]],
                      G300=[glaw.G(t*1e-15, 300, m) for t in out["tau_s_fs"]],
                      G300_classical=[G_classical(t*1e-15, 300, m) for t in out["tau_s_fs"]])
    for m in ("HC", "LA"):
        for t in (118, 131, 175, 200, 230, 245, 250):
            print(f"{m} tau_s={t} fs: tau_R^SSFS={tauR_ssfs(t*1e-15,m)*1e15:.2f} fs, G300={glaw.G(t*1e-15,300,m):.3f}, "
                  f"(32/5)kT tauR/hbar={G_classical(t*1e-15,300,m):.3f}, ratio={glaw.G(t*1e-15,300,m)/G_classical(t*1e-15,300,m):.4f}; "
                  f"G77/classical77={glaw.G(t*1e-15,77,m)/G_classical(t*1e-15,77,m):.3f}")
    json.dump(out, open("ssfs.json", "w"), indent=1)
