"""Shape-independent bound on Eq. (4): G_exact / G_law = weighted mean of (x/2) coth(x/2), x = hbar*Omega/(k_B T),
with the positive weight Omega^4 f_R Im h(Omega) (k_B T/hbar Omega) / sinh^2(pi Omega tau_s/2). Since (x/2)coth(x/2) >= 1,
Eq. (4) never overestimates G. Printed: the factor at 1, 3, 5 THz, and the weighted mean for HC, LA, BW at several widths."""
import numpy as np, json
from silica_models import imh
HB, KB, T = 1.054571817e-34, 1.380649e-23, 300.0
fac = lambda nu: (lambda x: x/2/np.tanh(x/2))(HB*2*np.pi*nu/(KB*T))
out = {"factor_at": {f"{v} THz": fac(v*1e12) for v in (1, 2, 3, 5, 10)}}
nu = np.linspace(1e9, 30e12, 1500); Om = 2*np.pi*nu
for m in ("HC", "LA", "BW"):
    ih = imh(m, Om)
    for ts in (118e-15, 131e-15, 250e-15):
        w = Om**4*ih*(KB*T/(HB*Om))/np.sinh(np.pi*Om*ts/2)**2
        out[f"{m}_{ts*1e15:.0f}fs"] = float(np.sum(w*fac(nu))/np.sum(w))
print(json.dumps(out, indent=1)); json.dump(out, open("shape_bound.json", "w"), indent=1)
