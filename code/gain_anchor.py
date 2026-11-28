"""Independent check 3: anchor the Raman response models to measured silica Raman gain.
Power gain coefficient g_R(Om) = 2 (n2 w0/c) f_R |Im h(Om)| (from the NLSE delayed response)."""
import numpy as np
from silica_models import imh, first_moment
n2, lam, c = 2.6e-20, 1.55e-6, 2.998e8
w0 = 2*np.pi*c/lam
nus = np.array([0.5, 1, 2, 3, 4, 6, 8, 10, 13.2, 15])*1e12
for name in ("HC", "LA", "BW"):
    ih = imh(name, 2*np.pi*nus)
    g = 2*n2*w0/c*0.18*ih
    pk = np.argmax(g)
    print(name, "g_R (1e-14 m/W) at", list((nus/1e12).round(1)), ":", (g*1e14).round(2).tolist())
    print("    relative to value at 13.2 THz:", (g/g[8]).round(3).tolist())
