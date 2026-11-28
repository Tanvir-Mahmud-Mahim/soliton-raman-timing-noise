"""Timing-noise spectra (omega^2 S, vacuum units, continuum normalization) of the 21.9 GHz device,
full Raman response, HC model calibrated: vacuum part and Raman-noise part at 300 K and 0 K."""
import numpy as np, json, warnings; warnings.filterwarnings("ignore")
from final_raman import raman_ratio, device, DEV
from lle_full import SolitonFR
from silica_models import fR_cal
D, S, st, dw = device(*DEV["fig2a"]); fr = fR_cal("HC")
s = SolitonFR(D, S, st, "HC", fr); s0 = SolitonFR(D, S, st, "HC", 0.0)
w = np.logspace(-2, 2.3, 120)
r300 = raman_ratio(s, st, "HC", fr, 300.0, omegas=tuple(w)); r0 = raman_ratio(s, st, "HC", fr, 0.0, omegas=tuple(w))
v0 = raman_ratio(s0, st, "HC", 0.0, 300.0, omegas=tuple(w))
out = dict(w_over_kappa=(w/2).tolist(), vac=[a for a, b in r300], raman300=[a*b for a, b in r300],
           raman0=[a*b for a, b in r0], vac_noRaman=[a for a, b in v0], dw_over_kappa=dw/DEV["fig2a"][3])
json.dump(out, open("spectrum.json", "w"), indent=1); print("done")
