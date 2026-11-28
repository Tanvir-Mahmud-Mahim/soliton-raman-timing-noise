# soliton-raman-timing-noise

Code and data for **"Thermal Raman noise in the timing of soliton microcombs"**
(T. M. Mahim, M. M. Rahman, A. S. M. Mohsin, BRAC University; manuscript in preparation).

A soliton microcomb's pulse train wanders in time. The usual "fundamental" picture is that vacuum noise,
entering through the cavity loss, kicks the soliton (quantum diffusion). This repository adds the second
noise that the glass itself supplies: thermal and zero-point vibrations act on the light through the
Raman response. The fluctuation-dissipation theorem and the measured Raman gain of silica fix this noise
with no free parameter.

## Main results

* **Simple law.** Without the deterministic Raman self-frequency shift, at low offset frequency, Raman noise / vacuum noise in the timing diffusion is
  R = (δω/κ) G(τ_s, T), with δω the pump-cavity detuning, κ the loss rate and
  G = 3π τ_s^5 ∫ dΩ Ω^4 Φ(Ω,T) / sinh^2(π Ω τ_s / 2), Φ = f_R |Im h(Ω)| (n_th(|Ω|) + 1/2).
* **Silica.** G = 0.81-0.92 at 300 K for 114-245 fs solitons (HC and LA response models, f_R fixed by
  the measured peak gain), 0.26 at 77 K and 0.13 at 0 K (131 fs). About 76% of G comes from 1-3 THz.
* **Measured devices.** For the silica wedge resonators of Bao et al. (Nat. Phys. 17, 462 (2021)), the
  full model (delayed Raman response included) predicts 5.5 to 8.4 times the diffusion of the vacuum-only
  model that was reported to fit the data (4.7 for their simulation parameter set). Scaling the Raman response down to the self-frequency shift
  measured in silica wedges (Yi et al., Opt. Lett. 41, 3419 (2016)) still gives 4.5 to 5.6 times.
* **Tests.** Temperature (21.9 GHz device: 5.5 at 300 K, 2.1 at 77 K), loss rate (diffusion rises 14.6x
  instead of 9.2x when κ/2π goes from 8.4 to 1.05 MHz at fixed detuning), and spectral shape.

## Checks

| Check | Result | Script / data |
|---|---|---|
| Collective-coordinate ratio vs exact linear theory | within 5.1% | `cc_check.py`, `data/validation.json` |
| Stochastic nonlinear LLE (Δ = 16, BW, f_R = 0.18) | Raman 1.86, 1.97 vs 1.94; vacuum 0.65, 0.59 vs 0.62 | `mc_raman.py`, `data/mc_raman_*_N128.json` |
| Law vs exact (no deterministic shift) | within 3% | `glaw.py`, `predictions.py` |
| Grid N = 512 / 1024 / 2048 | ratio unchanged (8.8437) | `extra.py`, `data/extra.json` |
| Vacuum part vs Bao et al. Eq. (1), 1-100 kHz | ratio 0.93 (within 7.1%) | `vac_check.py`, `data/vac_check.json` |
| Gain calibration of Lin-Agrawal model | f_R = 0.244 (their value 0.245) | `silica_models.py` |
| Full delayed response | Goldstone residual < 2e-10 | `lle_full.py`, `data/final_devices.json` |

`data/discarded_unstable_runs/` holds a first set of stochastic runs with time step 1e-3 on a 256-point
grid (k_max^2 dt = 6.5 > π), which suffered the split-step instability; they are not used.

## Layout

| Path | Content |
|---|---|
| `code/lle.py` | LLE soliton solver, Jacobian, centroid timing spectrum (shock-term Raman option) |
| `code/lle_full.py` | Soliton with the full delayed Raman response (no shock approximation) |
| `code/raman_noise.py` | Raman Langevin noise covariance and Raman/vacuum ratio |
| `code/silica_models.py` | HC, LA, BW response functions; f_R calibration to the measured peak gain |
| `code/glaw.py` | Material factor G(τ_s, T) |
| `code/cc_check.py`, `code/mc_raman.py` | Independent checks (collective coordinates; stochastic LLE) |
| `code/final_raman.py` | Device, temperature and loss-rate predictions with the full response |
| `code/predictions.py`, `code/extra.py` | Law vs exact; band contributions; grid convergence |
| `code/spectrum.py`, `code/taueff.py`, `code/scaled.py`, `code/dr_check.py`, `code/vac_check.py` | Spectra, effective shock time, scaled response, shock-term check, vacuum check |
| `code/figs_raman.py` | Figures |
| `data/` | Outputs (JSON) and run logs |
| `figures/` | Figures (PNG, PDF) |

## Reproduce

Python 3.11+ with NumPy, SciPy and Matplotlib (`pip install -r requirements.txt`). From `code/`:

```
python silica_models.py; python gain_anchor.py; python glaw.py
python cc_check.py; python predictions.py; python extra.py; python vac_check.py
python mc_raman.py 6 11 400 40 128 8 8e-4
python mc_raman.py 16 21 400 40 128 6 4e-4; python mc_raman.py 16 22 400 40 128 6 4e-4
python final_raman.py devices; python final_raman.py temperature; python final_raman.py coupling
python spectrum.py; python taueff.py; python scaled.py; python dr_check.py
python figs_raman.py
```
Single runs take minutes to about an hour on one core. `data/validation.json` collects the check numbers
from the logs in `data/logs/`.

## Conventions

Normalized LLE: dA/dt = (−1 − iΔ)A + i∂²A/∂τ² + i[(1 − f_R)|A|² + f_R h∗|A|²]A + S + ζ + iAξ, with t in
units of 2/κ. Vacuum noise uses the symmetrized normalization ⟨ζζ*⟩ = ħω₀κ/2; the Raman noise ξ has
symmetric spectrum 2Φ(Ω,T) in those units (Drummond & Corney, JOSA B 18, 139 (2001)). Silica Raman models:
Hollenbeck & Cantrell (JOSA B 19, 2886 (2002)), Lin & Agrawal (Opt. Lett. 31, 3086 (2006)), Blow & Wood
(IEEE JQE 25, 2665 (1989)); f_R fixed by g_R = 1.2e-13 m/W at 795.5 nm with n2 = 2.6e-20 m²/W.

## License

Code: Apache-2.0 (`LICENSE`). Data and figures: CC-BY-4.0.

## Citation

See `CITATION.cff`.
