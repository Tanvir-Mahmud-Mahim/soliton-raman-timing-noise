# soliton-raman-timing-noise

Code and data for **"The Raman self-frequency shift predicts thermal timing noise in soliton microcombs"**
(T. M. Mahim, M. M. Rahman, A. S. M. Mohsin, BRAC University; manuscript in preparation).

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24623372.svg)](https://doi.org/10.5281/zenodo.24623372)
Archived on Zenodo: https://doi.org/10.5281/zenodo.24623372 (all versions; v1.0.1: 10.5281/zenodo.24623909, v1.0.0: 10.5281/zenodo.24623373)

A soliton microcomb's pulse train wanders in time. The usual "fundamental" picture is that vacuum noise,
entering through the cavity loss, kicks the soliton (quantum diffusion). The glass adds a second noise:
its thermal and zero-point vibrations kick the soliton through the Raman response. By the
fluctuation-dissipation theorem this noise is fixed by the Raman self-frequency shift that every soliton
already shows. This repository contains all code, data, logs and figures behind the paper.

## Main results

* **Law.** At low offset frequency, Raman noise / vacuum noise in the timing diffusion is
  R = (δω/κ) G, with G = 3π τ_s^5 ∫ dΩ Ω^4 Φ(Ω,T) / sinh^2(π Ω τ_s / 2), Φ = f_R |Im h(Ω)| (n_th(|Ω|) + 1/2).
* **Fluctuation-dissipation relation.** At room temperature G = (32/5)(k_B T/ħ) τ_R(τ_s) to within 1.0%,
  where τ_R is the shock time of the Raman self-frequency shift of the same soliton. So
  R ≈ 6.4 (k_B T/ħ) τ_R (δω/κ): the noise follows from the measured self-frequency shift, with no free parameter.
  (32/5) k_B T/ħ = 0.251 per fs at 300 K.
* **Silica.** Shock times measured in silica disk/wedge resonators: 1.8 fs (Yi 2016), 2.49 fs (Yi 2017), 2.7 fs
  (Yang 2021). Fiber-calibrated response models give 3.2-3.6 fs for 118-250 fs solitons.
* **Measured devices.** For the silica wedge resonators of Bao et al. (Nat. Phys. 17, 462 (2021)), the full model
  (delayed Raman response included, shock time fixed to the measured values) predicts 4.5 to 7.4 times the
  diffusion of the vacuum-only model that was reported to fit the data (5.5 to 8.4 with the fiber calibration).
* **Absolute data.** For the 22 GHz silica comb of Kwon et al. (Nat. Commun. 13, 381 (2022), -141 dBc/Hz at 100 kHz), the
  prediction is -144.7 to -137.9 dBc/Hz for loaded linewidths 3.0 to 1.0 MHz (gamma = 2.7 /W/km assumed): within a few dB of the measurement.
* **Silicon nitride.** Shock times 0.64-0.73 fs give G = 0.16-0.18; for the 19.6 GHz comb of Liu et al. (2020),
  R = 1.1-1.2, i.e. Raman noise roughly doubles the fundamental floor.
* **Tests.** 21.9 GHz device: 5.2 times vacuum-only at 300 K, 2.1 at 77 K. At fixed detuning, lowering κ/2π from 8.4 to
  1.05 MHz raises the diffusion 20.4x (vacuum-only 9.2x).

## Checks

| Check | Result | Script / data |
|---|---|---|
| Collective-coordinate ratio vs exact linear theory | within 5.1% | `cc_check.py`, `data/validation.json` |
| Stochastic nonlinear LLE (Δ = 16, BW, f_R = 0.18) | Raman 1.86, 1.97 vs 1.94; vacuum 0.65, 0.59 vs 0.62 | `mc_raman.py`, `data/mc_raman_*_N128.json` |
| Drag formula vs drift of the full-response soliton | 3.61 vs 3.60 fs (HC), 3.64 vs 3.63 fs (LA) | `ssfs.py`, `taueff.py` |
| FDT relation vs exact G (300 K, 118-250 fs) | within 1.0% | `ssfs.py`, `data/ssfs.json` |
| Law vs exact (no deterministic shift) | within 3% | `glaw.py`, `predictions.py` |
| Grid N = 512 / 1024 / 2048 | ratio unchanged (8.8437) | `extra.py`, `data/extra.json` |
| Vacuum part vs Bao et al. Eq. (1), 1-100 kHz | within 7.1% | `vac_check.py`, `data/vac_check.json` |
| Gain calibration of the Lin-Agrawal model | f_R = 0.244 (their value 0.245) | `silica_models.py` |
| Full delayed response | Goldstone residual < 3.2e-10 | `lle_full.py` |

`data/discarded_unstable_runs/` holds a first set of stochastic runs with time step 1e-3 on a 256-point grid
(k_max^2 dt = 6.5 > π), which suffered the split-step instability; they are not used.

## Layout

| Path | Content |
|---|---|
| `code/lle.py`, `code/lle_full.py` | Soliton solver and Jacobian (shock-term Raman option); full delayed Raman response |
| `code/raman_noise.py` | Raman Langevin noise covariance and Raman/vacuum ratio |
| `code/silica_models.py` | HC, LA, BW response functions; f_R calibration to the measured peak gain |
| `code/glaw.py`, `code/ssfs.py` | Material factor G; self-frequency-shift shock time and the FDT relation |
| `code/cc_check.py`, `code/mc_raman.py` | Independent checks (collective coordinates; stochastic LLE) |
| `code/final_raman.py` | Device, temperature and loss-rate predictions, fiber calibration |
| `code/calib.py`, `code/final_cal.py` | Predictions with the shock time fixed to measured values |
| `code/kwon.py` | Absolute comparison with Kwon et al. (2022) |
| `code/predictions.py`, `code/extra.py`, `code/taueff.py`, `code/scaled.py`, `code/spectrum.py`, `code/dr_check.py`, `code/vac_check.py`, `code/gain_anchor.py` | Law vs exact, band contributions, grid, effective shock time, earlier scaled runs, spectra, shock-term check, vacuum check, gain anchor |
| `code/figs_raman.py` (Fig. 1), `code/figs_v2.py` (Figs. 2-5) | Figures |
| `data/` | Outputs (JSON) and run logs; `map_points.json` is written by the manuscript fill script and read by Fig. 5 |
| `figures/` | Figures (PNG, PDF) |

## Reproduce

Python 3.11+ with NumPy, SciPy and Matplotlib (`pip install -r requirements.txt`). From `code/`:

```
python silica_models.py; python gain_anchor.py; python glaw.py; python ssfs.py
python cc_check.py; python predictions.py; python extra.py; python vac_check.py; python taueff.py
python mc_raman.py 6 11 400 40 128 8 8e-4
python mc_raman.py 16 21 400 40 128 6 4e-4; python mc_raman.py 16 22 400 40 128 6 4e-4
python final_raman.py devices; python final_raman.py temperature; python final_raman.py coupling
python calib.py sim; python calib.py fig2a; python calib.py fig2b; python calib.py fig3d
python final_cal.py temperature; python final_cal.py coupling; python kwon.py 1.0 1.55 2.1 3.0
python figs_raman.py ../figures/ ; python figs_v2.py ../figures/ fig2 fig3 fig4 fig5
```
Single runs take minutes to about an hour on one core. Scripts read and write JSON in the working directory; before
`figs_v2.py`, copy `data/validation.json` and `data/map_points.json` into `code/` (the first collects the check numbers
from the logs, the second is written by the manuscript fill script). `data/validation.json` collects the check numbers
from the logs in `data/logs/`.

## Conventions

Normalized LLE: dA/dt = (−1 − iΔ)A + i∂²A/∂τ² + i[(1 − f_R)|A|² + f_R h∗|A|²]A + S + ζ + iAξ, with t in units of 2/κ.
Vacuum noise uses the symmetrized normalization ⟨ζζ*⟩ = ħω₀κ/2; the Raman noise ξ has symmetric spectrum 2Φ(Ω,T) in those
units (Drummond & Corney, JOSA B 18, 139 (2001)). The shock time includes f_R: τ_R = f_R ∫ t h(t) dt in the low-frequency limit.

## License

Code: Apache-2.0 (`LICENSE`). Data and figures: CC-BY-4.0.

## Citation

See `CITATION.cff`.
