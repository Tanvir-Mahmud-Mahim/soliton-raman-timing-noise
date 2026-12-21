# soliton-raman-timing-noise

Code and data for **"Thermal and zero-point Raman noise in the timing of soliton microcombs"**
(T. M. Mahim, M. M. Rahman, A. S. M. Mohsin, BRAC University; manuscript in preparation).

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24623372.svg)](https://doi.org/10.5281/zenodo.24623372)
Archived on Zenodo: https://doi.org/10.5281/zenodo.24623372 (all versions; v1.0.1: 10.5281/zenodo.24623909, v1.0.0: 10.5281/zenodo.24623373; v1.1.0: 10.5281/zenodo.24625850, adds the absolute comparisons and the mode-crossing test; v1.1.1: figure layout fixes; v1.2.0: full-ring mode-crossing test, comparison window, model check, device A energy; v1.3.0: pump-power check of the Jeong et al. parameters; v1.3.1: figure legends and labels moved off the data, with an automatic check; v1.3.2: Figs. 4 and 5 resized for the 10-page layout; v1.3.3: the label check also counts shaded bands and twin axes and requires a small gap, Fig. 5 labels moved off the bands, Fig. 1(c) noise on a log axis so the 77 K and 0 K curves can be told apart; v1.4.0: full-model run for the silicon nitride comb, wording fixes; v1.5.0: fiber-limit check against Corney and Drummond, shape-independent bound on Eq. (4), Figs. 2 and 4 resized; v1.6.0: device B linewidth and detuning scans, calibration-free detuning test with labplan, vacuum part checked with sqzcomb, Fig. 4(d); v1.7.0: full model checked with sqzcomb 0.20.0; mode-crossing offsets are counted toward the red, +1 THz meaning 1 THz below the pump; v1.7.1: Fig. 1(a) label and size, wording fixes; v1.7.2: README and metadata wording matched to the paper; v1.7.3 (10.5281/zenodo.24643496): drift shock time solved exactly instead of read off a straight line (3.58 fs, HC), Bao et al. Eq. (1) check with the pulse width from the half-maximum width (within 3.5%); v1.7.4 (10.5281/zenodo.24643534): sqzcomb 0.20.0 cited by its Zenodo DOI, and the Zenodo record links the sqzcomb and labplan versions used; v1.7.5 (10.5281/zenodo.24644903): Fig. 3(a) axis reads "separate calculation", plain wording in the checks table; v1.7.6 (10.5281/zenodo.24647398): README states the device B comparison window in two parts and the precision of the published diffusion values; v1.7.7 (10.5281/zenodo.24648516): device B factors also given against Eq. (1) of Bao et al. as stated, and a check that their Allan-deviation model line is reproduced; v1.7.8 (10.5281/zenodo.24648973): device C cited as Figs. 3d,e of Bao et al., the panels its parameters belong to; v1.7.9 (10.5281/zenodo.24657533): silicon nitride shock time checked against a measured self-frequency shift, giving a range of 1.8 to 2.2 times; v1.7.10 (10.5281/zenodo.24657834): version DOIs listed for v1.7.3 to v1.7.9; v1.7.11 (10.5281/zenodo.24713214): Boson-peak share of the drag and the noise (`boson_share.py`), width dependence of the shock time, wording matched to the paper; v1.7.12 (10.5281/zenodo.24714604): figure labels reworded without colons (Figs. 1, 3 and 5); v1.7.13 (10.5281/zenodo.24714641): the Zenodo record links to the matching GitHub tag, which earlier records left at v1.7.10; v1.7.14 (10.5281/zenodo.24793201): Raman noise implied by the Raman response of the simulations of Bao et al. (`bao_sim_raman.py`); v1.7.15 (10.5281/zenodo.24815162): README matched to the 8-page paper, where the checks figure and the map moved to the supplement as Figs. S1 and S2; v1.7.16 (10.5281/zenodo.25486974): title matched to the revised paper, relation to the fiber work of Kärtner et al. and Corney et al. stated, Fig. 2(b) and Fig. 3 legends in plain words ("exact", "from τ_R", "with Raman noise"); v1.7.17: zero-point part of the Raman noise from the shock time and the pulse width (`zp_law.py`), Fig. S1 legend in plain words)

A soliton microcomb's pulse train wanders in time. The usual "fundamental" picture is that vacuum noise,
entering through the cavity loss, kicks the soliton (quantum diffusion). The glass should add a second noise:
its thermal and zero-point vibrations kick the soliton through the Raman response. By the
fluctuation-dissipation theorem this noise is fixed by the Raman self-frequency shift that every soliton
already shows. This repository contains all code, data, logs and figures behind the paper.

How this relates to earlier work. In optical fibers, Raman noise with thermal and zero-point parts was modeled by
Kärtner et al. (J. Opt. Soc. Am. B 11, 1267 (1994)), who showed that it limits soliton squeezing with a strength set by
k_B T/ħ times the Raman response time, and Corney, Drummond and co-workers (Opt. Commun. 140, 211 (1997);
J. Opt. Soc. Am. B 18, 153 (2001)) showed that it adds timing jitter to fiber solitons. The paper carries this physics
over to driven, damped solitons in microresonators, where the reference is the vacuum noise of the cavity loss and the
Raman-to-vacuum ratio grows with the detuning in linewidths, δω/κ.

## Main results

* **Law.** At low offset frequency, Raman noise / vacuum noise in the timing diffusion is
  R = (δω/κ) G, with G = 3π τ_s^5 ∫ dΩ Ω^4 Φ(Ω,T) / sinh^2(π Ω τ_s / 2), Φ = f_R |Im h(Ω)| (n_th(|Ω|) + 1/2).
* **Fluctuation-dissipation relation.** At room temperature G = (32/5)(k_B T/ħ) τ_R(τ_s) to within 1.0%,
  where τ_R is the shock time of the Raman self-frequency shift of the same soliton. So
  R ≈ 6.4 (k_B T/ħ) τ_R (δω/κ): the noise follows from the measured self-frequency shift, with no free parameter.
  (32/5) k_B T/ħ = 0.251 per fs at 300 K.
* **Zero-point part.** With the same weight, G = (32/5) τ_R ⟨Ω (n_th + 1/2)⟩ exactly, so at 0 K G0 = (16/5) τ_R Ω̄,
  with Ω̄ the mean frequency of the vibrations that cause the shift. When the response grows in proportion to Ω across the
  soliton band, Ω̄ = 1.525/τ_s and G0 = 4.88 τ_R/τ_s (within 8% for the HC and LA models, 118-245 fs). The interpolation
  G ≈ (32/5) τ_R sqrt((k_B T/ħ)^2 + (Ω̄/2)^2) is within 5.3% from 0 to 300 K with Ω̄ from the weight and within 8.2% with
  Ω̄ = 1.525/τ_s (`zp_law.py`, `data/zp_law.json`). Cooling below ħΩ̄/2k_B (about 44 K for a 131 fs soliton) lowers G at most
  about 1.4 times more.
* **Silica.** Shock times from silica disk/wedge resonators: 1.8 fs (Yi 2016) and 2.49 fs (Yi 2017), inferred from the
  measured shift, and 2.7 fs (Yang 2021), used in a model fitted to measured spectra. Fiber-calibrated response models give 3.2-3.6 fs for 118-250 fs solitons; the shock time depends on the width (Hu et al. 2024; Nie et al. 2025) but changes by at most 12% over that range (4% HC, 12% LA).
* **Measured devices.** For the silica wedge resonators of Bao et al. (Nat. Phys. 17, 462 (2021)), the full model
  (delayed Raman response included, shock time fixed to the measured values) predicts 4.5 to 7.4 times the
  diffusion of the vacuum-only model that was reported to fit the data (5.5 to 8.4 with the fiber calibration).
* **Absolute data.** Jeong et al. (Optica 7, 1108 (2020)) state the linewidth (1.2e7 rad/s), detuning (4.4e7 rad/s) and Kerr shift
  per photon (1.6e-3 rad/s, which fixes gamma = 2.75 /W/km) of a 22 GHz silica wedge comb and measured 7.3e-40 s^2/Hz at 1 MHz.
  Their supplement (Fig. S2) attributes the jitter to intensity-noise coupling and puts the resolution limit just above 1 MHz, so this
  is an upper limit on the comb's own noise. The stated linewidth is within 5% of the intrinsic linewidth from the stated Q (1.82 MHz).
  With 40 mW in the fiber, a soliton at the stated detuning exists only for loaded linewidths of 2.6 to 6.4 MHz (soliton existence
  condition of Herr et al. 2014; `jeong_power.py`); the 16 MHz detuning implied by the spectral width would need at least 75 mW.
  Over the stated linewidth and this range the full model gives 0.65 to 3.8 times the measured upper limit and the vacuum-only model
  0.45 to 1.08 times (`absolute.py`, `data/abs_jeong_*.json`), so this measurement cannot separate the models.
  For Kwon et al. (Nat. Commun. 13, 381 (2022), -141 dBc/Hz at 100 kHz) the stated detuning (16 MHz) does not match the stated
  dispersion and 350 fs width (2.8 or 8.8 MHz) and no loaded linewidth is given (also not in their Supplementary Information);
  across these readings the vacuum-only model gives -153.6 to -145.8 dBc/Hz and the full model -150.8 to -137.9 dBc/Hz, and the
  authors place their noise within 10 dB of their projected quantum (vacuum-only) noise, so that measurement cannot separate the models.
  The strongest comparison is device B of Bao et al.
* **Mode crossings.** On a grid spanning the full ring (every grid mode is one physical comb mode; `mc_ring.py`), shifting
  the resonance of one mode by three linewidths changes the Raman-to-vacuum ratio by at most 0.3%; a shift of ten linewidths
  lowers the vacuum part by 46% and the ratio by 5% (`data/mc_ring_N2048.json`). Without a crossing the full-ring grid gives
  the same ratio as the shorter grid used elsewhere (5.1919). An earlier test on the shorter grid (`mc_test.py`) agrees.
* **Comparison window and model choice.** Over 10 to 100 kHz the predicted total for device B is 5.7 to 7.4 times our
  vacuum-only model, or 5.4 to 7.0 times Eq. (1) of Bao et al. with their stated parameters, the curve their data follow
  (2.3 to 2.7 times in Allan deviation); our vacuum-only spectrum is 5 to 7% below that curve (`offsets.py`,
  `reconcile_B.py`). Bao et al. report that the device B Allan deviation follows the vacuum-only model at short times and that
  the diffusion coefficient, extrapolated to zero added noise, is close to that model (their Fig. 1f); added noise raising the
  Allan deviation 1.6 and 2.2 times was resolved, so the prediction lies above both. Scaling the Lin-Agrawal response instead of
  Hollenbeck-Cantrell to the same shock times changes the device-B result by at most 0.34% (`calib_la.py`).
* **Device A energy.** The stated energy of device A is about half of what its stated width implies with gamma = 2.7 /W/km.
  If the energy is the value in error, the prediction exceeds the data by 2.5 to 2.9 times (4.5 to 5.3 if the energy is right).
  Device C (Figs. 3d,e of Bao et al.) has bound co-propagating solitons and is not a diffusion test.
* **Silicon nitride.** Shock times 0.64-0.73 fs give G = 0.16-0.18; for the 19.6 GHz comb of Liu et al. (2020),
  R = 1.1-1.2 from the law and a total of 2.1-2.2 times the vacuum-only diffusion from the full model. The self-frequency
  shift of about 4.9 nm that Liu et al. report for another sample of the same platform implies a lower shock time, about
  0.45 fs at this pulse width, and a total of 1.8 times (`sin_shift_check.py`, `data/abs_sin_liu_shift.json`); that estimate
  neglects recoil from dispersive waves and mode crossings. So Raman noise would raise the floor 1.8 to 2.2 times.
* **What would reconcile device B.** In the full model the device B data (Eq. (1) of Bao et al. with the stated parameters)
  would be matched if the loaded linewidth were 2.1-2.5 MHz instead of the stated 0.8 MHz, or the pulse energy 5.4-7.0 times
  the stated 100 pJ (which equals the soliton energy for gamma = 2.7 /W/km), or the measurement's time scale off by 2.3-2.7;
  against our own vacuum-only model the factors are 2.2-2.6 MHz, 5.7-7.4 and 2.4-2.7 (`reconcile_B.py`).
* **A test without calibration.** For device B the vacuum-only noise grows about as detuning^0.56 from 2.25 to 18 MHz and the
  full model as detuning^1.02-1.13. Fitting each model with a free overall scale to five simulated readings from 2.25 to 9 MHz,
  with a 10% error each, rejects the wrong model (p < 0.01) in every simulated data set; with 20%, in about two thirds
  (`plan_detuning.py`, labplan). The published diffusion values of Bao et al. scatter by roughly 20 to 40% (standard deviation
  over more than five measurements, read from the inset of their Fig. 1f), so an average of six measurements per detuning has
  an error of about 8 to 16%. These numbers are planning estimates, not data.
* **Cross-checks.** For long pulses the law reduces to the fiber result of Corney and Drummond (`cd_check.py`); a separate
  implementation (sqzcomb 0.20.0, written by one of the authors, sharing no code with this repository) reproduces the
  full-model ratios within 0.03% (`sqz20_crosscheck.py`).
* **Tests.** 21.9 GHz device: 5.2 times vacuum-only at 300 K, 2.1 at 77 K. At fixed detuning, lowering κ/2π from 8.4 to
  1.05 MHz raises the diffusion 20.4x (vacuum-only 9.2x).

## Checks

| Check | Result | Script / data |
|---|---|---|
| Collective-coordinate ratio vs exact linear theory | within 5.1% | `cc_check.py`, `data/validation.json` |
| Stochastic nonlinear LLE (Δ = 16, BW, f_R = 0.18) | Raman 1.86, 1.97 vs 1.94; vacuum 0.65, 0.59 vs 0.62 | `mc_raman.py`, `data/mc_raman_*_N128.json` |
| Drag formula vs drift of the full-response soliton | 3.61 vs 3.58 fs (HC), 3.64 vs 3.61 fs (LA) | `ssfs.py`, `taueff.py` |
| FDT relation vs exact G (300 K, 118-250 fs) | within 1.0% | `ssfs.py`, `data/ssfs.json` |
| Law vs exact (no deterministic shift) | within 3% | `glaw.py`, `predictions.py` |
| Grid N = 512 / 1024 / 2048 | ratio unchanged (8.8437) | `extra.py`, `data/extra.json` |
| Vacuum part vs Bao et al. Eq. (1), 1-100 kHz (width = FWHM/1.763) | within 3.5% | `vac_check.py`, `data/vac_check.json` |
| Bao et al. Eq. (S1) with their Eq. (1), device B | Allan deviation 0.20 fs at 1 us, 0.66 fs at 10 us, as on the vacuum-only line of their Fig. 1f | `bao_allan_check.py`, `data/bao_allan_check.json` |
| Boson-peak share (Lin-Agrawal low-frequency term), 118-245 fs | 51-56% of the shock time and of G at 300 K | `boson_share.py`, `data/boson_share.json` |
| Raman response of the simulations of Bao et al. (Lorentzian gain at 14 THz, 5 THz wide, f_R = 0.15) with its noise included | shock time 0.62 fs; total 3.1 times the vacuum-only diffusion for their simulation parameters (3.8 for f_R = 0.22) | `bao_sim_raman.py`, `data/bao_sim_raman.json` |
| Gain calibration of the Lin-Agrawal model | f_R = 0.244 (their value 0.245) | `silica_models.py` |
| Full delayed response | residual for a rigid shift of the pulse < 3.2e-10 | `lle_full.py` |

`data/discarded_unstable_runs/` holds a first set of stochastic runs with time step 1e-3 on a 256-point grid
(k_max^2 dt = 6.5 > π), which suffered the split-step instability; they are not used.

## Layout

| Path | Content |
|---|---|
| `code/lle.py`, `code/lle_full.py` | Soliton solver and Jacobian (shock-term Raman option); full delayed Raman response |
| `code/raman_noise.py` | Raman Langevin noise covariance and Raman/vacuum ratio |
| `code/silica_models.py` | HC, LA, BW response functions; f_R calibration to the measured peak gain |
| `code/glaw.py`, `code/ssfs.py` | Material factor G; self-frequency-shift shock time and the FDT relation |
| `code/zp_law.py` | Zero-point part of G from the shock time and the pulse width, and the all-temperature interpolation (`data/zp_law.json`) |
| `code/cc_check.py`, `code/mc_raman.py` | Separate checks (collective coordinates; stochastic LLE) |
| `code/final_raman.py` | Device, temperature and loss-rate predictions, fiber calibration |
| `code/calib.py`, `code/final_cal.py` | Predictions with the shock time fixed to measured values |
| `code/kwon.py` | Absolute comparison with Kwon et al. (2022), stated 16 MHz detuning |
| `code/reconcile_B.py` | What would make the full model match the device B data, Eq. (1) of Bao et al. with the stated parameters: loaded linewidth 2.1 to 2.5 MHz instead of 0.8 MHz, pulse energy 5.4 to 7.0 times the stated 100 pJ, or time scale off by 2.3 to 2.7 (2.2 to 2.6 MHz, 5.7 to 7.4 and 2.4 to 2.7 against our own vacuum-only model, which is 5 to 7% below that curve); also the energy (105 pJ) and width (241.5 fs) of our device B soliton (`data/reconcile_B.json`, from `data/abs_devB_k*.json`) |
| `code/bao_allan_check.py` | Allan deviation of the vacuum-only model of Bao et al. for device B from their Eq. (S1) and Eq. (1): 0.20 fs at 1 us and 0.66 fs at 10 us, as on the line of their Fig. 1f (`data/bao_allan_check.json`) |
| `code/sin_shift_check.py` | Silicon nitride shock time implied by the 4.9 nm self-frequency shift of sample B of Liu et al. (about 0.45 fs at the 131.6 fs width of their sample A; 0.64 and 0.73 fs would predict 7.0 and 8.0 nm); full model at 0.45 fs in `data/abs_sin_liu_shift.json` (1.77 times vacuum-only) |
| `code/plan_detuning.py` | Detuning-scan test for device B with no absolute calibration: full-model runs from 2.25 to 18 MHz (`data/abs_devB_dw*.json`), fits with a free scale and chi-squared p-values using labplan (https://github.com/TaN-MM-Org/labplan, doi:10.5281/zenodo.22826765); `data/plan_detuning.json` |
| `code/sqz_crosscheck.py` | Vacuum diffusion recomputed with the soliton solver and noise matrix of sqzcomb 0.20.0 (https://github.com/TaN-MM-Org/sqzcomb, archived at https://doi.org/10.5281/zenodo.24641839): agrees with the exact theory to 0.06 percent (`data/sqz_crosscheck.json`) |
| `code/sqz20_crosscheck.py` | Full model recomputed with sqzcomb 0.20.0 (commit 5e6f8c0, https://doi.org/10.5281/zenodo.24641839), a separate implementation that imports none of this code: devices A and B, device B at 2.4 MHz and the ends of the detuning scan agree within 0.03 percent; absolute vacuum-only spectra within 0.1 percent (`data/sqz20_crosscheck.json`) |
| `code/cd_check.py` | Long-pulse limit: reproduces the fiber Raman-jitter result of Corney and Drummond (J. Opt. Soc. Am. B 18, 153 (2001)) and their printed F(0) = 4.6e-2 (`data/cd_check.json`) |
| `code/boson_share.py` | Splits the drag (shock time) and the noise factor G of the Lin-Agrawal response into its single-oscillator part and its low-frequency Boson-peak term (f_b = 0.21, tau_b = 96 fs): the Boson-peak term gives 51 to 56 percent of both for 118 to 245 fs solitons (`data/boson_share.json`) |
| `code/bao_sim_raman.py` | Applies the fluctuation-dissipation theorem to the Raman response used in the simulations of Bao et al. (Nat. Phys. 17, 462 (2021), Methods: Lorentzian gain at 14 THz, 3 dB width 5 THz, f_R = 0.15; 0.22 in the preprint), which contain only vacuum noise: shock time 0.62 fs at 118 fs, total 3.1 times the vacuum-only diffusion (`data/bao_sim_raman.json`) |
| `code/shape_bound.py` | Eq. (4) can only underestimate G, whatever the response shape; (x/2)coth(x/2) at 1, 3, 5 THz and its weighted mean for HC, LA, BW (`data/shape_bound.json`) |
| `code/absolute.py` | Absolute timing spectrum for stated device parameters (Jeong et al. 2020; Kwon et al. 2022 at 2.84 and 8.8 MHz); full model for the silicon nitride comb of Liu et al. 2020 (`data/abs_sin_liu.json`: 2.09 to 2.24 times the vacuum-only diffusion for shock times 0.64 to 0.73 fs, against 2.08 to 2.23 from the simple law) |
| `code/lle_mc.py`, `code/lle_full_mc.py`, `code/mc_test.py`, `code/mc_edge.py`, `code/mc_ring.py` | Avoided-mode-crossing tests (one comb mode shifted; `mc_ring.py` on the full ring) |
| `code/offsets.py`, `code/calib_la.py` | Prediction versus offset frequency; check with the Lin-Agrawal response |
| `code/jeong_power.py` | Which loaded linewidths and detunings can hold a soliton in the resonator of Jeong et al. |
| `code/predictions.py`, `code/extra.py`, `code/taueff.py`, `code/scaled.py`, `code/spectrum.py`, `code/dr_check.py`, `code/vac_check.py`, `code/gain_anchor.py` | Law vs exact, band contributions, grid, effective shock time, earlier scaled runs, spectra, shock-term check, vacuum check, gain anchor |
| `code/fig1_v3.py` (Fig. 1), `code/figs_v2.py` (files fig2 to fig5) | Figures. In the paper, `fig2_fdt` and `fig4_predictions` are Figs. 2 and 3; in the supplement, `fig3_validation` and `fig5_map` are Figs. S1 and S2 (`figs_raman.py` holds the earlier Fig. 1) |
| `data/` | Outputs (JSON) and run logs; `map_points.json` is written by the manuscript fill script and read by `fig5_map` (Fig. S2 of the supplement) |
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
python absolute.py jeong_stated 21.96 3 16.5 7.0 1.91 2.75 30,100,300,1000
python absolute.py jeong_width 21.96 3 16.5 16.0 1.91 2.75 30,100,300,1000
python absolute.py jeong_stated_crit 21.96 3 16.5 7.0 3.65 2.75 30,100,300,1000
python absolute.py jeong_width_crit 21.96 3 16.5 16.0 3.65 2.75 30,100,300,1000
python absolute.py kwon_dw2.84_k1.0 22 3 13.3 2.84 1.0 2.7 100 2.49   (also 2.84/2.1, 8.8/1.0, 8.8/2.1)
python mc_test.py 512 main; python mc_test.py 512 strong; python mc_edge.py
python mc_ring.py 2048 none 1.0:-6 1.0:6 1.0:-20 -1.5:-6 2.5:-6   (full-ring grid; ~20 min per case)
# offsets in THz are counted toward the red: +1.0 is 1 THz below the pump, -1.5 is 1.5 THz above it
python offsets.py fig2a fig2b; python calib_la.py fig2b LA
python jeong_power.py; python absolute.py jeong_k2.6 21.96 3 16.5 7.0 2.6 2.75 100,300,1000   (also 4.5 and 6.3 MHz;
  PUMP_F2=3.799 python absolute.py jeong_k3.65_phys 21.96 3 16.5 7.0 3.65 2.75 100,300,1000 uses the physical pump)
python absolute.py sin_liu 19.6 2.32 63.3 120.5 18 1000 1,10,100 0.64,0.685,0.73   (silicon nitride; the ratio does not depend on gamma or ring length)
python cd_check.py; python shape_bound.py; python boson_share.py; python bao_sim_raman.py
for k in 0.8 1.6 2.4 3.2; do python absolute.py devB_k$k 9.3458 7.0028 3.7236 8.9952 $k 2.7 10,30,100 1.8,2.49,2.7; done; python reconcile_B.py
for d in 2.2488 3.1803 4.4976 6.3606 12.721 17.990; do python absolute.py devB_dw$d 9.3458 7.0028 3.7236 $d 0.8 2.7 10,30,100 1.8,2.49,2.7; done
pip install labplan==0.7.0; pip install git+https://github.com/TaN-MM-Org/sqzcomb@5e6f8c0; python plan_detuning.py; python sqz_crosscheck.py; python sqz20_crosscheck.py
python fig1_v3.py ../figures/ ; python figs_v2.py ../figures/ fig2 fig3 fig4 fig5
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
