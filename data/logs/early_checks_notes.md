> Early working notes (Nov 27, 2026), kept for the record. Numbers here use f_R = 0.18 without gain calibration and without the deterministic Raman shift; the final numbers are in ../final_*.json and ../predictions.json.

# Raman-noise re-derivation and checks (Nov 27, 2026)
1. Noise strength: fluctuation-dissipation theorem for the delayed (Raman) response gives a phase-rate
   noise of strength 2(n_th+1/2) Im R(Om), R = gamma f_R h(Om) hbar w0 per photon flux. Same as
   Drummond & Corney JOSA B 18, 153 (2001) Eq. 6.16. Normalized: 2F(Om) x vacuum strength. Verified by hand.
2. Collective coordinates (cc_check.py): ratio within 0.2-5% of exact linear theory.
3. Stochastic nonlinear LLE (mc_raman.py): D=16: Raman 1.91 (MC, 2 seeds) vs 1.935 exact; vacuum 0.623 vs 0.624.
   D=6: Raman 0.407 vs 0.413; vacuum 0.367 vs 0.352.
4. Gain anchor (gain_anchor.py): HC peak g_R = 5.1e-14 m/W at 1.55 um (n2 = 2.6e-20), consistent with measured silica.
5. General law (glaw.py): R/V = (dw/kappa) G(tau_s,T); G = 3 pi tau_s^5 int dOm Om^4 F/sinh^2(pi Om tau_s/2).
   Within 2% of exact. Silica 300 K: G = 0.6-0.75 for tau_s = 118-245 fs; 77 K: 0.16-0.22; 0 K: 0.05-0.12.
6. Bao devices (predictions.py, HC/LA): R/V = 10.5/9.5 (sim set), 7.3/6.6 (21.9 GHz), 8.3/6.9 (9.4 GHz). Measured ~1x vacuum theory.
7. Prior art: Zhao...Zibar arXiv:2607.01932 (DTU, 2026) models Raman as deterministic, "adds no noise of its own".
