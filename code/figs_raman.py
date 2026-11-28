"""Figures for the Raman-noise manuscript."""
import json, sys, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch
from silica_models import imh, fR_cal
import glaw
HB, KB = 1.054571817e-34, 1.380649e-23
C1, C2, C3, C4 = "#257de0", "#f47230", "#00b894", "#6a4ce2"
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.edgecolor": INK2,
                     "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.5,
                     "lines.linewidth": 1.5, "legend.frameon": False, "savefig.dpi": 300, "pdf.fonttype": 42, "ps.fonttype": 42})
W1, W2 = 3.35, 6.9
OUT = sys.argv[1] if len(sys.argv) > 1 else "../figures/"
def save(fig, name):
    fig.tight_layout(); fig.savefig(OUT + name + ".pdf"); fig.savefig(OUT + name + ".png"); plt.close(fig)

def fig1():
    fig = plt.figure(figsize=(W2, 2.6))
    a = fig.add_axes([0.01, 0.05, 0.36, 0.9]); a.set_aspect("equal"); a.axis("off")
    a.add_patch(Circle((0, 0), 1.0, fill=False, lw=6, color="#cfd8e3"))
    th = np.linspace(-0.35, 0.35, 60)
    a.plot(np.cos(th + np.pi/2)*1.0, np.sin(th + np.pi/2)*1.0, color=C1, lw=6, solid_capstyle="round")
    a.text(0, 1.22, "soliton pulse", ha="center", color=C1)
    a.plot([-1.6, 1.6], [-1.12, -1.12], color=INK2, lw=2); a.text(1.55, -1.32, "bus waveguide", ha="right", color=INK2)
    a.add_patch(FancyArrowPatch((-0.2, -1.55), (-0.2, -1.05), arrowstyle="-|>", mutation_scale=10, color=C2))
    a.text(-0.25, -1.75, "vacuum noise enters\nthrough the loss (rate $\\propto\\kappa$)", ha="center", va="top", color=C2, fontsize=7)
    for (x, y) in ((0.62, 0.62), (0.82, 0.38), (0.38, 0.80)):
        a.add_patch(Circle((x*1.0, y*1.0), 0.05, color=C3))
    a.text(0.0, -0.15, "thermal and zero-point\nvibrations of the glass\n(Raman noise)", ha="center", va="center", color=C3, fontsize=7)
    a.set_xlim(-1.7, 1.7); a.set_ylim(-2.3, 1.45)
    a.text(-1.7, 1.38, "(a)", fontsize=8, fontweight="bold")
    b = fig.add_axes([0.47, 0.17, 0.5, 0.75])
    nu = np.linspace(0.02e12, 16e12, 800); Om = 2*np.pi*nu
    ih = fR_cal("HC")*imh("HC", Om)
    for T, c, ls in ((300, C3, "-"), (77, C4, "--"), (0, INK2, ":")):
        n = 1/np.expm1(HB*Om/(KB*T)) if T > 0 else 0*Om
        b.plot(nu/1e12, ih*(n + 0.5), color=c, ls=ls, label=f"$\\Phi$, {T} K")
    w = Om**4/np.sinh(np.pi*Om*131e-15/2)**2; w = w/w.max()*1.0
    b.fill_between(nu/1e12, 0, w, color=C1, alpha=0.15, lw=0, label="soliton weight (131 fs)")
    b.set_yscale("linear"); b.set_ylim(0, 1.6); b.set_xlim(0, 16)
    b.set_xlabel("Frequency (THz)"); b.set_ylabel(r"Raman noise spectrum $\Phi$ (vacuum units)")
    b.legend(loc="upper right", fontsize=7); b.set_title("(b)", loc="left", fontsize=8, fontweight="bold")
    save(fig, "fig1_concept")

def fig2():
    g = json.load(open("glaw.json")); ts = np.array(g["tau_s_fs"])
    fig, a = plt.subplots(figsize=(W1, 2.5))
    for m, c in (("HC", C1), ("LA", C2), ("BW", INK2)):
        for T, ls in (("300", "-"), ("77", "--"), ("0", ":")):
            if m == "BW" and T != "300": continue
            a.plot(ts, g[m][T], color=c, ls=ls, lw=1.3, label=f"{m}, {T} K")
    a.set_xlabel(r"Soliton width $\tau_s$ (fs)"); a.set_ylabel(r"Raman factor $G$")
    a.set_ylim(0, 1.45); a.legend(fontsize=6.3, ncol=3, loc="upper center", columnspacing=0.8, handlelength=1.6)
    save(fig, "fig2_G")

def fig3():
    v = json.load(open("validation.json")); ex = json.load(open("extra.json")); p = json.load(open("predictions.json"))
    fig, ax = plt.subplots(1, 2, figsize=(W2, 2.6))
    a = ax[0]
    cc = v["check1_collective_coordinate"]
    xe = [cc[k]["exact"] for k in ("D6", "D16", "D30.5", "D30.5_HC")]; yc = [cc[k]["cc"] for k in ("D6", "D16", "D30.5", "D30.5_HC")]
    a.plot(xe, yc, "o", color=C1, ms=4, label="collective coordinates (ratio)")
    mc = v["check2_stochastic_nonlinear_LLE"]
    a.plot([mc["D6_N128_L8_dt8e-4"]["vac_exact"]], [mc["D6_N128_L8_dt8e-4"]["vac_mc"]], "s", color=C2, ms=4, label="stochastic LLE, vacuum")
    a.plot([mc["D16_N128_L6_dt4e-4"]["vac_exact"]]*2, mc["D16_N128_L6_dt4e-4"]["vac_mc"], "s", color=C2, ms=4)
    a.plot([mc["D6_N128_L8_dt8e-4"]["raman_exact"]], [mc["D6_N128_L8_dt8e-4"]["raman_mc"]], "^", color=C3, ms=5, label="stochastic LLE, Raman")
    a.plot([mc["D16_N128_L6_dt4e-4"]["raman_exact"]]*2, mc["D16_N128_L6_dt4e-4"]["raman_mc"], "^", color=C3, ms=5)
    lw_ex, lw_law = [], []
    for k, d in p.items():
        for m in ("HC", "LA"):
            lw_ex.append(d[f"{m}_300K"]); lw_law.append(d["dw_over_kappa"]*d[f"G_{m}_300K"])
    a.plot(lw_ex, lw_law, "D", color=C4, ms=3.5, label=r"law $(\delta\omega/\kappa)G$ (ratio)")
    lim = [0.2, 20]; a.plot(lim, lim, color=INK2, lw=0.8)
    a.set_xscale("log"); a.set_yscale("log"); a.set_xlim(lim); a.set_ylim(lim)
    a.set_xlabel("exact linear theory"); a.set_ylabel("independent method")
    a.legend(fontsize=6.3, loc="upper left"); a.set_title("(a)", loc="left", fontsize=8, fontweight="bold")
    a = ax[1]
    o = json.load(open("spectrum.json")); w = np.array(o["w_over_kappa"])
    a.loglog(w, o["vac_noRaman"], color=INK2, ls=":", label="vacuum-only model")
    a.loglog(w, o["vac"], color=C2, label="vacuum (with Raman shift)")
    a.loglog(w, o["raman300"], color=C3, label="Raman noise, 300 K")
    a.loglog(w, o["raman0"], color=C4, ls="--", label="Raman noise, 0 K")
    a.set_xlabel(r"Offset frequency $\omega/\kappa$"); a.set_ylabel(r"$\omega^2 S_t$ (vacuum units)")
    a.legend(fontsize=6.3, loc="lower left")
    a.set_title("(b)", loc="left", fontsize=8, fontweight="bold")
    save(fig, "fig3_validation")

def fig4():
    p = json.load(open("final_devices.json")); t = json.load(open("final_temperature.json")); c = json.load(open("final_coupling.json"))
    fig, ax = plt.subplots(1, 3, figsize=(W2, 2.5))
    a = ax[0]
    names = ["sim", "fig2a", "fig2b", "fig3d"]; x = np.arange(len(names))
    a.bar(x - 0.18, [p[n]["HC_300K"]["total_over_vac0"] for n in names], 0.36, color=C1, label="HC")
    a.bar(x + 0.18, [p[n]["LA_300K"]["total_over_vac0"] for n in names], 0.36, color=C2, label="LA")
    a.axhline(1, color=INK, lw=1, ls="--", label="vacuum-only model")
    a.set_xticks(x); a.set_xticklabels(["sim.\nset", "21.9\n(2a)", "9.4\n(2b)", "9.4\n(3d)"], fontsize=6.5); a.set_xlabel("device FSR (GHz) / figure of Ref.", fontsize=7)
    a.set_ylabel("predicted diffusion / vacuum-only"); a.set_ylim(0, 12.5); a.legend(fontsize=6.3, loc="upper left", ncol=1, handlelength=1.5)
    a.set_title("(a) 300 K", loc="left", fontsize=8, fontweight="bold")
    a = ax[1]
    a.plot(t["T"], t["total_over_vac0"], "o-", color=C3, ms=3)
    a.axhline(1, color=INK, lw=1, ls="--")
    a.set_xlabel("Temperature (K)"); a.set_ylabel("diffusion / vacuum-only"); a.set_ylim(0, None)
    a.set_title("(b) 21.9 GHz device", loc="left", fontsize=8, fontweight="bold")
    a = ax[2]; rows = c["rows"]; k = np.array([r["kappa_MHz"] for r in rows])
    v0 = np.array([r["vac0_phys"] for r in rows]); tot = np.array([r["total_phys"] for r in rows])
    ref = np.interp(2.1, k, v0)
    a.loglog(k, v0/ref, "s--", color=C2, ms=3, label="vacuum only")
    a.loglog(k, tot/ref, "o-", color=C3, ms=3, label="full model")
    a.set_xlabel(r"Loss rate $\kappa/2\pi$ (MHz)"); a.set_ylabel("diffusion (relative)")
    a.legend(fontsize=6.5); a.set_xticks([1, 2, 4, 8]); a.set_xticklabels(["1", "2", "4", "8"]); a.minorticks_off()
    a.set_title("(c) fixed detuning", loc="left", fontsize=8, fontweight="bold")
    save(fig, "fig4_predictions")

if __name__ == "__main__":
    fig1()   # Figs. 2-5 of the paper: figs_v2.py (fig2-fig4 here are earlier versions)
