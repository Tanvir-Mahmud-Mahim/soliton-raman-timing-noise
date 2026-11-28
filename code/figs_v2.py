"""Figures 2-5 of the Optica version (Fig. 1 from figs_raman.fig1)."""
import json, numpy as np, matplotlib, sys
matplotlib.use("Agg")
import matplotlib.pyplot as plt
C1, C2, C3, C4 = "#257de0", "#f47230", "#00b894", "#6a4ce2"
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True, "grid.color": GRID,
                     "grid.linewidth": 0.5, "lines.linewidth": 1.5, "legend.frameon": False, "savefig.dpi": 300, "pdf.fonttype": 42, "ps.fonttype": 42})
W2 = 6.9
OUT = sys.argv[1] if len(sys.argv) > 1 else "../figures/"
HB, KB = 1.054571817e-34, 1.380649e-23
PREF = 32/5*KB*300/HB*1e-15            # per fs
def save(fig, name):
    fig.tight_layout(); fig.savefig(OUT + name + ".pdf"); fig.savefig(OUT + name + ".png"); plt.close(fig)
def lab(a, s): a.set_title(s, loc="left", fontsize=8, fontweight="bold")

def fig2():
    d = json.load(open("ssfs.json")); ts = np.array(d["tau_s_fs"])
    fig, ax = plt.subplots(1, 2, figsize=(W2, 2.6))
    a = ax[0]
    a.axhspan(1.8, 2.7, color=C3, alpha=0.18, lw=0, label="measured, silica resonators")
    for y, t in ((1.8, "1.8 fs [Yi 2016]"), (2.49, "2.49 fs [Yi 2017]"), (2.7, "2.7 fs [Yang 2021]")):
        a.axhline(y, color=C3, lw=0.8, ls=":")
    a.plot(ts, d["HC"]["tauR"], color=C1, label="HC (fiber calibration)")
    a.plot(ts, d["LA"]["tauR"], color=C2, label="LA (fiber calibration)")
    a.set_xlabel(r"Soliton width $\tau_s$ (fs)"); a.set_ylabel(r"Shock time $\tau_R$ (fs)"); a.set_ylim(0, 4.6)
    a.legend(fontsize=6.5, loc="lower right"); lab(a, "(a)")
    a = ax[1]
    a.axhspan(PREF*1.8, PREF*2.7, color=C3, alpha=0.18, lw=0, label="from measured shock times")
    for m, c in (("HC", C1), ("LA", C2)):
        a.plot(ts, d[m]["G300"], color=c, label=f"{m}, Eq. (3)")
        a.plot(ts[::3], np.array(d[m]["G300_classical"])[::3], "o", color=c, ms=3, label=f"{m}, Eq. (4)")
    a.set_xlabel(r"Soliton width $\tau_s$ (fs)"); a.set_ylabel(r"$G$ at 300 K"); a.set_ylim(0, 1.15)
    a.legend(fontsize=6.3, loc="lower right", ncol=2); lab(a, "(b)")
    save(fig, "fig2_fdt")

def fig3():
    v = json.load(open("validation.json")); p = json.load(open("predictions.json")); sp = json.load(open("final_cal_temperature.json"))["spectrum"]
    fig, ax = plt.subplots(1, 2, figsize=(W2, 2.6))
    a = ax[0]
    cc = {k: x for k, x in v["check1_collective_coordinate"].items() if isinstance(x, dict)}
    a.plot([x["exact"] for x in cc.values()], [x["cc"] for x in cc.values()], "o", color=C1, ms=4, label="collective coordinates (ratio)")
    mc6 = v["check2_stochastic_nonlinear_LLE"]["D6_N128_L8_dt8e-4"]; mc16 = v["check2_stochastic_nonlinear_LLE"]["D16_N128_L6_dt4e-4"]
    a.plot([mc6["vac_exact"]] + [mc16["vac_exact"]]*2, [mc6["vac_mc"]] + mc16["vac_mc"], "s", color=C2, ms=4, label="stochastic LLE, vacuum")
    a.plot([mc6["raman_exact"]] + [mc16["raman_exact"]]*2, [mc6["raman_mc"]] + mc16["raman_mc"], "^", color=C3, ms=5, label="stochastic LLE, Raman")
    ex = [d[f"{m}_300K"] for d in p.values() for m in ("HC", "LA")]; lw = [d["dw_over_kappa"]*d[f"G_{m}_300K"] for d in p.values() for m in ("HC", "LA")]
    a.plot(ex, lw, "D", color=C4, ms=3.5, label="Eq. (3) (ratio)")
    lim = [0.2, 20]; a.plot(lim, lim, color=INK2, lw=0.8); a.set_xscale("log"); a.set_yscale("log"); a.set_xlim(lim); a.set_ylim(lim)
    a.set_xlabel("exact linear theory"); a.set_ylabel("independent method"); a.legend(fontsize=6.3, loc="upper left"); lab(a, "(a)")
    a = ax[1]; w = np.array(sp["w_over_kappa"])
    a.loglog(w, sp["vac_noRaman"], color=INK2, ls=":", label="vacuum-only model")
    a.loglog(w, sp["vac"], color=C2, label="vacuum (with Raman shift)")
    a.loglog(w, sp["raman300"], color=C3, label="Raman noise, 300 K")
    a.loglog(w, sp["raman0"], color=C4, ls="--", label="Raman noise, 0 K")
    a.set_xlabel(r"Offset frequency $\omega/\kappa$"); a.set_ylabel(r"$\omega^2 S_t$ (vacuum units)"); a.legend(fontsize=6.3, loc="lower left"); lab(a, "(b)")
    save(fig, "fig3_validation")

def fig4():
    fd = json.load(open("final_devices.json")); t = json.load(open("final_cal_temperature.json")); c = json.load(open("final_cal_coupling.json"))
    names = ["sim", "fig2a", "fig2b", "fig3d"]; cal = {n: json.load(open(f"calib_{n}.json")) for n in names}
    fig, ax = plt.subplots(1, 3, figsize=(W2, 2.6))
    a = ax[0]; x = np.arange(4); wd = 0.2
    for j, (lbl, col) in enumerate((("1.8 fs", C3), ("2.49 fs", C1), ("2.7 fs", C4))):
        a.bar(x - 1.5*wd + j*wd, [cal[n]["rows"][j]["300K"]["total_over_vac0"] for n in names], wd, color=col, label=lbl)
    a.bar(x + 1.5*wd, [fd[n]["HC_300K"]["total_over_vac0"] for n in names], wd, color=C2, label="fiber")
    a.axhline(1, color=INK, lw=1, ls="--", label="vacuum-only model")
    a.set_xticks(x); a.set_xticklabels(["sim.\nset", "21.9\n(2a)", "9.4\n(2b)", "9.4\n(3d)"], fontsize=6.5)
    a.set_xlabel("device FSR (GHz) / figure of Ref.", fontsize=7); a.set_ylabel("predicted diffusion / vacuum-only")
    a.set_ylim(0, 12.5); a.legend(fontsize=6, loc="upper left", ncol=2, columnspacing=0.6, handlelength=1.2); lab(a, "(a) 300 K")
    a = ax[1]
    a.plot(t["T"], t["total_over_vac0"], "o-", color=C3, ms=3); a.axhline(1, color=INK, lw=1, ls="--")
    a.set_xlabel("Temperature (K)"); a.set_ylabel("diffusion / vacuum-only"); a.set_ylim(0, None); lab(a, "(b) 21.9 GHz device")
    a = ax[2]; rows = c["rows"]; k = np.array([r["kappa_MHz"] for r in rows])
    v0 = np.array([r["vac0_phys"] for r in rows]); tot = np.array([r["total_phys"] for r in rows]); ref = np.interp(2.1, k, v0)
    a.loglog(k, v0/ref, "s--", color=C2, ms=3, label="vacuum only"); a.loglog(k, tot/ref, "o-", color=C3, ms=3, label="full model")
    a.set_xticks([1, 2, 4, 8]); a.set_xticklabels(["1", "2", "4", "8"]); a.minorticks_off()
    a.set_xlabel(r"Loss rate $\kappa/2\pi$ (MHz)"); a.set_ylabel("diffusion (relative)"); a.legend(fontsize=6.5); lab(a, "(c) fixed detuning")
    save(fig, "fig4_predictions")

def fig5():
    pts = json.load(open("map_points.json"))
    fig, a = plt.subplots(figsize=(4.6, 3.0)); x = np.logspace(-0.3, 1.6, 100)
    a.fill_between(x, PREF*1.8*x, PREF*2.7*x, color=C1, alpha=0.25, lw=0, label="silica resonators (1.8 to 2.7 fs)")
    a.fill_between(x, PREF*0.64*x, PREF*0.73*x, color=C2, alpha=0.35, lw=0, label="silicon nitride (0.64 to 0.73 fs)")
    a.axhline(1, color=INK, lw=0.8, ls="--")
    for p_ in pts:
        a.plot(p_["dk"], p_["R"], p_.get("mk", "o"), color=C1 if p_["mat"] == "silica" else C2, ms=5, mec=INK, mew=0.5)
        off = {"21.9 GHz": (-46, 2), "9.4 GHz (2b)": (6, 2), "9.4 GHz (3d)": (6, -10), "Kwon, 1 MHz": (-36, 8)}.get(p_["name"], (5, -10))
        a.annotate(p_["name"], (p_["dk"], p_["R"]), textcoords="offset points", xytext=off, fontsize=6.3)
    a.set_xscale("log"); a.set_yscale("log"); a.set_xlabel(r"Detuning / linewidth  $\delta\omega/\kappa$")
    a.set_ylabel(r"Raman / vacuum noise  $R$ (300 K)"); a.legend(fontsize=6.5, loc="upper left")
    save(fig, "fig5_map")

if __name__ == "__main__":
    for f in sys.argv[2:]: globals()[f]()
