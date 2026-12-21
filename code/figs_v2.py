"""Figures 2-5 of the Optica version (Fig. 1 from figs_raman.fig1)."""
import json, numpy as np, matplotlib, sys
matplotlib.use("Agg")
import matplotlib.pyplot as plt
C1, C2, C3, C4 = "#257de0", "#f47230", "#00b894", "#6a4ce2"
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True, "grid.color": GRID,
                     "grid.linewidth": 0.5, "lines.linewidth": 1.5, "legend.frameon": False, "savefig.dpi": 300, "pdf.fonttype": 42, "ps.fonttype": 42})
W2 = 5.25
OUT = sys.argv[1] if len(sys.argv) > 1 else "../figures/"
HB, KB = 1.054571817e-34, 1.380649e-23
PREF = 32/5*KB*300/HB*1e-15            # per fs
def check_overflow(fig, name):
    """Report any legend that sticks out of its axes and any text that sticks out of the figure."""
    fig.canvas.draw(); r = fig.canvas.get_renderer(); fb = fig.bbox; bad = []
    for ax in fig.axes:
        lg = ax.get_legend(); ab = ax.get_window_extent(r)
        if lg is not None:
            lb = lg.get_window_extent(r)
            if lb.x0 < ab.x0 - 0.5 or lb.x1 > ab.x1 + 0.5 or lb.y0 < ab.y0 - 0.5 or lb.y1 > ab.y1 + 0.5: bad.append(f"legend of {ax.get_title(loc='left')}")
        for t in ax.texts + [ax.xaxis.label, ax.yaxis.label, ax.title, ax._left_title]:
            if t.get_text():
                tb = t.get_window_extent(r)
                if tb.x0 < fb.x0 - 0.5 or tb.x1 > fb.x1 + 0.5 or tb.y0 < fb.y0 - 0.5 or tb.y1 > fb.y1 + 0.5: bad.append(f"text '{t.get_text()[:25]}'")
    print(name, "overflow:", bad if bad else "none")
    clash = check_clash(fig)
    print(name, "clashes:", clash if clash else "none")

def _data_points(ax, r):
    """Display-space points of everything drawn as data: lines (densely sampled, padded by marker size),
    scatter markers and bars. Shaded bands are checked separately (_bands)."""
    import numpy as np
    pts = []
    for ln in ax.lines:
        if not ln.get_visible(): continue
        xy = ln.get_transform().transform(np.asarray(ln.get_xydata(), float))
        xy = xy[np.all(np.isfinite(xy), axis=1)]
        pad = ln.get_markersize()*fig_dpi(ax)/72/2 if ln.get_marker() not in (None, "None", "", " ") else ln.get_linewidth()*fig_dpi(ax)/72/2
        if ln.get_linestyle() not in ("None", "", " ") and len(xy) > 1:
            seg = [np.linspace(xy[i], xy[i+1], 40) for i in range(len(xy) - 1)]; xy = np.vstack(seg)
        pts.append((xy, pad, f"line '{ln.get_label()}'"))
    import matplotlib.patches as mpatches
    for pa in ax.patches:
        if type(pa) is not mpatches.Rectangle: continue      # bars only; schematic shapes are checked by eye
        try:
            bb = pa.get_window_extent(r); xs = np.linspace(bb.x0, bb.x1, 8); ys = np.linspace(bb.y0, bb.y1, 8)
            pts.append((np.array([(x, y) for x in xs for y in ys]), 0.0, f"patch {type(pa).__name__}"))
        except Exception: pass
    return pts
def fig_dpi(ax): return ax.figure.dpi
def _hits(bb, pts, m=2.8):
    import numpy as np
    for xy, pad, who in pts:
        if len(xy) and np.any((xy[:, 0] > bb.x0 - pad - m) & (xy[:, 0] < bb.x1 + pad + m) & (xy[:, 1] > bb.y0 - pad - m) & (xy[:, 1] < bb.y1 + pad + m)):
            return who
    return None
def _bands(ax):
    """Shaded regions (fill_between, axhspan/axvspan, filled polygons) as display-space paths."""
    import matplotlib.collections as mcol, matplotlib.patches as mpatches
    out = []
    for co in ax.collections:
        if not isinstance(co, mcol.PolyCollection) or not co.get_visible(): continue
        tr = co.get_transform()
        for p in co.get_paths(): out.append((tr.transform_path(p), f"band '{co.get_label()}'"))
    for pa in ax.patches:
        if isinstance(pa, (mpatches.Polygon, mpatches.Rectangle)) and pa.get_visible() and pa.get_alpha() is not None and pa.get_alpha() < 1:
            out.append((pa.get_transform().transform_path(pa.get_path()), f"band '{pa.get_label()}'"))
    return out
def _band_hit(bb, bands, m=2.8):
    import numpy as np
    xs = np.linspace(bb.x0 - m, bb.x1 + m, 25); ys = np.linspace(bb.y0 - m, bb.y1 + m, 9)
    g = np.array([(x, y) for x in xs for y in ys])
    for p, who in bands:
        if np.any(p.contains_points(g)): return who
    return None
def check_clash(fig):
    """Legends or in-plot labels that sit on top of plotted data, or labels that overlap each other."""
    fig.canvas.draw(); r = fig.canvas.get_renderer(); out = []
    for ax in fig.axes:
        sib = [o for o in fig.axes if np.allclose(o.get_position().bounds, ax.get_position().bounds)]   # twin axes share the plot area
        pts = [p for o in sib for p in _data_points(o, r)]; bands = [b for o in sib for b in _bands(o)]; boxes = []
        lg = ax.get_legend()
        if lg is not None:
            lb = lg.get_window_extent(r)
            w = _hits(lb, pts) or _band_hit(lb, bands)
            if w: out.append(f"legend of '{ax.get_title(loc='left')}' covers {w}")
            boxes.append(("legend", lb))
        for t in ax.texts:
            if not t.get_text().strip(): continue
            import matplotlib.text as mtext
            tb = mtext.Text.get_window_extent(t, r)      # text box only (an annotation's arrow may touch its target)
            w = _hits(tb, pts) or _band_hit(tb, bands)
            if w: out.append(f"label '{t.get_text()[:28]}' covers {w}")
            for nm, b in boxes:
                if tb.overlaps(b): out.append(f"label '{t.get_text()[:28]}' overlaps {nm}")
            boxes.append((t.get_text()[:15], tb))
    return out
def save(fig, name):
    fig.tight_layout(); check_overflow(fig, name); fig.savefig(OUT + name + ".pdf"); fig.savefig(OUT + name + ".png"); plt.close(fig)
def lab(a, s): a.set_title(s, loc="left", fontsize=8, fontweight="bold")

def fig2():
    d = json.load(open("ssfs.json")); ts = np.array(d["tau_s_fs"])
    fig, ax = plt.subplots(1, 2, figsize=(W2, 2.1))
    a = ax[0]
    a.axhspan(1.8, 2.7, color=C3, alpha=0.18, lw=0, label="measured, silica resonators")
    for y, t in ((1.8, "1.8 fs [Yi 2016]"), (2.49, "2.49 fs [Yi 2017]"), (2.7, "2.7 fs [Yang 2021]")):
        a.axhline(y, color=C3, lw=0.8, ls=":")
    a.plot(ts, d["HC"]["tauR"], color=C1, label="HC (fiber calibration)")
    a.plot(ts, d["LA"]["tauR"], color=C2, label="LA (fiber calibration)")
    a.set_xlabel(r"Soliton width $\tau_s$ (fs)"); a.set_ylabel(r"Shock time $\tau_R$ (fs)"); a.set_ylim(0, 4.6)
    a.legend(fontsize=6.6, loc="lower right", labelspacing=0.25, borderaxespad=0.3); lab(a, "(a)")
    a = ax[1]
    a.axhspan(PREF*1.8, PREF*2.7, color=C3, alpha=0.18, lw=0, label=r"measured $\tau_R$")
    for m, c in (("HC", C1), ("LA", C2)):
        a.plot(ts, d[m]["G300"], color=c, label=f"{m}, exact")
        a.plot(ts[::3], np.array(d[m]["G300_classical"])[::3], "o", color=c, ms=3, label=f"{m}, from $\\tau_R$")
    a.set_xlabel(r"Soliton width $\tau_s$ (fs)"); a.set_ylabel(r"$G$ at 300 K"); a.set_ylim(0, 1.15)
    a.legend(fontsize=6.5, loc="lower left", ncol=2, columnspacing=0.6, handlelength=1.2, handletextpad=0.4); lab(a, "(b)")
    save(fig, "fig2_fdt")

def fig3():
    v = json.load(open("validation.json")); p = json.load(open("predictions.json")); sp = json.load(open("final_cal_temperature.json"))["spectrum"]
    fig, ax = plt.subplots(1, 2, figsize=(W2, 2.1))
    a = ax[0]
    cc = {k: x for k, x in v["check1_collective_coordinate"].items() if isinstance(x, dict)}
    a.plot([x["exact"] for x in cc.values()], [x["cc"] for x in cc.values()], "o", color=C1, ms=4, label="collective coordinates")
    mc6 = v["check2_stochastic_nonlinear_LLE"]["D6_N128_L8_dt8e-4"]; mc16 = v["check2_stochastic_nonlinear_LLE"]["D16_N128_L6_dt4e-4"]
    a.plot([mc6["vac_exact"]] + [mc16["vac_exact"]]*2, [mc6["vac_mc"]] + mc16["vac_mc"], "s", color=C2, ms=4, label="stochastic LLE, vacuum")
    a.plot([mc6["raman_exact"]] + [mc16["raman_exact"]]*2, [mc6["raman_mc"]] + mc16["raman_mc"], "^", color=C3, ms=5, label="stochastic LLE, Raman")
    ex = [d[f"{m}_300K"] for d in p.values() for m in ("HC", "LA")]; lw = [d["dw_over_kappa"]*d[f"G_{m}_300K"] for d in p.values() for m in ("HC", "LA")]
    a.plot(ex, lw, "D", color=C4, ms=3.5, label="Eq. (3), HC and LA")
    lim = [0.2, 20]; a.plot(lim, lim, color=INK2, lw=0.8); a.set_xscale("log"); a.set_yscale("log"); a.set_xlim(lim); a.set_ylim(0.2, 60)
    a.set_xlabel("exact linear theory"); a.set_ylabel("separate calculation"); a.legend(fontsize=6.3, loc="upper left", handletextpad=0.2, borderaxespad=0.3, labelspacing=0.3); lab(a, "(a)")
    a = ax[1]; w = np.array(sp["w_over_kappa"])
    a.loglog(w, sp["vac_noRaman"], color=INK2, ls=":", label="vacuum-only model")
    a.loglog(w, sp["vac"], color=C2, label="vacuum, with Raman shift")
    a.loglog(w, sp["raman300"], color=C3, label="Raman, 300 K")
    a.loglog(w, sp["raman0"], color=C4, ls="--", label="Raman, 0 K")
    a.set_xlabel(r"Offset frequency $\omega/\kappa$"); a.set_ylabel(r"$\omega^2 S_t$ (vacuum units)"); a.set_ylim(1e-8, 20); a.legend(fontsize=6.3, loc="lower left", ncol=1, handlelength=1.6, borderaxespad=0.3, labelspacing=0.25); lab(a, "(b)")
    save(fig, "fig3_validation")

def fig4():
    fd = json.load(open("final_devices.json")); t = json.load(open("final_cal_temperature.json")); c = json.load(open("final_cal_coupling.json"))
    names = ["sim", "fig2a", "fig2b", "fig3d"]; cal = {n: json.load(open(f"calib_{n}.json")) for n in names}
    fig = plt.figure(figsize=(W2, 3.3)); gs = fig.add_gridspec(2, 3, height_ratios=[1, 1])
    ax = [fig.add_subplot(gs[0, :]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1]), fig.add_subplot(gs[1, 2])]
    a = ax[0]; x = np.arange(4); wd = 0.16
    for j, (lbl, col) in enumerate((("shock time 1.8 fs", C3), ("2.49 fs", C1), ("2.7 fs", C4))):
        a.bar(x - 1.5*wd + j*wd, [cal[n]["rows"][j]["300K"]["total_over_vac0"] for n in names], wd, color=col, label=lbl)
    a.bar(x + 1.5*wd, [fd[n]["HC_300K"]["total_over_vac0"] for n in names], wd, color=C2, label="fiber calibration")
    a.axhline(1, color=INK, lw=1, ls="--", label="vacuum-only model")
    a.set_xticks(x); a.set_xticklabels(["S (simulation set)", "A (21.9 GHz)", "B (9.4 GHz)", "C (9.4 GHz)"])
    a.set_xlabel("device (Table 1)"); a.set_ylabel("diffusion / vacuum-only")
    a.set_ylim(0, 11.8); a.legend(fontsize=6.5, loc="upper left", ncol=5, columnspacing=0.6, handlelength=1.0, handletextpad=0.4); lab(a, "(a) 300 K")
    a = ax[1]
    a.plot(t["T"], t["total_over_vac0"], "o-", color=C3, ms=3); a.axhline(1, color=INK, lw=1, ls="--")
    a.set_xlabel("Temperature (K)"); a.set_ylabel("diffusion / vacuum-only"); a.set_ylim(0, None); lab(a, "(b) device A")
    a = ax[2]; rows = c["rows"]; k = np.array([r["kappa_MHz"] for r in rows])
    v0 = np.array([r["vac0_phys"] for r in rows]); tot = np.array([r["total_phys"] for r in rows]); ref = np.interp(2.1, k, v0)
    a.loglog(k, v0/ref, "s--", color=C2, ms=3, label="vacuum only"); a.loglog(k, tot/ref, "o-", color=C3, ms=3, label="with Raman noise")
    a.set_xticks([1, 2, 4, 8]); a.set_xticklabels(["1", "2", "4", "8"]); a.minorticks_off()
    a.set_xlabel(r"Loss rate $\kappa/2\pi$ (MHz)"); a.set_ylabel("diffusion (relative)"); a.set_ylim(0.004, 25); a.legend(fontsize=6.0, loc="lower left", handlelength=1.1, handletextpad=0.3, borderaxespad=0.3); lab(a, "(c) device A")
    # (d) detuning scan for device B (full-model runs, kappa/2pi = 0.8 MHz, 10 kHz offset), each curve divided by
    # its value at the smallest detuning: only how the noise changes with detuning is shown (calibration-free test)
    p = json.load(open("plan_detuning.json")); X = np.array(p["detunings_MHz"])
    import glob as _g
    vac = {}; 
    for f in _g.glob("abs_devB_dw*.json") + ["abs_devB_k0.8.json"]:
        d = json.load(open(f)); vac[d["inputs"]["detuning_MHz"]] = d["rows"][0]["vac_only"]
    v = np.array([vac[x] for x in X])
    tots = {t: v*np.array(p[f"ratio_tau{t}"]) for t in ("1.80", "2.49", "2.70")}
    a = ax[3]
    lo = np.minimum.reduce([tots[t]/tots[t][0] for t in tots]); hi = np.maximum.reduce([tots[t]/tots[t][0] for t in tots])
    a.fill_between(X, lo, hi, color=C3, alpha=0.3, lw=0)
    a.loglog(X, tots["2.49"]/tots["2.49"][0], "o-", color=C3, ms=3, label="with Raman noise")
    a.loglog(X, v/v[0], "s--", color=C2, ms=3, label="vacuum only")
    a.plot([8.9952, 8.9952], [1.4, 30], ":", color=INK2, lw=0.8, label="_published")   # published operating point
    a.set_xticks([2, 4, 8, 16]); a.set_xticklabels(["2", "4", "8", "16"]); a.minorticks_off()
    a.set_ylim(0.1, 30); a.set_xlabel(r"Detuning $\delta\omega/2\pi$ (MHz)"); a.set_ylabel("diffusion (relative)")
    a.legend(fontsize=6.0, loc="lower right", handlelength=1.1, handletextpad=0.3, borderaxespad=0.3); lab(a, "(d) device B")
    save(fig, "fig4_predictions")

def fig5():
    pts = json.load(open("map_points.json"))
    fig, a = plt.subplots(figsize=(4.2, 2.45)); x = np.logspace(-0.3, 1.6, 100)
    a.fill_between(x, PREF*1.8*x, PREF*2.7*x, color=C1, alpha=0.25, lw=0, label="silica resonators (1.8 to 2.7 fs)")
    a.fill_between(x, PREF*0.64*x, PREF*0.73*x, color=C2, alpha=0.35, lw=0, label="silicon nitride (0.64 to 0.73 fs)")
    a.axhline(1, color=INK, lw=0.8, ls="--")
    for p_ in pts:
        col = C1 if p_["mat"] == "silica" else C2
        if "dk2" in p_:      # a range (allowed loaded linewidths): line with end markers
            a.plot([p_["dk"], p_["dk2"]], [p_["R"], p_["R2"]], "-", color=INK2, lw=1.2)
            a.plot([p_["dk"], p_["dk2"]], [p_["R"], p_["R2"]], p_.get("mk", "s"), color="white", ms=4.5, mec=INK, mew=0.8)
            xm, ym = np.sqrt(p_["dk"]*p_["dk2"]), np.sqrt(p_["R"]*p_["R2"])      # middle of the range (log axes)
            a.annotate("22 GHz comb of\nJeong et al., for\nlinewidths allowed\nby its pump power", (xm, ym), xytext=(1.75, 2.0), textcoords="data",
                       fontsize=6.6, ha="right", va="bottom", arrowprops=dict(arrowstyle="-", color=INK2, lw=0.6, shrinkA=1, shrinkB=2))
            continue
        a.plot(p_["dk"], p_["R"], p_.get("mk", "o"), color=col, ms=5, mec=INK, mew=0.5)
        if p_["name"] in ("A", "B", "C"):      # B and C nearly overlap: short leader lines make the labels unambiguous
            off = {"A": (-9, 11), "B": (8, 14), "C": (-3, -17)}[p_["name"]]
            a.annotate(p_["name"], (p_["dk"], p_["R"]), textcoords="offset points", xytext=off, fontsize=7, ha="center", va="center",
                       arrowprops=dict(arrowstyle="-", color=INK2, lw=0.5, shrinkA=1.5, shrinkB=3))
        else:
            a.annotate(p_["name"], (p_["dk"], p_["R"]), textcoords="offset points", xytext=(5, -10), fontsize=7)
    a.set_xscale("log"); a.set_yscale("log"); a.set_xlabel(r"Detuning / linewidth  $\delta\omega/\kappa$")
    a.set_ylabel(r"Raman / vacuum noise  $R$ (300 K)"); a.legend(fontsize=7, loc="upper left")
    save(fig, "fig5_map")

if __name__ == "__main__":
    for f in sys.argv[2:]: globals()[f]()
