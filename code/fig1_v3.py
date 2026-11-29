"""Figure 1 (Optica version 3): concept diagram.
(a) Device: ring resonator, bus waveguide, the circulating soliton and where the two noises enter.
(b) Mechanism: the same Raman response of the glass gives the steady red shift and the random frequency
    kicks; a frequency kick changes the pulse speed (dispersion) so the arrival time wanders.
(c) Raman noise spectrum of silica (HC model, fiber calibration) at 300, 77 and 0 K with the soliton weight.
Panels (a) and (b) are schematic (shift and kick sizes exaggerated); panel (c) is computed."""
import sys, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch, Wedge, Rectangle
from silica_models import imh, fR_cal
HB, KB = 1.054571817e-34, 1.380649e-23
C1, C2, C3, C4 = "#257de0", "#f47230", "#00b894", "#6a4ce2"
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7.5, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2, "grid.color": GRID, "grid.linewidth": 0.5,
                     "lines.linewidth": 1.4, "legend.frameon": False, "savefig.dpi": 300, "pdf.fonttype": 42, "ps.fonttype": 42})
OUT = sys.argv[1] if len(sys.argv) > 1 else "../optica/figs/"
TS = 131e-15        # soliton width of device A (Table 1), used in panels (b) and (c)

def panel_label(ax, s, x=-0.02, y=1.02):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=8.5, fontweight="bold", va="bottom", ha="left")

fig = plt.figure(figsize=(5.25, 3.78))

# ---------------- (a) device schematic ----------------
a = fig.add_axes([0.0, 0.43, 0.54, 0.55]); a.set_aspect("equal"); a.axis("off")
R, W = 1.0, 0.13
a.add_patch(Wedge((0, 0), R + W/2, 0, 360, width=W, color="#d5dde7", lw=0))      # glass ring
# glass vibrations (Raman noise): small green "atoms" with motion ticks, spread around the ring
rng = np.random.default_rng(3)
for th in np.deg2rad([20, 60, 130, 165, 200, 235, 300, 335]):
    x, y = R*np.cos(th), R*np.sin(th)
    a.add_patch(Circle((x, y), 0.035, color=C3, zorder=3))
    d = 0.075*np.array([np.cos(th + 1.1), np.sin(th + 1.1)])
    a.plot([x - d[0], x + d[0]], [y - d[1], y + d[1]], color=C3, lw=0.8, zorder=3)
# soliton pulse near the top, travelling counterclockwise (bus light moves left to right under the ring)
th = np.linspace(np.pi/2 - 0.28, np.pi/2 + 0.28, 80); amp = 1/np.cosh((th - np.pi/2)/0.08)**2
a.plot((R + 0.0*amp)*np.cos(th), (R + 0.0*amp)*np.sin(th), color=C1, lw=0)
a.fill(np.concatenate([(R)*np.cos(th), (R + 0.32*amp[::-1])*np.cos(th[::-1])]),
       np.concatenate([(R)*np.sin(th), (R + 0.32*amp[::-1])*np.sin(th[::-1])]), color=C1, alpha=0.9, lw=0, zorder=4)
a.add_patch(FancyArrowPatch((-0.36, 1.14), (-0.66, 0.98), connectionstyle="arc3,rad=0.12", arrowstyle="-|>",
                            mutation_scale=8, color=C1, lw=1.0, zorder=4))
a.text(0.0, 1.42, "soliton pulse (circulates)", ha="center", color=C1, fontsize=7)
# bus waveguide
yb = -R - W/2 - 0.08
a.add_patch(Rectangle((-1.75, yb - 0.035), 3.5, 0.07, color="#9aa7b5", lw=0))
a.add_patch(FancyArrowPatch((-1.75, yb - 0.17), (-1.15, yb - 0.17), arrowstyle="-|>", mutation_scale=8, color=INK2, lw=1.0))
a.text(-1.75, yb - 0.27, "pump laser in", ha="left", va="top", color=INK2, fontsize=6.8)
a.add_patch(FancyArrowPatch((1.12, yb - 0.17), (1.72, yb - 0.17), arrowstyle="-|>", mutation_scale=8, color=INK2, lw=1.0))
a.text(1.75, yb - 0.27, "comb out", ha="right", va="top", color=INK2, fontsize=6.8)
for k, h in enumerate([0.05, 0.10, 0.16, 0.20, 0.16, 0.10, 0.05]):        # comb lines sketch at the output
    xx = 1.30 + 0.06*k; a.plot([xx, xx], [yb + 0.08, yb + 0.08 + h], color=C1, lw=1.0)
# vacuum noise: enters wherever light can leave the ring (coupling to the waveguide and internal loss)
def wiggle(x0, y0, x1, y1, n=5, amp=0.035):
    t = np.linspace(0, 1, 120); dx, dy = x1 - x0, y1 - y0; L = np.hypot(dx, dy); nx, ny = -dy/L, dx/L
    s = amp*np.sin(2*np.pi*n*t)*np.minimum(1, (1 - t)*4)
    a.plot(x0 + dx*t + nx*s, y0 + dy*t + ny*s, color=C2, lw=1.0, zorder=5)
    a.add_patch(FancyArrowPatch((x0 + 0.93*dx, y0 + 0.93*dy), (x1, y1), arrowstyle="-|>", mutation_scale=7, color=C2, lw=1.0, zorder=5))
wiggle(-0.38, yb - 0.62, -0.18, -R - 0.02)            # through the coupling region
wiggle(-1.62, 0.55, -1.08, 0.30)                       # through internal loss (scattering, absorption)
wiggle(1.62, 0.55, 1.08, 0.30)
a.text(-0.30, yb - 0.66, "vacuum noise enters through the coupling\nand the internal loss (total loss rate $\\kappa$)",
       ha="center", va="top", color=C2, fontsize=6.8)
a.text(0.0, 0.05, "glass vibrations\n(thermal and\nzero-point)\n= Raman noise", ha="center", va="center", color=C3, fontsize=6.3)
a.set_xlim(-1.8, 1.8); a.set_ylim(-2.15, 1.62)
a.text(-1.8, 1.62, "(a)", fontsize=8.5, fontweight="bold", va="top")

# ---------------- (b) mechanism: spectrum (top) and arrival times (bottom) ----------------
b1 = fig.add_axes([0.62, 0.745, 0.36, 0.17]); b2 = fig.add_axes([0.62, 0.495, 0.36, 0.14])
nu = np.linspace(-6, 6, 600)                                   # THz, relative to the pump
spec = lambda c: 1/np.cosh(np.pi*TS*(nu - c)*1e12*2*np.pi/2)**2   # |A(Omega)|^2 of a sech soliton
shift, kick = -0.9, 0.55                                       # exaggerated for visibility
b1.axvline(0, color=INK2, lw=0.8, ls=":")
b1.text(0.15, 1.17, "pump", color=INK2, fontsize=6.5, va="center")
b1.fill_between(nu, 0, spec(shift), color=C1, alpha=0.25, lw=0)
b1.plot(nu, spec(shift), color=C1, lw=1.3)
b1.plot(nu, spec(shift + kick), color=C3, lw=1.0, ls="--")
b1.plot(nu, spec(shift - kick), color=C3, lw=1.0, ls="--")
b1.annotate("", xy=(shift - 0.15, 1.17), xytext=(0, 1.17), arrowprops=dict(arrowstyle="-|>", color=C4, lw=1.0, mutation_scale=7, shrinkA=0, shrinkB=0))
b1.text(shift - 0.35, 1.17, "steady red shift", color=C4, fontsize=6.5, va="center", ha="right")
b1.annotate("", xy=(shift - kick, 0.55), xytext=(shift + kick, 0.55), arrowprops=dict(arrowstyle="<|-|>", color=C3, lw=1.0, mutation_scale=6))
b1.text(2.0, 0.62, "random\nkicks\n(dashed)", color=C3, fontsize=6.5, va="center")
b1.set_xlim(-6, 6); b1.set_ylim(0, 1.3); b1.set_yticks([])
b1.set_xlabel("optical frequency (THz from pump)", fontsize=6.8, labelpad=1); b1.tick_params(labelsize=6.5, pad=1)
for s_ in ("top", "right", "left"): b1.spines[s_].set_visible(False)
fig.text(0.575, 0.975, "(b)", fontsize=8.5, fontweight="bold", va="top")
fig.text(0.62, 0.975, "one glass response, two effects:", fontsize=6.8, va="top", color=INK)
# arrival times: a kicked colour travels at a different speed, so the pulse drifts; drifts add up (random walk)
rng = np.random.default_rng(7); n = 8; drift = np.concatenate([[0], np.cumsum(rng.normal(0, 0.12, n - 1))])
t = np.linspace(-0.6, n - 0.4, 2000); y = np.zeros_like(t)
for k in range(n):
    y += 1/np.cosh((t - k - drift[k])/0.07)**2
    b2.axvline(k, color=INK2, lw=0.6, ls=":")
b2.plot(t, y, color=C1, lw=1.0)
b2.set_xlim(-0.6, n - 0.4); b2.set_ylim(0, 1.25); b2.set_yticks([]); b2.set_xticks(range(n))
b2.tick_params(labelsize=6.5, pad=1); b2.set_xlabel("round trip (dotted: perfectly regular arrival)", fontsize=6.8, labelpad=1)
for s_ in ("top", "right", "left"): b2.spines[s_].set_visible(False)
b2.text(0.0, 1.06, "arrival time wanders (random walk)", transform=b2.transAxes, fontsize=6.5, color=INK, va="bottom")

# ---------------- (c) Raman noise spectrum of silica ----------------
c = fig.add_axes([0.125, 0.085, 0.76, 0.27])
nuc = np.linspace(0.02e12, 16e12, 800); Om = 2*np.pi*nuc
ih = fR_cal("HC")*imh("HC", Om)
# the shaded weight goes on its own (right, linear) axis drawn underneath; the noise curves on a log axis on top,
# so that the 77 K and 0 K curves, which differ by about 2x where the weight peaks, can be told apart
cw = c.twinx(); c.set_zorder(cw.get_zorder() + 1); c.patch.set_visible(False)
w = Om**4/np.sinh(np.pi*Om*TS/2)**2; w = w/w.max()
hw = cw.fill_between(nuc/1e12, 0, w, color=C1, alpha=0.15, lw=0, label="weight for a 131 fs soliton\n(Eq. (3), right axis)")
cw.set_ylim(0, 1.05); cw.set_yticks([0, 0.5, 1]); cw.tick_params(labelsize=6.5, pad=1, colors=C1); cw.grid(False)
cw.set_ylabel("weight (peak = 1)", color=C1, fontsize=6.8, labelpad=2)
hs = []
for T, col, ls in ((300, C3, "-"), (77, C4, "--"), (0, INK2, ":")):
    nth = 1/np.expm1(HB*Om/(KB*T)) if T > 0 else 0*Om
    hs += c.plot(nuc/1e12, ih*(nth + 0.5), color=col, ls=ls, label=f"Raman noise, {T} K")
c.set_yscale("log"); c.set_xlim(0, 16); c.set_ylim(2e-3, 40); c.grid(True)
c.set_xlabel("vibration frequency of the glass (THz)", labelpad=1); c.set_ylabel("Raman noise $\\Phi$\n(vacuum units)")
c.legend(hs + [hw], [h.get_label() for h in hs + [hw]], loc="upper right", fontsize=6.6, ncol=2, columnspacing=1.0, handlelength=1.8)
c.text(-0.13, 1.04, "(c)", transform=c.transAxes, fontsize=8.5, fontweight="bold", va="bottom")
from figs_v2 import check_overflow
check_overflow(fig, "fig1_concept")
fig.savefig(OUT + "fig1_concept.pdf"); fig.savefig(OUT + "fig1_concept.png")
print("saved")
