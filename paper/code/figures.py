"""Figures 1-4 and S1-S2 (one vector PDF each) from result csv files. python figures.py"""
import os, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
H = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); N = os.path.dirname(H); C = N + '/additional/results/'; F = H + '/figures'
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "pdf.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .7})
W = 6.3
def save(f, n): f.savefig(f"{F}/{n}.pdf", bbox_inches="tight", pad_inches=.03); f.savefig(f"{F}/{n}.png", dpi=200, bbox_inches="tight"); plt.close(f)
# 1 design
f, a = plt.subplots(figsize=(W, 2.75)); a.set_xlim(0, 100); a.set_ylim(0, 44); a.axis("off")
def box(x, y, w, h, t, c="#EEF3F8"): a.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.3,rounding_size=1", fc=c, ec="0.35", lw=.8)); a.text(x + w / 2, y + h / 2, t, ha="center", va="center", fontsize=7.6, linespacing=1.35)
def arr(x0, y0, x1, y1, t=None, dx=0, dy=1.6): a.annotate("", (x1, y1), (x0, y0), arrowprops=dict(arrowstyle="-|>", lw=.9, color="0.25", shrinkA=0, shrinkB=0)); t and a.text((x0 + x1) / 2 + dx, (y0 + y1) / 2 + dy, t, ha="center", fontsize=7, color="0.25")
box(1, 16, 17, 12, "Population\n$N$ households")
box(30, 28, 16, 11, "Pool\n$n$ households"); box(54.5, 28, 20, 11, "$M$ groups of $k$\nshared customers"); box(83, 28, 16, 11, "Mean $\\bar{y}$ and\ntwo intervals")
box(43, 3, 23, 11, "Independent groups\nof $k$ households", "#FBF1E3"); box(83, 3, 16, 11, "True value $\\theta$", "#FBF1E3")
arr(18.6, 24.5, 29.4, 33, "sample", -2.5, 1.8); arr(46.6, 33.5, 53.9, 33.5, "redraw"); arr(75.1, 33.5, 82.4, 33.5, "average"); arr(18.6, 19, 42.4, 9, "sample directly", 6.5, 1.2); arr(66.6, 8.5, 82.4, 8.5, "average"); arr(91, 27.4, 91, 14.6); a.text(89.8, 20.6, "covered?", ha="right", fontsize=7, color="0.25")
a.add_patch(FancyBboxPatch((27.5, 25.3), 72, 16.4, boxstyle="round,pad=0.2,rounding_size=1", fc="none", ec="0.5", lw=.7, ls=(0, (4, 3)))); a.text(28.5, 42.6, "repeated for many pools", fontsize=7, color="0.35", va="bottom"); save(f, "Figure_1")
# 2-3 coverage
A = pd.read_csv(N + "/cloud_blind/results/all_traces_summary.csv"); A["r"] = A.k / A.n
def cov(name, S):
    f, ax = plt.subplots(1, 2, figsize=(W, 2.85), sharey=True)
    for t, lab, c, mk, big in S:
        for m, fill in ((("ADMD", "a"), True), (("CF", "b"), False)):
            x = A[(A.trace == t) & A.metric.isin(m)]
            for q, col in zip(ax, ("cover_draw", "cover_ij")): q.plot(x.r, 100 * x[col], mk, ms=5 if big else 4, color=c, mfc=c if fill else "white", mew=1, label=lab if fill and q is ax[0] else None, zorder=3 if big else 2)
    for q, t, h in zip(ax, ("(a) Interval over draws", "(b) Interval over sources"), (80, 88)): q.set_xscale("log"); q.axhline(95, color="0.3", lw=.8, ls="--"); q.axhline(h, color="0.6", lw=.8, ls=":"); q.set_title(t, fontsize=8.5, loc="left"); q.set_xlabel("$k/n$"); q.set_ylim(0, 102)
    ax[0].set_ylabel("Coverage of nominal 95% interval (%)"); f.legend(*ax[0].get_legend_handles_labels(), loc="lower center", ncol=5, frameon=False, fontsize=7.5); f.tight_layout(rect=(0, .07, 1, 1)); save(f, name)
cov("Figure_S1", [("azure", "Azure", "#8A8A8A", "o", False), ("google", "Google", "#8A8A8A", "s", False), ("globus", "Globus", "#8A8A8A", "D", False), ("ibm", "IBM (blind)", "#D55E00", "^", True), ("ali", "Alibaba (blind)", "#0072B2", "v", True)])
A[["trace", "metric", "k", "n", "r", "cover_draw", "cover_ij"]].to_csv(C + "fig_S1_source.csv", index=False)
# 4 half-source forecast
R = pd.read_csv(N + "/cloud_blind/results/T5_half_raw.csv"); R = R[R.M == 400]; f, a = plt.subplots(figsize=(W, 2.5)); L = []; rng = np.random.default_rng(0)
for i, (t, m, k) in enumerate([(t, m, k) for t in ("ali", "ibm") for m in "ab" for k in (8, 32)]):
    x = R[(R.trace == t) & (R.metric == m) & (R.k == k)].halfwidth_ratio; a.plot(i + rng.uniform(-.13, .13, len(x)), x, "o", ms=3.8, color={"ali": "#0072B2", "ibm": "#D55E00"}[t], alpha=.7, mew=0); a.hlines(x.median(), i - .27, i + .27, color="0.1", lw=1.4); L.append(f"{ {'ali':'Alibaba','ibm':'IBM'}[t]}\n{ {'a':'P','b':'S'}[m]}, k={k}")
a.axhspan(.8, 1.2, color="0.92", zorder=0); a.axhline(1, color="0.4", lw=.7); a.set_yscale("log"); a.set_yticks([.25, .5, 1, 2, 4], ["0.25", "0.5", "1", "2", "4"]); a.minorticks_off(); a.set_xticks(range(8), L); a.set_ylabel("Predicted / actual half-width"); save(f, "Figure_S2")
# 2 size of the pool error
T = pd.read_csv(C + "T_coverage.csv"); T = T[(T.M == 1000)]; Q = pd.read_csv(C + "T_rule.csv"); f, ax = plt.subplots(1, 2, figsize=(W, 2.9), sharey=True); x0 = np.geomspace(100, 2300, 60)
for a, d, t in zip(ax, ("goiener2122", "lcl1314"), ("(a) GoiEner", "(b) Low Carbon London")):
    for k, c, mk in ((10, "#0072B2", "o"), (40, "#009E73", "s"), (100, "#E69F00", "^"), (250, "#D55E00", "D")):
        g = T[(T.data == d) & (T.metric == "ADMD") & (T.k == k)]; z = Q[(Q.data == d) & (Q.metric == "ADMD") & (Q.k == k)].iloc[0]; xx = x0[x0 >= 2 * k]; a.plot(xx, 1.96 * z.src_sd_pct_sqrtn / np.sqrt(xx), color=c, lw=.9); a.plot(g.n, np.sqrt(((1.96 * g.sd_meas_pct) ** 2 - g.hw_draw_pct ** 2) / g.fpc + g.hw_draw_pct ** 2), mk, ms=4.5, color=c, label=f"$k$ = {k}"); a.plot(g.n, g.hw_draw_pct, mk, ms=3.5, mfc="white", color="0.55", mew=.8)
    a.set_xscale("log"); a.set_yscale("log"); a.set_xticks([120, 300, 700, 2000], ["120", "300", "700", "2,000"]); a.set_yticks([.5, 1, 2, 5, 10, 20], ["0.5", "1", "2", "5", "10", "20"]); a.minorticks_off(); a.axhline(10, color="0.6", lw=.7, ls=":"); a.set_xlabel("Metered households $n$"); a.set_title(t, fontsize=8.5, loc="left")
ax[0].set_ylabel("95% half-width of mean ADMD (%)"); h, l = ax[0].get_legend_handles_labels(); h.append(plt.Line2D([], [], marker="o", ls="", mfc="white", color="0.55", ms=3.5)); l.append("over draws only"); f.legend(h, l, loc="lower center", ncol=5, frameon=False, fontsize=7.5); f.tight_layout(rect=(0, .07, 1, 1)); save(f, "Figure_2")
# 3 coverage
f, ax = plt.subplots(1, 2, figsize=(W, 2.85))
for d, lab, c, mk, off in (("goiener2122", "GoiEner", "#0072B2", "o", .97), ("lcl1314", "Low Carbon London", "#D55E00", "s", 1.03)):
    for m, fill, o2 in (("ADMD", True, .985), ("CF", False, 1.015)):
        g = T[(T.data == d) & (T.metric == m)]
        for a, q in zip(ax, ("draw", "jackfpc")): a.errorbar(g.k / g.n * off * o2, 100 * g[q], yerr=[100 * (g[q] - g[q + "_lo"]), 100 * (g[q + "_hi"] - g[q])], fmt=mk, ms=4, color=c, mfc=c if fill else "white", mew=.9, elinewidth=.6, label=f"{lab}, {m}")
for a, t in zip(ax, ("(a) Interval over draws", "(b) Interval over customers")): a.set_xscale("log"); a.axhline(95, color="0.3", lw=.8, ls="--"); a.set_xlabel("$k/n$"); a.set_title(t, fontsize=8.5, loc="left")
ax[0].set_ylim(0, 100); ax[1].set_ylim(88, 100); ax[0].set_ylabel("Coverage of nominal 95% interval (%)"); f.legend(*ax[0].get_legend_handles_labels(), loc="lower center", ncol=4, frameon=False, fontsize=7.2); f.tight_layout(rect=(0, .07, 1, 1)); save(f, "Figure_3")
# 5 illustration
I = pd.read_csv(N + "/cloud_blind/results/F2_illustration_source.csv").sort_values("halfwidth_actual_pct"); f, a = plt.subplots(figsize=(W, 2.5)); y = np.arange(len(I)); a.hlines(y, I.halfwidth_draws_pct, I.halfwidth_actual_pct, color="0.75", lw=2); a.plot(I.halfwidth_draws_pct, y, "o", color="#0072B2", label="Over draws only"); a.plot(I.halfwidth_actual_pct, y, "s", color="#D55E00", label="Customers and draws")
a.set_yticks(y, [f"n = {r.n:,}, k = {r.k}, M = {r.M:,}" for j, r in enumerate(I.itertuples())]); a.set_xlim(0); a.set_xlabel("95% half-width of mean ADMD on GoiEner (%)"); a.legend(frameon=False, loc="lower right", fontsize=7.5); save(f, "Figure_4")
