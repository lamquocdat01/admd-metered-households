"""Tables and figures of the cloud test, from csv files only. python summary.py main | all"""
import sys, os, glob, numpy as np, pandas as pd
H = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); R = H + "/results"; Q = os.path.dirname(H); rd = lambda p: pd.concat([pd.read_csv(f) for f in sorted(glob.glob(f"{R}/{p}"))], ignore_index=True); pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40)
m = rd("main_*_[ab].csv"); c = rd("indep_*.csv"); g = m[m.M == 400].copy(); g["D1"] = g.cover_draw <= .80; g["D2"] = g.cover_ij >= .88; g["main"] = g.D1 & g.D2
S = ["trace", "metric", "k", "n", "cover_draw", "se_draw", "cover_ij", "se_ij", "cover_boot", "var_ratio", "M_eq", "M_eq_theory", "hw_ij_over_draw", "redraw_truth", "redraw_rep"]
g[S + ["D1", "D2", "main"]].to_csv(R + "/T1_main16.csv", index=False); print(g[S + ["D1", "D2", "main"]].round(3).to_string()); h = m[m.M == 50].copy(); h["both"] = (h.cover_draw <= .8) & (h.cover_ij >= .88); h[S[:8] + ["both"]].to_csv(R + "/T2_M50.csv", index=False); print(h[S[:8] + ["both"]].round(3).to_string()); print(c.round(4).to_string())
nT = len(g); need = int(np.ceil(.8 * nT)); b = g[g.cover_boot.notna()]; d = (b.cover_ij - b.cover_boot).abs()
E = [("control passed", int(c.passed.sum()), len(c)), ("D1 settings", int(g.D1.sum()), nT), ("D2 settings", int(g.D2.sum()), nT), ("both settings", int(g.main.sum()), nT), ("threshold", need, nT), ("D1 fails Alibaba n=N", int((~g[(g.trace == "ali") & (g.n == g.N)].D1).sum()), 4), ("D2 fails IBM", int((~g[g.trace == "ibm"].D2).sum()), int((g.trace == "ibm").sum())), ("over sources > 99 %", int((g.cover_ij > .99).sum()), nT), ("jackknife and bootstrap differ > 5 points", int((d > .05).sum()), len(b)), ("redrawn > 20 %", int((g[["redraw_truth", "redraw_rep"]].max(axis=1) > .2).sum()), nT), ("M=50 both", int(h.both.sum()), len(h))]
E = pd.DataFrame(E, columns=["item", "so", "tren"]); E.to_csv(R + "/T3_predictions.csv", index=False); print(E.to_string())
if sys.argv[1] == "main": sys.exit()
# ---- all populations
o = pd.concat([pd.read_csv(f) for f in glob.glob(Q + "/cloud_seen/results/v_cov_*_[ab].csv")]); o = o[(o.M == 400) & o.trace.isin(["azure", "google", "globus"])].rename(columns={"cover_node": "cover_draw", "se_node": "se_draw"}); o["source_file"] = "cloud_seen/results/v_cov"; g["source_file"] = "cloud_blind/results/main"
v = pd.read_csv(Q + "/electricity/results/v2_all.csv"); v = v[v.metric.isin(["a", "c"])]; e = v[(v["var"] == "without_replacement") & (v.M == 1000)].rename(columns={"data": "trace"}).copy(); e["var_ratio"] = 1 + (e.sd_pool_pct / e.sd_draw_pct) ** 2; e["M_eq"] = e.M / e.var_ratio; e["source_file"] = "electricity/results/v2_all"; e["metric"] = e.metric.map({"a": "ADMD", "c": "CF"})
A = pd.concat([o, g, e])[["trace", "metric", "N", "n", "k", "M", "reps", "cover_draw", "se_draw", "cover_ij", "se_ij", "cover_boot", "var_ratio", "M_eq", "source_file"]]; A.to_csv(R + "/all_traces_summary.csv", index=False)
print(A.groupby("trace")[["cover_draw", "cover_ij", "M_eq"]].agg(["min", "median", "max"]).round(3).to_string())
# ---- rule for n and M
r = []
for d0 in (o, g):
    for x in d0[d0.n == d0.N].itertuples(): r.append(dict(trace=x.trace, metric=x.metric, k=x.k, n=x.n, C=x.k ** 2 * x.zeta1, s2=x.sd_node ** 2, h5=np.log(1.05), h10=np.log(1.10)))
w = v[(v["var"] == "with_replacement") & (v.M == 1000)]
for (t, me, k), x in w.groupby(["data", "metric", "k"]): r.append(dict(trace=t, metric={"a": "ADMD", "c": "CF"}[me], k=k, n=300 if k <= 100 else 700, C=float((x.sd_pool_pct ** 2 * x.n).mean()), s2=float((x.sd_draw_pct ** 2 * 1000).mean()), h5=5., h10=10.))
r = pd.DataFrame(r); r["M_star"] = np.ceil(9 * r.n * r.s2 / r.C); r["halfwidth_at_n_pct"] = np.where(r.h5 < 1, 100 * (np.exp(1.96 * np.sqrt(r.C / r.n)) - 1), 1.96 * np.sqrt(r.C / r.n))
for q in (5, 10): r[f"n_can_{q}pct"] = np.maximum(np.ceil(1.96 ** 2 * r.C / r[f"h{q}"] ** 2), r.k)
r.drop(columns=["h5", "h10"]).to_csv(R + "/T4_rule_nM.csv", index=False); print(r.drop(columns=["h5", "h10"]).round(3).to_string())
f = rd("half_*.csv"); f["n_needed_ratio"] = f.zeta1_A / f.zeta1_B; f.to_csv(R + "/T5_half_raw.csv", index=False); f["loi"] = (f.halfwidth_ratio - 1).abs()
F = f.groupby(["trace", "metric", "k", "M"]).agg(forecasts=("loi", "size"), ratio_median=("halfwidth_ratio", "median"), ratio_min=("halfwidth_ratio", "min"), ratio_max=("halfwidth_ratio", "max"), abs_err_median=("loi", "median"), within_20pct=("loi", lambda x: (x <= .2).mean()), n_needed_ratio_min=("n_needed_ratio", "min"), n_needed_ratio_max=("n_needed_ratio", "max")).reset_index(); F.to_csv(R + "/T5_half_summary.csv", index=False); print(F.round(3).to_string())
p = rd("secondary_*_[ab].csv"); p = p[p.M == 400]; p["both"] = (p.cover_draw <= .8) & (p.cover_ij >= .88); p = p[["kind", "trace", "metric", "k", "n", "N", "reps", "cover_draw", "cover_ij", "var_ratio", "M_eq", "M_eq_theory", "redraw_truth", "both"]]; p.to_csv(R + "/T6_secondary.csv", index=False); print(p.round(3).to_string())
# ---- figures
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
NM = dict(azure="Azure 2021", google="Google 2011", globus="Globus 2024", ibm="IBM 2026", ali="Alibaba 2020", goiener2122="GoiEner", lcl1314="Low Carbon London"); CL = dict(zip(NM, ["#4477AA", "#66CCEE", "#228833", "#EE6677", "#AA3377", "#CCBB44", "#555555"])); MK = dict(zip(NM, "osD^vPX")); A["k_over_n"] = A.k / A.n; A.to_csv(R + "/F1_coverage_source.csv", index=False)
fig, ax = plt.subplots(1, 2, figsize=(9, 3.8), sharey=True)
for t in NM:
    x = A[A.trace == t].sort_values("k_over_n")
    for a, col in zip(ax, ("cover_draw", "cover_ij")): a.plot(x.k_over_n, 100 * x[col], MK[t], color=CL[t], ms=5.5, mec="white", mew=.4, label=NM[t])
for a, t in zip(ax, ("Interval over draws", "Interval over sources (jackknife)")): a.set_xscale("log"); a.axhline(95, color="0.4", lw=.8, ls="--"); a.set_title(t, fontsize=10); a.set_xlabel("k / n"); a.set_ylim(0, 102); a.spines[["top", "right"]].set_visible(False)
ax[0].set_ylabel("Coverage of nominal 95 % CI (%)"); fig.legend(*ax[0].get_legend_handles_labels(), loc="lower center", ncol=7, fontsize=7.5, frameon=False); fig.tight_layout(rect=(0, .06, 1, 1)); fig.savefig(R + "/F1_coverage.png", dpi=200)
i = pd.read_csv(Q + "/electricity/results/illustration_papers.csv"); i["halfwidth_draws_pct"] = 1.96 * i.se_draw_pct; i["halfwidth_actual_pct"] = 1.96 * np.hypot(i.sd_pool_pct, i.se_draw_pct); i["ratio_actual_to_draws"] = i.halfwidth_actual_pct / i.halfwidth_draws_pct; i = i.sort_values("halfwidth_actual_pct"); i.to_csv(R + "/F2_illustration_source.csv", index=False); print(i.round(2).to_string())
fig, a = plt.subplots(figsize=(7, 3.6)); y = np.arange(len(i)); a.hlines(y, i.halfwidth_draws_pct, i.halfwidth_actual_pct, color="0.75", lw=2); a.plot(i.halfwidth_draws_pct, y, "o", color="#4477AA", label="Over draws"); a.plot(i.halfwidth_actual_pct, y, "o", color="#EE6677", label="Actual (sources + draws)")
a.set_yticks(y, [f"Study #{q.pos} (n={q.n}, k={q.k}, M={q.M})" for q in i.itertuples()], fontsize=8); a.set_xlabel("95 % half-width, % of mean group peak (GoiEner pool)"); a.set_xlim(0); a.spines[["top", "right"]].set_visible(False); a.legend(frameon=False, fontsize=8, loc="lower right"); fig.tight_layout(); fig.savefig(R + "/F2_illustration.png", dpi=200)
