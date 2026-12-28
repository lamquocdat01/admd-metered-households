"""Summaries for plans/RULE_additional_analyses.md. python summary.py  -> results/T_*.csv"""
import os, glob, numpy as np, pandas as pd
from scipy import stats
H = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); N0 = os.path.dirname(H); R = H + "/results/"; MM = {"a": "ADMD", "c": "CF", "b": "P95"}; NN = dict(goiener2122=16270, lcl1314=3419)
def cp(x, n): return stats.beta.ppf(.025, x, n - x + 1) if x else 0., stats.beta.ppf(.975, x + 1, n - x) if x < n else 1.
def cov(name, hit): x, n = int(hit.sum()), len(hit); lo, hi = cp(x, n); return {name: x / n, name + "_lo": lo, name + "_hi": hi, name + "_cls": "below" if hi < .95 else "above" if lo > .95 else "consistent"}
v2 = pd.read_csv(N0 + "/electricity/results/v2_all.csv"); TH = {(r.data, r.k, MM[r.metric]): r.theta for r in v2.itertuples()}
O = []
for nm in NN:
    for f in glob.glob(f"{N0}/electricity/results/v2_reps_{nm}_k*.csv.gz"):
        d = pd.read_csv(f); d = d[d["var"] == "without_replacement"]
        for c, m in MM.items(): O.append(pd.DataFrame(dict(data=nm, k=d.k, n=d.n, i=d.i, M=d.M, metric=m, ybar=d[c], s2=d["s2" + c], v=d["v" + c], w=d["w" + c])))
O = pd.concat(O)
def table(d, th, N):
    L = []
    for (nm, k, n, M, m), g in d.groupby(["data", "k", "n", "M", "metric"]):
        t0 = th[nm, k, m]; e = (g.ybar - t0).abs(); t = stats.t.ppf(.975, n - 1); mc = g.s2 / M; f = 1 - n / N[nm]; r = dict(data=nm, k=k, n=n, M=M, metric=m, pools=len(g), theta=t0, bias_pct=100 * (g.ybar.mean() / t0 - 1), sd_meas_pct=100 * g.ybar.std(ddof=1) / t0, hw_draw_pct=100 * 1.96 * np.sqrt(mc).mean() / t0, hw_jack_fpc_pct=100 * t * np.sqrt(f * g.v + mc).mean() / t0)
        r |= cov("draw", e <= 1.96 * np.sqrt(mc)) | cov("jack", e <= t * np.sqrt(g.v + mc)) | cov("jackfpc", e <= t * np.sqrt(f * g.v + mc))
        if "w" in g and g.w.notna().any(): b = g[g.w.notna()]; r |= cov("boot", (b.ybar - t0).abs() <= t * np.sqrt(b.w)); r["boot_pools"] = len(b)
        L.append(r)
    return pd.DataFrame(L)
A = pd.read_csv(R + "a1_reps.csv.gz"); T = table(pd.concat([O, A]), TH, NN); T["fpc"] = 1 - T.n / T.data.map(NN); T.to_csv(R + "T_coverage.csv", index=False)
p = T[(T.M == 1000) & (T.metric != "P95")]
print("== A2/A3, M=1000"); print(p.groupby("data")[["draw_cls", "jack_cls", "jackfpc_cls", "boot_cls"]].agg(lambda s: s.value_counts().to_dict()).to_string()); print(p.groupby("data")[["draw", "jack", "jackfpc", "boot"]].agg(["min", "max"]).to_string()); print("non-consistent fpc\n", p[p.jackfpc_cls != "consistent"][["data", "k", "n", "metric", "jackfpc", "jackfpc_lo", "jackfpc_hi"]].to_string())
q = T[T.metric != "P95"]; r1000 = q[q.M == 1000].set_index(["data", "k", "n", "metric"]).hw_jack_fpc_pct; q = q.assign(wr=q.hw_jack_fpc_pct / [r1000[a, b, c, d] for a, b, c, d in zip(q.data, q.k, q.n, q.metric)])
S = q.groupby(["n", "M"]).agg(cells=("k", "size"), below=("jackfpc_cls", lambda s: (s == "below").sum()), above=("jackfpc_cls", lambda s: (s == "above").sum()), min=("jackfpc", "min"), mean=("jackfpc", "mean"), below_nofpc=("jack_cls", lambda s: (s == "below").sum()), min_nofpc=("jack", "min"), width_ratio_max=("wr", "max"), width_ratio_med=("wr", "median")).reset_index()
S["sufficient"] = [all(S[(S.n == a) & (S.M >= b)].below <= 1) for a, b in zip(S.n, S.M)]; S.to_csv(R + "T_draws_rule.csv", index=False); print("== A1\n", S.round(3).to_string()); print(q[q.M < 1000].groupby(["n", "M", "k"]).jackfpc.min().unstack().round(3).to_string())
b = T[(T.metric == "P95")]; b.to_csv(R + "T_p95.csv", index=False); print("== A5\n", b[["data", "k", "n", "bias_pct", "draw", "jack", "jackfpc", "boot", "jack_cls", "jackfpc_cls", "boot_cls"]].query("k>0")[b.M == 1000].round(3).to_string()); x = b[b.M == 1000]; print({(d, c): int((g[c + "_cls"] == "below").sum()) for d, g in x.groupby("data") for c in ("draw", "jack", "jackfpc", "boot")})
# A7
P = pd.read_csv(R + "a7_params.csv"); P7 = P[P.k > 0].set_index(["data", "k", "metric"]); L = []
for r in p.itertuples():
    z = P7.loc[(r.data, r.k, r.metric)]; f = 1 - r.n / NN[r.data]; base = r.k ** 2 * z.zeta1 / r.n; me = (r.sd_meas_pct * r.theta / 100) ** 2; lo, hi = (499 * me / stats.chi2.ppf(u, 499) for u in (.975, .025)); pv = f * base + z.sigma2 / 1000; pn = base + z.sigma2 / 1000
    L.append(dict(data=r.data, k=r.k, n=r.n, metric=r.metric, kn=r.k / r.n, sd_meas_pct=r.sd_meas_pct, sd_pred_pct=100 * np.sqrt(pv) / r.theta, ratio=np.sqrt(pv / me), ratio_lo=np.sqrt(pv / hi), ratio_hi=np.sqrt(pv / lo), ratio_nofpc=np.sqrt(pn / me), covers1=lo <= pv <= hi))
F = pd.DataFrame(L); F.to_csv(R + "T_formula.csv", index=False); print("== A7\n", F.round(3).to_string()); print(F.groupby(F.kn > .2)[["ratio", "ratio_nofpc"]].agg(["min", "median", "max"]).round(3).to_string(), "\nnot covering 1:", (~F.covers1).sum())
# rule table and load research sample size
L = []
for nm in NN:
    h = P[(P.data == nm) & (P.k == 0)].iloc[0]; cv2 = h.sigma2 / h["mean"] ** 2; nlr = 1.96 ** 2 * cv2 / .01
    for k in (10, 40, 100, 250):
        for m in ("ADMD", "CF"):
            z = P7.loc[(nm, k, m)]; C = k * k * z.zeta1 / z["mean"] ** 2; L.append(dict(data=nm, k=k, metric=m, theta=z["mean"], sigma_pct=100 * np.sqrt(z.sigma2) / z["mean"], src_sd_pct_sqrtn=100 * np.sqrt(C), Mstar_300=np.ceil(9 * 300 * z.sigma2 / (k * k * z.zeta1)), Mstar_700=np.ceil(9 * 700 * z.sigma2 / (k * k * z.zeta1)), hw300_pct=196 * np.sqrt(C / 300), hw700_pct=196 * np.sqrt(C / 700), n10=np.ceil(1.96 ** 2 * C / .01), n5=np.ceil(1.96 ** 2 * C / .0025), n10_loadresearch=np.ceil(nlr), cv_peakhour=np.sqrt(cv2), mean_peakhour_kw=h["mean"], ratio_lr=nlr / (1.96 ** 2 * C / .01)))
Q = pd.DataFrame(L); Q.to_csv(R + "T_rule.csv", index=False); print("== rule\n", Q.round(3).to_string())
# A4
L = []
for nm in NN:
    for k in (10, 40, 100, 250):
        a, c, q95 = TH[nm, k, "ADMD"], TH[nm, k, "CF"], TH[nm, k, "P95"]; s = P7.loc[(nm, k, "ADMD")].sigma2 ** .5; row = dict(data=nm, k=k, admd_kw=a, cf=c, p95_kw=q95, mc_se_admd_pct=100 * s / a / 200000 ** .5, mc_se_cf_pct=100 * P7.loc[(nm, k, "CF")].sigma2 ** .5 / c / 200000 ** .5)
        g = T[(T.data == nm) & (T.k == k) & (T.n == 300) & (T.M == 1000) & (T.metric == "ADMD")]
        if len(g): h = 1.96 * g.sd_meas_pct.iloc[0] * a / 100; row |= dict(hw300_kw=h, hw300_pct=100 * h / a, group_kw=k * a, group_hw_kw=k * h, group_p95_kw=k * q95, hw_draw_group_kw=k * g.hw_draw_pct.iloc[0] * a / 100, hw_over_p95gap=h / (q95 - a))
        L.append(row)
W = pd.DataFrame(L); W.to_csv(R + "T_absolute.csv", index=False); print("== A4\n", W.round(3).to_string())
# A6 with 80th percentile
L = []
for nm, f in (("goiener2122", N0 + "/half_pool/results/half_goiener_raw.csv"), ("lcl1314", R + "half_lcl_raw.csv")):
    d = pd.read_csv(f); d["e"] = (d.ratio - 1).abs(); g = d.groupby(["metric", "k", "n"]); t = g.agg(median=("e", "median"), p80=("e", lambda x: x.quantile(.8)), within20=("e", lambda x: (x <= .2).mean()), rmin=("ratio", "min"), rmax=("ratio", "max"), need_max=("need_ratio", lambda x: max(x.max(), 1 / x.min())), full=("ratio_full", lambda x: (x - 1).abs().median())).reset_index(); t.insert(0, "data", nm); t["band"] = np.select([t["median"] <= .2, t["median"] <= .5], ["usable", "order of magnitude"], "not usable"); L.append(t)
G = pd.concat(L); G.to_csv(R + "T_half.csv", index=False); print("== A6\n", G.round(3).to_string()); print(G.groupby(["data", "n"])[["median", "p80", "within20", "rmin", "rmax", "need_max", "full"]].agg(["min", "max"]).round(2).to_string())
# A8
X = pd.read_csv(R + "a8_theta.csv"); th = {(r.data, r.k, r.metric): r.theta for r in X.itertuples()}; N8 = X.groupby("data").N.first().to_dict(); E = table(pd.read_csv(R + "a8_reps.csv.gz"), th, N8); E.insert(1, "N", E.data.map(N8)); E.to_csv(R + "T_robust.csv", index=False)
print("== A8"); print(E.groupby(["data", "M"]).agg(N=("N", "first"), draw_min=("draw", "min"), draw_max=("draw", "max"), jack_min=("jack", "min"), jack_max=("jack", "max"), jackfpc_min=("jackfpc", "min"), jackfpc_max=("jackfpc", "max"), below=("jackfpc_cls", lambda s: (s == "below").sum()), above=("jackfpc_cls", lambda s: (s == "above").sum()), cells=("k", "size")).round(3).to_string())
print(E[(E.metric == "ADMD") & (E.n == 300) & (E.M == 1000)][["data", "k", "theta", "sd_meas_pct", "jackfpc"]].round(3).to_string()); w = X.pivot_table(index=["k", "metric"], columns="data", values="theta"); w["change_pct"] = 100 * (w.common_1314 / w.common_1213 - 1)
sd = p[(p.data == "lcl1314") & (p.n == 300)].set_index(["k", "metric"]).sd_meas_pct; w["sd300_pct"] = sd; w["n_common"] = N8["common_1213"]; w.reset_index().to_csv(R + "T_winters.csv", index=False); print(w.round(3).to_string())
# A9
D = pd.read_csv(R + "a9_reps.csv.gz"); L = []
for (nm, k, n, m), g in D.groupby(["data", "k", "n", "metric"]):
    t0 = TH[nm, k, m]; gg = g.g.iloc[0]; t = stats.t.ppf(.975, gg - 1); f = 1 - n / NN[nm]; h = t * np.sqrt(g.s2 / gg); e = (g.ybar - t0).abs(); j = p[(p.data == nm) & (p.k == k) & (p.n == n) & (p.metric == m)].iloc[0]; L.append(dict(data=nm, k=k, n=n, metric=m, groups=gg, hw_pct=100 * np.sqrt(f) * h.mean() / t0, width_over_jack=100 * np.sqrt(f) * h.mean() / t0 / j.hw_jack_fpc_pct) | cov("dis", e <= h) | cov("disfpc", e <= np.sqrt(f) * h))
D = pd.DataFrame(L); D.to_csv(R + "T_disjoint.csv", index=False); print("== A9\n", D[["data", "k", "n", "metric", "groups", "dis", "disfpc", "disfpc_cls", "width_over_jack"]].round(3).to_string())
