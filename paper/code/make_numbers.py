"""Builds numbers.tex (macros), the LaTeX table bodies and number_trace.csv from existing result csv files only.
   python make_numbers.py   (run anywhere)"""
import os, glob, csv, numpy as np, pandas as pd
N = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); H = N + "/paper"; M = H + "/tables"; T = []; MAC = []; DF = {}
def rd(f):
    if f not in DF:
        d = pd.read_csv(f"{N}/{f}"); d["_l"] = np.arange(len(d)) + 2; DF[f] = d
    return DF[f]
def sel(f, **q):
    d = rd(f)
    for k, v in q.items(): d = d[d[k].isin(v)] if isinstance(v, (list, tuple)) else d[d[k] == v]
    assert len(d), (f, q); return d
def fmt(x, d=0): s = f"{x:,.{d}f}"; return s.replace(",", "{,}").replace("-", "$-$")
def log(name, shown, f, lines, col, how): T.append(dict(item=name, shown=shown.replace("{,}", ",").replace("$-$", "-"), file=f, line=lines, column=col, how=how)); return shown
def val(name, f, col, d=0, s=1., mac=True, **q):
    x = sel(f, **q); assert len(x) == 1, (name, len(x)); r = log(name, fmt(s * x[col].iloc[0], d), f, str(x._l.iloc[0]), col, "value" + (f" x{s:g}" if s != 1 else ""))
    if mac: MAC.append((name, r))
    return r
def agg(name, f, col, fn, d=0, s=1., mac=True, flt=None, tag=None, **q):
    x = sel(f, **q); x = x[flt(x)] if flt else x; v = fn(x[col]); r = log(name, fmt(s * v, d), f, ",".join(map(str, x._l)) if len(x) < 40 else f"{x._l.min()}-{x._l.max()} ({len(x)} rows: {q})", col, tag or getattr(fn, "__name__", "fn"))
    if mac: MAC.append((name, r))
    return r
def lit(name, shown, f, where, how="stated"): r = log(name, shown, f, where, "", how); MAC.append((name, r)); return r
mn, mx, med = (lambda s: s.min()), (lambda s: s.max()), (lambda s: s.median()); mn.__name__, mx.__name__, med.__name__ = "min", "max", "median"
def cnt(op, t): f = (lambda s: (s >= t).sum()) if op == ">=" else (lambda s: (s <= t).sum()); f.__name__ = f"count {op} {t}"; return f
size = lambda s: len(s); size.__name__ = "count rows"
V = "electricity/results/v2_all.csv"; T1 = "cloud_blind/results/T1_main16.csv"; T2 = "cloud_blind/results/T2_M50.csv"; T3 = "cloud_blind/results/T3_predictions.csv"; T4 = "cloud_blind/results/T4_rule_nM.csv"; T5 = "cloud_blind/results/T5_half_summary.csv"; T6 = "cloud_blind/results/T6_secondary.csv"; T7 = "cloud_blind/results/T7_posthoc_miss.csv"; AL = "cloud_blind/results/all_traces_summary.csv"; IL = "electricity/results/illustration_papers.csv"; F2 = "cloud_blind/results/F2_illustration_source.csv"
E1 = dict(var="without_replacement", M=1000, metric=["a", "c"]); E5 = dict(E1, M=50); EB = dict(E1, metric="b")
# --- power
for nm, p in (("goiener2122", "Goi"), ("lcl1314", "Lcl")):
    agg(p + "N", V, "N", mx, data=nm); agg(p + "DrawMin", V, "cover_draw", mn, 1, 100, data=nm, **E1); agg(p + "DrawMax", V, "cover_draw", mx, 1, 100, data=nm, **E1); agg(p + "JackMin", V, "cover_ij", mn, 1, 100, data=nm, **E1); agg(p + "JackMax", V, "cover_ij", mx, 1, 100, data=nm, **E1)
    agg(p + "BootMin", V, "cover_boot", mn, 1, 100, data=nm, **E1); agg(p + "BootMax", V, "cover_boot", mx, 1, 100, data=nm, **E1)
    agg(p + "DrawCells", V, "cover_draw", cnt("<=", .8), data=nm, **E1); agg(p + "JackCells", V, "cover_ij", cnt(">=", .88), data=nm, **E1)
    val(p + "Sd", V, "sd_pool_pct", 2, data=nm, var="without_replacement", M=1000, metric="a", n=300, k=100); val(p + "SdDraw", V, "sd_draw_pct", 2, data=nm, var="without_replacement", M=1000, metric="a", n=300, k=100)
    agg(p + "FiftyJackMin", V, "cover_ij", mn, 1, 100, data=nm, **E5); agg(p + "FiftyJackMax", V, "cover_ij", mx, 1, 100, data=nm, **E5); agg(p + "FiftyJackCells", V, "cover_ij", cnt(">=", .88), data=nm, **E5); agg(p + "FiftyDrawCells", V, "cover_draw", cnt("<=", .8), data=nm, **E5)
    agg(p + "FiftyDrawMax", V, "cover_draw", mx, 1, 100, data=nm, **E5)
    agg(p + "TailBias", V, "bias_pct", mn, 1, data=nm, **EB); agg(p + "TailJackMin", V, "cover_ij", mn, 1, 100, data=nm, **EB); agg(p + "TailJackCells", V, "cover_ij", cnt(">=", .88), data=nm, **EB); agg(p + "TailDrawMax", V, "cover_draw", mx, 1, 100, data=nm, **EB)
    agg(p + "MeanBias", V, "bias_pct", lambda s: s.abs().max(), 2, data=nm, tag="max abs", **E1)
agg("PowerJackCells", V, "cover_ij", cnt(">=", .88), **E1); agg("PowerCells", V, "k", size, **E1); agg("PowerDrawMax", V, "cover_draw", mx, 1, 100, **E1); agg("PowerDrawMin", V, "cover_draw", mn, 1, 100, **E1); agg("PowerJackMin", V, "cover_ij", mn, 1, 100, **E1); agg("PowerJackMax", V, "cover_ij", mx, 1, 100, **E1)
agg("PowerFiftyJackCells", V, "cover_ij", cnt(">=", .88), **E5); agg("PowerFiftyDrawCells", V, "cover_draw", cnt("<=", .8), **E5)
agg("LclBigJackMin", V, "cover_ij", mn, 1, 100, data="lcl1314", n=2000, **E1); agg("LclBigJackMax", V, "cover_ij", mx, 1, 100, data="lcl1314", n=2000, **E1); agg("LclBigFpcMin", V, "cover_ij_fpc", mn, 1, 100, data="lcl1314", n=2000, **E1); agg("LclBigFpcMax", V, "cover_ij_fpc", mx, 1, 100, data="lcl1314", n=2000, **E1)
val("ExDraw", V, "cover_draw", 1, 100, data="goiener2122", n=300, k=100, metric="a", M=1000, var="without_replacement"); val("ExJack", V, "cover_ij", 1, 100, data="goiener2122", n=300, k=100, metric="a", M=1000, var="without_replacement")
for m in "abc":
    x = [sel(f"electricity/results/v2_control_{d}_k{k}.csv", metric=m).assign(f=f"electricity/results/v2_control_{d}_k{k}.csv") for d in ("goiener2122", "lcl1314") for k in (10, 40, 100, 250)]; x = pd.concat(x)
    for q, fn in (("Min", "min"), ("Max", "max")): MAC.append((f"PCtl{m.upper()}{q}", log(f"PCtl{m.upper()}{q}", fmt(100 * getattr(x.cover, fn)(), 1), "electricity/results/v2_control_{goiener2122,lcl1314}_k{10,40,100,250}.csv", ",".join(map(str, x._l)), "cover", fn)))
# --- cloud, seen traces
OC = pd.concat([sel(f"cloud_seen/results/v_cov_{t}_{m}.csv") for t in ("azure", "google", "globus") for m in "ab"]); src = "cloud_seen/results/v_cov_{azure,google,globus}_{a,b}.csv"
def oc(name, col, fn, d=0, s=1., M_=400, extra=None):
    x = OC[OC.M == M_]; x = x[extra(x)] if extra else x; MAC.append((name, log(name, fmt(s * fn(x[col]), d), src, f"rows with M={M_}" + (" (filtered)" if extra else ""), col, fn.__name__)))
oc("OldCells", "k", size); oc("OldDrawMin", "cover_node", mn, 1, 100); oc("OldDrawMax", "cover_node", mx, 1, 100); oc("OldJackMin", "cover_ij", mn, 1, 100); oc("OldJackMax", "cover_ij", mx, 1, 100); oc("OldJackCells", "cover_ij", cnt(">=", .88)); oc("OldFiftyJackCells", "cover_ij", cnt(">=", .88), M_=50); oc("OldFiftyJackMin", "cover_ij", mn, 1, 100, M_=50); oc("OldFiftyDrawCells", "cover_node", cnt("<=", .8), M_=50)
oc("GlobusRedraw", "redraw", mx, 1, 100); x = OC[OC.M == 50]
for q, fn in (("Min", "min"), ("Max", "max")): MAC.append((f"PredFifty{q}", log(f"PredFifty{q}", fmt(100 * getattr(x.pred50_err, fn)(), 1), src, "rows with M=50", "pred50_err", fn)))
# --- blind
for a, r in (("Done", "D1 settings"), ("Dtwo", "D2 settings"), ("Main", "both settings"), ("Thr", "threshold"), ("DtwoIbm", "D2 fails IBM"), ("DoneAliFail", "D1 fails Alibaba n=N"), ("BlindFifty", "M=50 both"), ("BlindCtl", "control passed"), ("Over", "over sources > 99 %"), ("JB", "jackknife and bootstrap differ > 5 points")): val(a, T3, "value", item=r)
agg("BlindDrawMin", T1, "cover_draw", mn, 1, 100); agg("BlindDrawMax", T1, "cover_draw", mx, 1, 100); agg("BlindJackMin", T1, "cover_ij", mn, 1, 100); agg("BlindJackMax", T1, "cover_ij", mx, 1, 100); agg("BlindVrMin", T1, "var_ratio", mn, 1); agg("BlindVrMax", T1, "var_ratio", mx, 1); agg("FailMin", T1, "cover_ij", mn, 1, 100, D2=False); agg("FailMax", T1, "cover_ij", mx, 1, 100, D2=False)
agg("AliFullDrawMin", T1, "cover_draw", mn, 1, 100, trace="ali", n=1220); agg("AliFullDrawMax", T1, "cover_draw", mx, 1, 100, trace="ali", n=1220); agg("NearMin", T1, "cover_ij", mn, 1, 100, D2=True); agg("NearMax", T1, "cover_ij", mx, 1, 100, D2=True, flt=lambda x: x.cover_ij < .895)
C = pd.concat([sel(f"cloud_blind/results/indep_{t}_{m}.csv") for t in ("ali", "ibm") for m in "ab"])
for q, fn in (("Min", "min"), ("Max", "max")): MAC.append((f"BCtl{q}", log(f"BCtl{q}", fmt(100 * getattr(C.cover_draw, fn)(), 1), "cloud_blind/results/indep_{ali,ibm}_{a,b}.csv", "2,3", "cover_draw", fn)))
agg("AllDrawMax", AL, "cover_draw", mx, 1, 100); agg("AllCells", AL, "k", size); agg("AllDrawMin", AL, "cover_draw", mn, 1, 100); CL = ["azure", "google", "globus", "ibm", "ali"]; agg("CloudCells", AL, "k", size, trace=CL); agg("CloudJackCells", AL, "cover_ij", cnt(">=", .88), trace=CL)
fl = lambda x: pd.Series([(t, m, k, n) in (("ali", "b", 32, 100), ("ibm", "a", 32, 100), ("ibm", "a", 32, 143), ("ibm", "b", 32, 100)) for t, m, k, n in zip(x.trace, x.metric, x.k, x.n)], index=x.index)
agg("FailVarMin", T7, "variance_ratio", mn, 2, flt=fl); agg("FailVarMax", T7, "variance_ratio", mx, 2, flt=fl); W = dict(trace="ibm", metric="a", k=32, n=143); val("MissLow", T7, "interval_below", 1, 100, **W); val("MissHigh", T7, "interval_above", 1, 100, **W); val("CorrA", T7, "corr_estimate_width", 2, **W); val("CorrB", T7, "corr_estimate_width", 2, trace="ibm", metric="a", k=32, n=100); val("CorrC", T7, "corr_estimate_width", 2, trace="ali", metric="b", k=32, n=100); val("CorrD", T7, "corr_estimate_width", 2, trace="ibm", metric="b", k=32, n=100)
agg("SecDrawMax", T6, "cover_draw", mx, 1, 100); agg("SecCells", T6, "k", size)
for t, p in (("ibmtop", "Top"), ("ibmapp", "App"), ("ibm910", "Late"), ("aliall", "AllS"), ("alitop", "ATop")): agg("Sec" + p, T6, "both", lambda s: s.sum(), trace=t, tag="count true"); agg(f"Sec{p}Min", T6, "cover_ij", mn, 1, 100, trace=t)
val("TopFailA", T6, "cover_ij", 1, 100, trace="ibmtop", metric="a", k=32, n=100); val("TopFailB", T6, "cover_ij", 1, 100, trace="ibmtop", metric="a", k=32, n=142); val("AppFixA", T6, "cover_ij", 1, 100, trace="ibmapp", metric="a", k=32, n=100); val("AppFixB", T6, "cover_ij", 1, 100, trace="ibmapp", metric="a", k=32, n=1067)
# --- rule
agg("HalfAliErrMin", T5, "abs_err_median", mn, 0, 100, trace="ali", M=400); agg("HalfAliErrMax", T5, "abs_err_median", mx, 0, 100, trace="ali", M=400); agg("HalfIbmErrMin", T5, "abs_err_median", mn, 0, 100, trace="ibm", M=400); agg("HalfIbmErrMax", T5, "abs_err_median", mx, 0, 100, trace="ibm", M=400); agg("NeedAliMax", T5, "n_needed_ratio_max", mx, 1, trace="ali"); agg("NeedIbmMax", T5, "n_needed_ratio_max", mx, 1, trace="ibm")
PW = ["goiener2122", "lcl1314"]; agg("PwMMin", T4, "M_star", mn, trace=PW); agg("PwMMax", T4, "M_star", mx, trace=PW); agg("PwAdmdTenMin", T4, "n_needed_10pct", mn, trace=PW, metric="ADMD"); agg("PwAdmdTenMax", T4, "n_needed_10pct", mx, trace=PW, metric="ADMD"); agg("PwAdmdFiveMin", T4, "n_needed_5pct", mn, trace=PW, metric="ADMD"); agg("PwAdmdFiveMax", T4, "n_needed_5pct", mx, trace=PW, metric="ADMD")
agg("IllRatioMin", F2, "ratio_actual_to_draws", mn, 1); agg("IllRatioMax", F2, "ratio_actual_to_draws", mx, 0); agg("IllCovMin", IL, "cover_draw", mn, 0, 100); agg("IllCovMax", IL, "cover_draw", mx, 0, 100)
HG = "half_pool/results/T_half_goiener.csv"; big = lambda x: x.n > 120; sm = lambda x: x.n == 120
agg("HalfGoiCells", HG, "k", size); agg("HalfGoiOk", HG, "abs_err_median", cnt("<=", .2)); agg("HalfGoiRough", HG, "abs_err_median", lambda s: ((s > .2) & (s <= .5)).sum(), tag="count >0.2 and <=0.5"); agg("HalfGoiBad", HG, "abs_err_median", lambda s: (s > .5).sum(), tag="count >0.5")
agg("HalfGoiBigMin", HG, "abs_err_median", mn, 0, 100, flt=big); agg("HalfGoiBigMax", HG, "abs_err_median", mx, 0, 100, flt=big); agg("HalfGoiSmallMin", HG, "abs_err_median", mn, 0, 100, flt=sm); agg("HalfGoiSmallMax", HG, "abs_err_median", mx, 0, 100, flt=sm)
agg("HalfGoiWorst", HG, "ratio_max", mx, 1); agg("HalfGoiLow", HG, "ratio_min", mn, 2); agg("HalfGoiInMin", HG, "within20", mn, 0, 100); agg("HalfGoiInThree", HG, "within20", mn, 0, 100, n=300); agg("NeedGoiSmall", HG, "need_ratio_max", mx, 1, flt=sm); agg("NeedGoiBig", HG, "need_ratio_max", mx, 1, flt=big)
agg("FullGoiMin", HG, "full_abs_err_median", mn, 0, 100); agg("FullGoiMax", HG, "full_abs_err_median", mx, 0, 100)
# --- record counts and code checks printed by the preparation scripts (logs not included)
for a, b, f, w in (("AzReq", "1{,}809{,}618", "cloud_seen/ log of v_prep.log", "azure line"), ("GoReq", "385{,}503", "cloud_seen/ log of v_prep.log", "google line"), ("GlReq", "1{,}784{,}071", "cloud_seen/ log of v_prep.log", "globus line"), ("AliReq", "557{,}708", "cloud_blind/ log of prep_ali.log", "ali line"), ("IbmReqA", "1{,}661{,}841{,}538", "cloud_blind/ log of prep_ibm2.log", "ibm a line"), ("IbmReqB", "181{,}939{,}359", "cloud_blind/ log of prep_ibm2.log", "ibm b line"),
    ("GridBiasA", "$-$0.037", "cloud_seen/ log of g1_grid_check.log", "azure w 1.0 k 8"), ("GridBiasB", "0.004", "cloud_seen/ log of g1_grid_check.log", "azure w 1.0 k 32"), ("GridCor", "0.990", "cloud_seen/ log of g1_grid_check.log", "azure w 1.0 k 8")): lit(a, b, f, w)
# --- tables
NM = dict(ali="Alibaba", ibm="IBM", azure="Azure", google="Google", globus="Globus", goiener2122="GoiEner", lcl1314="Low Carbon London"); QN = {"a": "P", "b": "S", "ADMD": "ADMD", "CF": "CF"}
def cell(tab, i, f, l, col, d, s=1.): x = rd(f); x = x[x._l == l]; return log(f"{tab}, row {i}, {col}", fmt(s * x[col].iloc[0], d), f, str(l), col, "value" + (f" x{s:g}" if s != 1 else "")) if pd.notna(x[col].iloc[0]) else "--"
def w(name, L): open(f"{M}/{name}.tex", "w", encoding="utf8", newline="\n").write("\n".join(L) + "\n")
L = []
for i, r in enumerate(rd(T1).itertuples(), 1):
    l = i + 1; j = cell("Table main16", i, T1, l, "cover_ij", 1, 100); j = j if r.D2 else rf"\textbf{{{j}}}"
    L.append(f"{NM[r.trace]} & {QN[r.metric]} & {r.k} & {fmt(r.n)} & {cell('Table main16',i,T1,l,'cover_draw',1,100)} ({cell('Table main16',i,T1,l,'se_draw',1,100)}) & {j} ({cell('Table main16',i,T1,l,'se_ij',1,100)}) & {cell('Table main16',i,T1,l,'cover_boot',1,100)} & {cell('Table main16',i,T1,l,'var_ratio',1)} & {cell('Table main16',i,T1,l,'M_eq',1)} & {'yes' if r.main else 'no'} \\\\")
    if i % 4 == 0 and i < 16: L.append(r"\addlinespace")
w("tab_main16", L); L = []; h = rd(T2)
for i, (t, m) in enumerate([(t, m) for t in ("ali", "ibm") for m in "ab"], 1):
    c = [NM[t], QN[m]]
    for k in (8, 32):
        for l in h[(h.trace == t) & (h.metric == m) & (h.k == k)].sort_values("n")._l: c.append(cell("Table M50", i, T2, l, "cover_draw", 1, 100) + " / " + cell("Table M50", i, T2, l, "cover_ij", 1, 100))
    L.append(" & ".join(c) + r" \\")
w("tabs_cloud50", L); L = []; r4 = rd(T4); r4 = r4[~r4.trace.isin(["goiener2122", "lcl1314"])]
for i, r in enumerate(r4[r4.metric.isin(["a", "ADMD"]) & r4.k.isin([8, 32, 10, 100, 250])].sort_values("trace", key=lambda s: s.map({t: j for j, t in enumerate(["goiener2122", "lcl1314", "azure", "google", "globus", "ali", "ibm"])}), kind="stable").itertuples(), 1):
    g = lambda c, d=0: cell("Table rule", i, T4, r._l if hasattr(r, "_l") else r[-1], c, d); L.append(f"{NM[r.trace]} & {QN[r.metric]} & {r.k} & {fmt(r.n)} & {g('M_star')} & {g('halfwidth_at_n_pct',1)} & {g('n_needed_10pct')} & {g('n_needed_5pct')} \\\\")
w("tabs_cloudrule", L); L = []; f5 = rd(T5); f5 = f5[f5.M == 400]
for i, r in enumerate(f5.itertuples(), 1):
    l = r[-1]; g = lambda c, d=2, s=1.: cell("Table half", i, T5, l, c, d, s); L.append(f"{NM[r.trace]} & {QN[r.metric]} & {r.k} & {g('ratio_median')} & {g('ratio_min')}--{g('ratio_max')} & {g('abs_err_median',0,100)} & {g('within_20pct',0,100)} & {g('n_needed_ratio_max',1)} \\\\")
w("tabs_cloudhalf", L); L = []; f6 = rd(F2).sort_values("halfwidth_actual_pct", ascending=False); REF = {135: "elombo2017", 133: "wang2020", 20: "elhendawi2024", 42: "kikuta2024", 31: "wruk2021", 18: "jack2025", 32: "bielecki2021"}
for i, r in enumerate(f6.itertuples(), 1):
    l = r[-1]; g = lambda c, d=1, s=1.: cell("Table illustration", i, F2, l, c, d, s); L.append(f"\\cite{{{REF[r.pos]}}} & {g('n',0)} & {g('k',0)} & {g('M',0)} & {g('halfwidth_draws_pct')} & {g('halfwidth_actual_pct')} & {g('cover_draw',0,100)} \\\\")
w("tabs_illus", L)
# ===== additional analyses =====
C3 = "additional/results/T_coverage.csv"; D3 = "additional/results/T_draws_rule.csv"; F3 = "additional/results/T_formula.csv"; Q3 = "additional/results/T_rule.csv"; W3 = "additional/results/T_absolute.csv"; H3 = "additional/results/T_half.csv"; R3 = "additional/results/T_robust.csv"; I3 = "additional/results/T_disjoint.csv"; Y3 = "additional/results/T_winters.csv"; X3 = "additional/results/a8_theta.csv"
MN = ["ADMD", "CF"]; K1 = dict(M=1000, metric=MN); is_ = lambda t: (lambda f: (setattr(f, "__name__", f"count {t}"), f)[1])(lambda s: (s == t).sum())
G2 = (("goiener2122", "Goi"), ("lcl1314", "Lcl"))
agg("CDrawMin", C3, "draw", mn, 1, 100, **K1); agg("CDrawMax", C3, "draw", mx, 1, 100, **K1); agg("CCells", C3, "k", size, **K1); agg("CDrawBelow", C3, "draw_cls", is_("below"), **K1)
for c, p in (("jack", "CJack"), ("jackfpc", "CFpc"), ("boot", "CBoot")):
    agg(p + "Min", C3, c, mn, 1, 100, **K1); agg(p + "Max", C3, c, mx, 1, 100, **K1)
    for t in ("below", "consistent", "above"): agg(p + t.title(), C3, c + "_cls", is_(t), **K1)
agg("CMeanBias", C3, "bias_pct", lambda s: s.abs().max(), 2, tag="max abs", **K1)
for d, p in G2:
    x = dict(data=d, k=100); val(p + "Admd", W3, "admd_kw", 2, **x); val(p + "HwPct", W3, "hw300_pct", 1, **x); val(p + "GrpKw", W3, "group_kw", 1, **x); val(p + "GrpHw", W3, "group_hw_kw", 1, **x); val(p + "GrpTail", W3, "group_p95_kw", 1, **x); val(p + "GrpDraw", W3, "hw_draw_group_kw", 1, **x); val(p + "HwGap", W3, "hw_over_p95gap", 0, 100, **x)
    val(p + "Lr", Q3, "n10_loadresearch", data=d, metric="ADMD", k=10); val(p + "Cv", Q3, "cv_peakhour", 2, data=d, metric="ADMD", k=10)
    for c, q in (("jack", "Jack"), ("jackfpc", "Fpc"), ("boot", "Boot")): agg(p + "Tail" + q, C3, c + "_cls", is_("below"), data=d, M=1000, metric="P95")
for d, p in G2: val(p + "AdmdTen", W3, "admd_kw", 2, data=d, k=10); val(p + "AdmdLast", W3, "admd_kw", 2, data=d, k=250)
val("IllBDraw", F2, "halfwidth_draws_pct", 1, n=131); val("IllBPool", F2, "halfwidth_actual_pct", 1, n=131); val("IllGPool", F2, "halfwidth_actual_pct", 1, n=7500)
K100 = lambda x: x.k <= 100
agg("NTenMin", Q3, "n10", mn, metric="ADMD", flt=K100); agg("NTenMax", Q3, "n10", mx, metric="ADMD", flt=K100); agg("NFiveMin", Q3, "n5", mn, metric="ADMD", flt=K100); agg("NFiveMax", Q3, "n5", mx, metric="ADMD", flt=K100); agg("MstMin", Q3, "Mstar_300", mn, metric="ADMD", flt=K100); agg("MstMax", Q3, "Mstar_300", mx, metric="ADMD", flt=K100); agg("LrMin", Q3, "ratio_lr", mn, 1, metric="ADMD", flt=K100); agg("LrMax", Q3, "ratio_lr", mx, 1, metric="ADMD", flt=K100)
agg("McErr", W3, "mc_se_admd_pct", mx, 2); agg("TailBiasWorst", C3, "bias_pct", mn, 1, -1., M=1000, metric="P95"); agg("TailCovMin", C3, "jackfpc", mn, 1, 100, M=1000, metric="P95"); agg("TailBootMin", C3, "boot", mn, 1, 100, M=1000, metric="P95")
agg("FormMin", F3, "ratio", mn, 2); agg("FormMax", F3, "ratio", mx, 2); agg("FormMiss", F3, "covers1", lambda s: (~s).sum(), tag="count false"); agg("FormBigMin", F3, "ratio", mn, 2, flt=lambda x: x.kn > .2); agg("FormBigMax", F3, "ratio", mx, 2, flt=lambda x: x.kn > .2); agg("FormBigN", F3, "k", size, flt=lambda x: x.kn > .2)
for M_, q in ((50, "Fifty"), (100, "Hundred"), (200, "TwoHundred"), (400, "FourHundred")): agg("Bel" + q, C3, "jackfpc_cls", is_("below"), M=M_, metric=MN); agg("Low" + q, C3, "jackfpc", mn, 1, 100, M=M_, metric=MN)
for n_, q in ((120, "A"), (300, "B"), (700, "C"), (2000, "D")): agg("Suf" + q, D3, "M", mn, n=n_, sufficient=True)
for d, p in G2:
    for f, q in ((lambda x: x.n > 120, "Big"), (lambda x: x.n == 120, "Small")):
        for c, z in (("median", "Med"), ("p80", "Eig")): agg(f"Hf{p}{q}{z}Min", H3, c, mn, 0, 100, data=d, flt=f); agg(f"Hf{p}{q}{z}Max", H3, c, mx, 0, 100, data=d, flt=f)
        agg(f"Hf{p}{q}Low", H3, "rmin", mn, 2, data=d, flt=f); agg(f"Hf{p}{q}High", H3, "rmax", mx, 1, data=d, flt=f); agg(f"Hf{p}{q}Need", H3, "need_max", mx, 1, data=d, flt=f); agg(f"Hf{p}{q}In", H3, "within20", mn, 0, 100, data=d, flt=f)
    agg(f"Hf{p}Ok", H3, "band", is_("usable"), data=d); agg(f"Hf{p}Rough", H3, "band", is_("order of magnitude"), data=d); agg(f"Hf{p}Bad", H3, "band", is_("not usable"), data=d); agg(f"Hf{p}Cells", H3, "k", size, data=d)
agg("HfBigMax", H3, "median", mx, 0, 100, flt=lambda x: x.n > 120); agg("HfBigEig", H3, "p80", mx, 0, 100, flt=lambda x: x.n > 120)
for d, p in (("lcl1213", "Ra"), ("lcl1314_30min", "Rb"), ("goiener2122_nofilter", "Rc"), ("lcl1314_nofilter", "Rd")):
    val(p + "N", R3, "N", data=d, M=1000, k=10, n=120, metric="ADMD"); agg(p + "Min", R3, "jackfpc", mn, 1, 100, data=d, M=1000); agg(p + "Max", R3, "jackfpc", mx, 1, 100, data=d, M=1000); agg(p + "Below", R3, "jackfpc_cls", is_("below"), data=d, M=1000); agg(p + "BelowF", R3, "jackfpc_cls", is_("below"), data=d, M=400); agg(p + "Cells", R3, "k", size, data=d, M=1000); agg(p + "DrawMax", R3, "draw", mx, 1, 100, data=d, M=1000); val(p + "Theta", R3, "theta", 2, data=d, M=1000, k=100, n=300, metric="ADMD"); val(p + "Hw", R3, "sd_meas_pct", 1, 1.96, data=d, M=1000, k=100, n=300, metric="ADMD")
val("WinN", Y3, "n_common", k=100, metric="ADMD"); agg("WinMin", Y3, "change_pct", mn, 1, metric="ADMD"); agg("WinMax", Y3, "change_pct", mx, 1, metric="ADMD"); val("WinHundred", Y3, "change_pct", 1, k=100, metric="ADMD")
agg("DisMin", I3, "disfpc", mn, 1, 100); agg("DisMax", I3, "disfpc", mx, 1, 100); agg("DisBelow", I3, "disfpc_cls", is_("below")); agg("DisAbove", I3, "disfpc_cls", is_("above")); agg("DisUncBelow", I3, "dis_cls", is_("below")); agg("DisGoiBelow", I3, "disfpc_cls", is_("below"), data="goiener2122"); agg("DisUncMin", I3, "dis", mn, 1, 100); val("RbTen", R3, "theta", 2, data="lcl1314_30min", M=1000, k=10, n=300, metric="ADMD"); agg("WinAbsMin", Y3, "change_pct", lambda s: s.abs().min(), 0, metric="ADMD", tag="min abs"); agg("WinAbsMax", Y3, "change_pct", lambda s: s.abs().max(), 0, metric="ADMD", tag="max abs"); val("WinAbsHundred", Y3, "change_pct", 1, -1., k=100, metric="ADMD"); lit("RcExtra", "20", "additional/ log of run.log", "line goiener2122_nofilter: peak>15: 20 max 52.127"); lit("RcPeak", "52", "additional/ log of run.log", "same line"); lit("RdExtra", "two", "additional/ log of run.log", "line lcl1314_nofilter: peak>15: 2")
agg("DisWMin", I3, "width_over_jack", mn, 2); agg("DisWMax", I3, "width_over_jack", mx, 1); agg("DisWTen", I3, "width_over_jack", mx, 2, flt=lambda x: x.groups >= 10)
agg("TrueVarMin", T7, "coverage_true_variance", mn, 1, 100); agg("TrueVarMax", T7, "coverage_true_variance", mx, 1, 100)
x = rd(T7); v_ = (x.bias.abs() / x.sd).max(); MAC.append(("BlindBiasSd", log("BlindBiasSd", fmt(v_, 2), T7, "2-17", "bias, sd", "max |bias|/sd")))
LN = dict(goiener2122="GoiEner", lcl1314="Low Carbon London", lcl1213="London 2012/13", lcl1314_30min="London 30 min", goiener2122_nofilter="GoiEner, no filter", lcl1314_nofilter="London, no filter"); CELLS = [(k, n) for k in (10, 40, 100, 250) for n in (120, 300, 700, 2000) if k <= n / 2]
def ln(f, **q): x = sel(f, **q); assert len(x) == 1, (f, q, len(x)); return x._l.iloc[0]
# main: absolute values
L = []
for d in PW:
    for k in (10, 40, 100, 250):
        l = ln(W3, data=d, k=k); g = lambda c, p=2: cell("Table absolute", 0, W3, l, c, p); L.append(f"{LN[d] if k == 10 else ''} & {k} & {g('admd_kw')} & {g('p95_kw')} & {g('cf',3)} & {g('hw300_pct',1)} & {g('group_kw',1) if k < 250 else '--'} & {g('group_hw_kw',1)} & {g('hw_draw_group_kw',1)} \\\\")
    if d == PW[0]: L.append(r"\addlinespace")
w("tab_absolute", L); L = []
for n in (120, 300, 700, 2000):
    c = [fmt(n)]
    for M_ in (50, 100, 200, 400, 1000): l = ln(D3, n=n, M=M_); c += [cell("Table draws", n, D3, l, "below", 0), cell("Table draws", n, D3, l, "min", 1, 100)]
    L.append(f"{c[0]} & {cell('Table draws', n, D3, l, 'cells', 0)} & " + " & ".join(f"{c[i]} ({c[i+1]})" for i in range(1, 11, 2)) + r" \\")
w("tab_draws", L); L = []
for d in PW:
    for k in (10, 40, 100, 250):
        a, b = ln(Q3, data=d, k=k, metric="ADMD"), ln(Q3, data=d, k=k, metric="CF"); g = lambda l, c, p=0: cell("Table sizing", k, Q3, l, c, p) + (r'$^{\dagger}$' if c in ('n10', 'n5') and rd(Q3)[c].iloc[l - 2] < 2 * k else ''); L.append(f"{LN[d] if k == 10 else ''} & {k} & {g(a,'hw300_pct',1) if k <= 150 else '--'} & {g(a,'Mstar_300') if k <= 150 else '--'} & {g(a,'n10')} & {g(a,'n5')} & {g(a,'n10_loadresearch') if k == 10 else ''} & {g(b,'n10')} & {g(b,'n5')} \\\\")
    if d == PW[0]: L.append(r"\addlinespace")
w("tab_sizing", L); L = []
for q in MN:
    for k in (10, 50, 100, 250):
        c = [q if k == 10 else "", str(k)]
        for d, ns in ((PW[0], (120, 300, 700, 2000)), (PW[1], (120, 300, 700, 1700))):
            for n in ns:
                x = rd(H3); x = x[(x.data == d) & (x.metric == q) & (x.k == k) & (x.n == n)]; c.append("--" if x.empty else cell("Table half", k, H3, x._l.iloc[0], "median", 0, 100) + " / " + cell("Table half", k, H3, x._l.iloc[0], "p80", 0, 100))
        L.append(" & ".join(c) + r" \\")
    if q == "ADMD": L.append(r"\addlinespace")
w("tab_halfboth", L); L = []
for p, t in (("Ra", "London, winter 2012/13"), ("Rb", "London, 30-min data"), ("Rc", "GoiEner, no peak filter"), ("Rd", "London, no peak filter")): L.append(f"{t} & \\{p}N & \\{p}Theta & \\{p}Hw & \\{p}Min--\\{p}Max & \\{p}Below & \\{p}BelowF \\\\")
w("tab_robust", L)
# supplement
def ci(tab, f, l, c): x = rd(f); x = x[x._l == l].iloc[0]; return cell(tab, 0, f, l, c, 1, 100) + f" ({cell(tab, 0, f, l, c + '_lo', 1, 100)}--{cell(tab, 0, f, l, c + '_hi', 1, 100)})"
L = []
for d in PW:
    for m in MN:
        for k, n in CELLS: l = ln(C3, data=d, k=k, n=n, M=1000, metric=m); f_ = ln(F3, data=d, k=k, n=n, metric=m); g = lambda c, p=1, s=1.: cell("Table S coverage", 0, C3, l, c, p, s); L.append(f"{ {'goiener2122':'GoiEner','lcl1314':'London'}[d]} & {m} & {k} & {fmt(n)} & {g('bias_pct',2)} & {cell('Table S coverage',0,F3,f_,'sd_meas_pct',2)} & {cell('Table S coverage',0,F3,f_,'sd_pred_pct',2)} & {ci('Table S coverage',C3,l,'draw')} & {g('jack',1,100)} & {ci('Table S coverage',C3,l,'jackfpc')} & {g('boot',1,100)} \\\\")
        L.append(r"\addlinespace")
w("tabs_coverage", L); L = []
for k, n in CELLS: L.append(f"{k} & {fmt(n)} & " + " & ".join(cell("Table S draws", 0, C3, ln(C3, data=d, k=k, n=n, M=M_, metric=m), "jackfpc", 1, 100) for d in PW for m in MN for M_ in (50, 100, 200, 400)) + r" \\")
w("tabs_draws", L); L = []
for d in PW:
    for k, n in CELLS: l = ln(C3, data=d, k=k, n=n, M=1000, metric="P95"); L.append(f"{ {'goiener2122':'GoiEner','lcl1314':'London'}[d]} & {k} & {fmt(n)} & {cell('Table S P95',0,C3,l,'theta',3)} & {cell('Table S P95',0,C3,l,'bias_pct',1)} & " + " & ".join(ci("Table S P95", C3, l, c) for c in ("draw", "jack", "jackfpc", "boot")) + r" \\")
    L.append(r"\addlinespace")
w("tabs_p95", L); L = []
for k, n in CELLS:
    c = [str(k), fmt(n), cell("Table S disjoint", 0, I3, ln(I3, data=PW[0], k=k, n=n, metric="ADMD"), "groups", 0)]
    for d in PW:
        for m in MN: l = ln(I3, data=d, k=k, n=n, metric=m); c += [cell("Table S disjoint", 0, I3, l, "dis", 1, 100) + " / " + cell("Table S disjoint", 0, I3, l, "disfpc", 1, 100), cell("Table S disjoint", 0, I3, l, "width_over_jack", 2)]
    L.append(" & ".join(c) + r" \\")
w("tabs_disjoint", L); L = []
for k, n in CELLS: L.append(f"{k} & {fmt(n)} & " + " & ".join(cell("Table S robust", 0, R3, ln(R3, data=d, k=k, n=n, M=1000, metric=m), "jackfpc", 1, 100) if len(rd(R3)[(rd(R3).data == d) & (rd(R3).n == n)]) else "--" for d in ("lcl1213", "lcl1314_30min", "goiener2122_nofilter", "lcl1314_nofilter") for m in MN) + r" \\")
w("tabs_robust", L); L = []
for m in MN:
    for k in (10, 40, 100, 250): l = ln(Y3, k=k, metric=m); g = lambda c, p: cell("Table S winters", 0, Y3, l, c, p); L.append(f"{m if k == 10 else ''} & {k} & {g('common_1213',3)} & {g('common_1314',3)} & {g('change_pct',1)} & {g('sd300_pct',1)} \\\\")
w("tabs_winters", L); L = []
for d in PW:
    for r in rd(H3)[rd(H3).data == d].itertuples(): l = r[-1]; g = lambda c, p=0, s=1.: cell("Table S half", 0, H3, l, c, p, s); L.append(f"{ {'goiener2122':'GoiEner','lcl1314':'London'}[d]} & {r.metric} & {r.k} & {fmt(r.n)} & {g('median',0,100)} & {g('p80',0,100)} & {g('within20',0,100)} & {g('rmin',2)}--{g('rmax',2)} & {g('need_max',1)} & {g('full',0,100)} \\\\")
    L.append(r"\addlinespace")
w("tabs_half", L); L = []
for k in (10, 40, 100, 250): L.append(f"{k} & " + " & ".join(cell("Table S control", 0, f"electricity/results/v2_control_{d}_k{k}.csv", sel(f"electricity/results/v2_control_{d}_k{k}.csv", metric=m)._l.iloc[0], "cover", 1, 100) for d in PW for m in "acb") + r" \\")
w("tabs_control", L); L = []
OL = [(t, m) for t in ("azure", "google", "globus") for m in "ab"]
for t, m in OL:
    f = f"cloud_seen/results/v_cov_{t}_{m}.csv"; x = rd(f)
    for k in (8, 32):
        for n in sorted(x.n.unique()): L.append(f"{NM[t]} & {QN[m]} & {k} & {fmt(n)} & " + " & ".join(cell("Table S seen", 0, f, x[(x.k == k) & (x.n == n) & (x.M == M_)]._l.iloc[0], c, 1, 100) for M_ in (400, 50) for c in ("cover_node", "cover_ij")) + r" \\")
w("tabs_seen", L); L = []
for i, r in enumerate(rd(T7).itertuples(), 1): l = r[-1]; g = lambda c, p=2, s=1.: cell("Table S misses", i, T7, l, c, p, s); L.append(f"{NM[r.trace]} & {QN[r.metric]} & {r.k} & {fmt(r.n)} & {g('coverage',1,100)} & {g('interval_below',1,100)} & {g('interval_above',1,100)} & {g('bias',3)} & {g('sd',3)} & {g('variance_ratio')} & {g('corr_estimate_width')} & {g('coverage_true_variance',1,100)} \\\\")
w("tabs_misses", L); L = []
SN = dict(ibmtop="IBM, largest namespace removed", ibmapp="IBM, application as source", ibm910="IBM, weeks 9--10", aliall="Alibaba, any status with end time", alitop="Alibaba, largest user removed")
for t in SN:
    for m in "ab":
        x = rd(T6); x = x[(x.trace == t) & (x.metric == m)]; ns = sorted(x.n.unique()); L.append(f"{SN[t] if m == 'a' else ''} & {QN[m]} & {fmt(ns[1])} & " + " & ".join(cell("Table S secondary", 0, T6, x[(x.k == k) & (x.n == n)]._l.iloc[0], "cover_draw", 1, 100) + " / " + cell("Table S secondary", 0, T6, x[(x.k == k) & (x.n == n)]._l.iloc[0], "cover_ij", 1, 100) for k in (8, 32) for n in ns) + r" \\")
w("tabs_secondary", L)

open(M + "/numbers.tex", "w", encoding="utf8", newline="\n").write("% generated by code/make_numbers.py; do not edit\n" + "".join(f"\\newcommand{{\\{a}}}{{{b}\\xspace}}\n" for a, b in MAC)); assert len({a for a, _ in MAC}) == len(MAC)
pd.DataFrame(T).to_csv(H + "/number_trace.csv", index=False, encoding="utf8"); print(len(MAC), "macros", len(T), "traced"); [print(a, b) for a, b in MAC]
