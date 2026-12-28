"""Runs of the blind cloud test. python run.py <mode> <name> <a|b> <processes>
  gate   code check: settings n = N with the seed of the earlier runs (20270106), compared with v_gate.csv
  truth  true value theta, sigma^2, zeta_1 (seed 20270128)
  indep  control without shared sources
  main   main and secondary settings (M = 400 and 50), n = 100 and N, bootstrap
  secondary  secondary analyses of plan section 10: fewer repetitions, no bootstrap, no control (numbers in CFG, fixed before the traces were opened)
  half   parameters from one half of the sources, forecast of the variance for the other half"""
import sys, os, time, json, numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor
from core import *
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results"); KS = (8, 32); P = None
CFG = {"a": dict(truth=100000, indep=4000, reps=1000, B=100, RB=500), "b": dict(truth=40000, indep=1000, reps=500, B=50, RB=200)}
PHU = {"a": dict(truth=40000, reps=500), "b": dict(truth=20000, reps=200)}
HALF = dict(splits=6, est=10000, reps=200, reps_b=100)
if os.environ.get("SMOKE_OUT"):  # code test on seen traces: very few repetitions, output to a temporary folder
    OUT = os.environ["SMOKE_OUT"]; [c.update(truth=2000, indep=100, reps=20, B=5, RB=5) for c in CFG.values()]; [c.update(truth=2000, reps=20) for c in PHU.values()]; HALF.update(splits=1, est=1000, reps=5, reps_b=5)


def init(nm, met):
    global P; P = Pop(nm, met)


def j_truth(j): k, M, sd = j; return iid_nodes(P, np.random.default_rng(sd), k, M)


def j_indep(j):
    k, R, sd = j; rng = np.random.default_rng(sd); o = []
    for _ in range(R): y = iid_nodes(P, rng, k, 400)[1]; o.append((y.mean(), y.var(ddof=1)))
    return o


def j_rep(j):
    k, n, sd, B = j; rng = np.random.default_rng(sd); samp = rng.integers(0, P.N, n); r = dict(k=k, n=n)
    for M in (50, 400):
        pos, y, red = nodes_from(P, rng, samp, k, M); r.update({f"m{M}": y.mean(), f"s2_{M}": y.var(ddof=1), f"vs{M}": ij(pos, y, n), f"red{M}": red})
    if B:
        s2 = r["s2_400"]; b = [nodes_from(P, rng, samp[rng.integers(0, n, n)], k, 100)[1].mean() for _ in range(B)]
        r["vboot"] = max(float(np.var(b, ddof=1)) - s2 / 100 + s2 / 400, s2 / 400)
    return r


def j_half(j):
    k, i, side, R, sd = j; pr = np.random.default_rng([20270128, 11, i]).permutation(P.N); h = P.N // 2; A, B = (pr[:h], pr[h:]) if side == 0 else (pr[h:], pr[:h]); rng = np.random.default_rng(sd); full = P.sub
    P.sub, P.N = A, len(A); nd, y, _ = iid_nodes(P, rng, k, HALF["est"]); s2, z = float(y.var(ddof=1)), zeta1(nd, y, len(A)); P.sub, P.N = B, len(B); nB = len(B); m = {50: [], 400: []}
    nd2, y2, _ = iid_nodes(P, rng, k, HALF["est"]); s2B, zB = float(y2.var(ddof=1)), zeta1(nd2, y2, nB)
    for _ in range(R):
        samp = rng.integers(0, nB, nB)
        for M in m: m[M].append(nodes_from(P, rng, samp, k, M)[1].mean())
    P.sub, P.N = full, P.N0; o = []
    for M in m: V = float(np.var(m[M], ddof=1)); pv = k * k * z / nB + s2 / M; o.append(dict(k=k, split=i, side=side, n_est=len(A), n_pred=nB, M=M, sigma2_A=s2, zeta1_A=z, sigma2_B=s2B, zeta1_B=zB, var_pred=pv, var_true=V, halfwidth_ratio=np.sqrt(pv / V)))
    return o


def rows_from(R, nm, met, k, n, N, th, s2p, z1, red):
    out = []; r0 = len(R); V4 = R.m400.var(ddof=1)
    for M in (400, 50):
        m, s2, v = R[f"m{M}"], R[f"s2_{M}"], R[f"vs{M}"]; Vt = m.var(ddof=1); c1 = cover(m, s2 / M, th, M - 1); c2 = cover(m, v + s2 / M, th, n - 1); vt = k * k * z1 / n + s2p / M
        d = dict(trace=nm, metric=met, k=k, n=n, N=N, M=M, reps=r0, theta=th, sd_node=s2p ** .5, zeta1=z1, redraw_truth=red, redraw_rep=R[f"red{M}"].sum() / (R[f"red{M}"].sum() + r0 * M), cover_draw=c1, se_draw=se(c1, r0), cover_ij=c2, se_ij=se(c2, r0), var_ratio=Vt / (s2.mean() / M), M_eq=s2p / Vt, M_eq_theory=s2p / vt, ij_over_true=(v + s2 / M).mean() / Vt, bias=m.mean() - th, hw_ij_over_draw=np.sqrt((v + s2 / M).mean() / (s2.mean() / M)))
        if M == 400 and "vboot" in R: b = R[R.vboot.notna()]; c3 = cover(b.m400, b.vboot, th, n - 1); d.update(cover_boot=c3, se_boot=se(c3, len(b)), reps_boot=len(b))
        out.append(d)
    return out


def truth(ex, nm, met, k, RT, SEED):
    T = list(ex.map(j_truth, [(k, RT // 100, [SEED, tag(nm, met), 1, k, i]) for i in range(100)])); nd = np.concatenate([x[0] for x in T]); y = np.concatenate([x[1] for x in T]); rd = sum(x[2] for x in T)
    return dict(theta=float(y.mean()), s2=float(y.var(ddof=1)), z1=zeta1(nd, y, int(ex.N)), redraw=rd / (rd + len(y)))


def reps(ex, nm, met, k, n, R, B, RB, SEED):
    return pd.DataFrame(list(ex.map(j_rep, [(k, n, [SEED, tag(nm, met), 3, k, n, i], B if i < RB else 0) for i in range(R)], chunksize=2)))


if __name__ == "__main__":
    mode, nm, met, W = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]); t0 = time.time(); C = CFG[met]; tf = f"{OUT}/truth_{nm}_{met}.json"; N = Pop(nm, met).N; print(f"== {mode} {nm} {met} N={N} {time.strftime('%Y-%m-%d %H:%M:%S')}", flush=True)
    with ProcessPoolExecutor(W, initializer=init, initargs=(nm, met)) as ex:
        ex.N = N; rows, raw = [], []
        if mode == "gate":
            G = pd.read_csv(os.path.join(OUT, "../../cloud_seen/results/v_gate.csv")); S = 20270106
            for k in KS:
                T = truth(ex, nm, met, k, C["truth"], S); R = reps(ex, nm, met, k, N, C["reps"], 0, 0, S); r = rows_from(R, nm, met, k, N, N, T["theta"], T["s2"], T["z1"], T["redraw"])[0]; g = G[(G.trace == nm) & (G.metric == met) & (G.k == k)].iloc[0]
                rows.append(dict(trace=nm, metric=met, k=k, ij_first=g.cover_ij, ij_new=r["cover_ij"], diff_ij=r["cover_ij"] - g.cover_ij, draw_first=g.cover_node, draw_new=r["cover_draw"], diff_draw=r["cover_draw"] - g.cover_node, passed=bool(abs(r["cover_ij"] - g.cover_ij) <= .03 and abs(r["cover_draw"] - g.cover_node) <= .03))); print(rows[-1], f"{time.time()-t0:.0f}s", flush=True)
        elif mode == "truth":
            D = {k: truth(ex, nm, met, k, C["truth"], 20270128) for k in KS}; json.dump(D, open(tf, "w"), indent=1)
        elif mode == "indep":
            D = json.load(open(tf))
            for k in KS:
                th = D[str(k)]["theta"]; I = np.array([q for o in ex.map(j_indep, [(k, C["indep"] // 50, [20270128, tag(nm, met), 2, k, i]) for i in range(50)]) for q in o]); c = cover(I[:, 0], I[:, 1] / 400, th, 399)
                rows.append(dict(trace=nm, metric=met, k=k, M=400, reps=len(I), cover_draw=c, se=se(c, len(I)), var_ratio=I[:, 0].var(ddof=1) / (I[:, 1].mean() / 400), passed=bool(.93 <= c <= .97))); print(rows[-1], f"{time.time()-t0:.0f}s", flush=True)
        elif mode in ("main", "secondary"):
            if mode == "secondary": C = dict(PHU[met], B=0, RB=0); D = {str(k): truth(ex, nm, met, k, C["truth"], 20270128) for k in KS}
            else: D = json.load(open(tf))
            for k in KS:
                T = D[str(k)]
                for n in sorted({100, N}) if N >= 100 else [N]:
                    if n <= k: print("skipped n<=k", k, n); continue
                    R = reps(ex, nm, met, k, n, C["reps"], C["B"] if n == N else 0, C["RB"], 20270128); R.insert(0, "metric", met); R.insert(0, "trace", nm); raw.append(R); rows += rows_from(R, nm, met, k, n, N, T["theta"], T["s2"], T["z1"], T["redraw"]); print(f"   done k={k} n={n} {time.time()-t0:.0f}s", flush=True)
            for r in rows: r["kind"] = "secondary" if mode == "secondary" or r["M"] == 50 else "main"
            pd.concat(raw).to_csv(f"{OUT}/reps_{mode}_{nm}_{met}.csv.gz", index=False)
        elif mode == "half":
            for o in ex.map(j_half, [(k, i, s, HALF["reps"] if met == "a" else HALF["reps_b"], [20270128, tag(nm, met), 12, k, i, s]) for k in KS for i in range(HALF["splits"]) for s in (0, 1)]): rows += [dict(trace=nm, metric=met, **r) for r in o]
    if rows: pd.DataFrame(rows).to_csv(f"{OUT}/{mode}_{nm}_{met}.csv", index=False)
    print(f"done {mode} {nm} {met} {time.time()-t0:.0f}s", flush=True)
