"""Additional analyses, design in plans/RULE_additional_analyses.md. python extra.py check | a1 | a6 | a7 | a8 | a9   (group draws and jackknife: electricity/code/v2_coverage.py)"""
import sys, os, time, zlib, numpy as np, pandas as pd, numba as nb
from scipy import stats
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "electricity", "code")); from v2_coverage import grp, draw, ij, SEED as OLD, KS, NS
H = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); N0 = os.path.dirname(H); D = os.environ.get("ADMD_DATA", "data") + "/"; NEW = 20280328; PC = D + "additional/"
POP = dict(goiener2122=D + "electricity/goi21.npz", lcl1314=D + "electricity/lcl_w.npz"); SEC = dict(lcl1213=PC + "w1213_hour.npz", lcl1314_30min=PC + "w1314_half.npz", goiener2122_nofilter=D + "electricity/goiener_2021.npz", lcl1314_nofilter=PC + "w1314_hour_nofilter.npz")
def load(p): X = np.load(p)["X"]; X = X[(X.sum(1) > 0) & (X.min(1) >= 0)]; return X, X.max(1), len(X)
def u32(r): return int(r.integers(2 ** 32))
def cells(N=10 ** 9): return [(k, n) for k in KS for n in NS if k <= n / 2 and n < N]
def zeta1(nd, y, N):  # identical to cloud_blind/code/core.py
    k = nd.shape[1]; yc = np.repeat(y - y.mean(), k); t = nd.ravel(); c = np.bincount(t, minlength=N); ok = c > 1
    m = np.bincount(t, weights=yc, minlength=N)[ok] / c[ok]; v = np.bincount(t, weights=yc ** 2, minlength=N)[ok] / c[ok] - m ** 2
    return max(0.0, float(np.mean(m ** 2 - v / (c[ok] - 1))))
def stored_pool(tag, N, k, n, i): r = np.random.default_rng([OLD, tag, 3, False, k, n, i]); return r.choice(N, n, replace=False), r
def reps(X, pk, S, k, n, Ms, seedf):
    L = []; Xs, ps = X[S], pk[S]
    for M in Ms:
        G = draw(n, k, M, seedf(M)); a, c = grp(Xs, ps, G)
        for m, y in (("ADMD", a), ("CF", c)): L.append(dict(M=M, metric=m, ybar=y.mean(), s2=y.var(ddof=1), v=ij(G, y, n)))
    return L
def theta(X, pk, N, k, sd, NT=200000):
    P = [grp(X, pk, draw(N, k, NT // 10, (sd + 104729 * i) % 2 ** 32)) for i in range(10)]; return {m: np.concatenate([p[j] for p in P]) for j, m in enumerate(("ADMD", "CF"))}
def check():
    ok = True
    for nm in POP:
        X, pk, N = load(POP[nm]); tag = zlib.crc32(nm.encode())
        for k, n in ((10, 120), (100, 300), (250, 2000)):
            d = pd.read_csv(f"{N0}/electricity/results/v2_reps_{nm}_k{k}.csv.gz"); d = d[(d["var"] == "without_replacement") & (d.n == n)]
            for i in (0, 250, 499):  # bootstrap used the generator after the draws, so any i works
                S, r = stored_pool(tag, N, k, n, i); q = [u32(r)]
                if i >= 200: q.append(u32(r))
                else: q.append(u32(r))
                o = reps(X, pk, S, k, n, (50, 1000), lambda M: q[0 if M == 50 else 1])
                for z in o:
                    s = d[(d.i == i) & (d.M == z["M"])].iloc[0]; c = "a" if z["metric"] == "ADMD" else "c"; e = max(abs(z["ybar"] / s[c] - 1), abs(z["s2"] / s["s2" + c] - 1), abs(z["v"] - s["v" + c]) / max(s["v" + c], 1e-12)); ok &= e < 1e-6
                    if e >= 1e-6: print("DIFF", nm, k, n, i, z["M"], c, e)
    rng = np.random.default_rng(1); x = rng.gamma(2., 1., 4000).astype(np.float32); nd = rng.integers(0, 4000, (200000, 10)); y, _ = grp(np.repeat(x[:, None], 24, 1), x, nd); q = 100 * zeta1(nd, y, 4000) / x.var(); ok &= abs(q - 1) < .05
    print(f"stored replicates reproduced and k2zeta1/var {q:.4f}: {'PASS' if ok else 'FAIL'}"); return ok
def a1():
    R = []
    for nm in POP:
        X, pk, N = load(POP[nm]); tag = zlib.crc32(nm.encode())
        for k, n in cells():
            for i in range(500):
                S, _ = stored_pool(tag, N, k, n, i)
                for z in reps(X, pk, S, k, n, (100, 200, 400), lambda M: int(np.random.SeedSequence([NEW, 1, tag, k, n, i, M]).generate_state(1)[0])): R.append(dict(data=nm, k=k, n=n, i=i, **z))
            print(nm, k, n, f"{time.time()-t0:.0f}s", flush=True)
    pd.DataFrame(R).to_csv(H + "/results/a1_reps.csv.gz", index=False)
def a7():
    R = []
    for nm in list(POP):
        X, pk, N = load(POP[nm]); tag = zlib.crc32(nm.encode())
        for k in sorted(set(KS) | {50}):
            rng = np.random.default_rng([NEW, 7, tag, k]); nd = np.concatenate([rng.integers(0, N, (20000, k)) for _ in range(10)]); o = [np.concatenate(z) for z in zip(*[grp(X, pk, nd[j:j + 20000]) for j in range(0, 200000, 20000)])]
            for m, y in zip(("ADMD", "CF"), o): R.append(dict(data=nm, N=N, k=k, metric=m, mean=y.mean(), sigma2=y.var(ddof=1), zeta1=zeta1(nd, y, N)))
        h = X.mean(0).argmax(); l = X[:, h].astype(float); R.append(dict(data=nm, N=N, k=0, metric="load at population peak hour", mean=l.mean(), sigma2=l.var(ddof=1), zeta1=np.nan)); print(nm, f"{time.time()-t0:.0f}s", flush=True)
    pd.DataFrame(R).to_csv(H + "/results/a7_params.csv", index=False)
def a8():
    R = []; TH = []; F = {}
    for nm, p in SEC.items():
        X, pk, N = load(p); tag = zlib.crc32(nm.encode()); print(nm, "N", N, X.shape, "peak>15:", int((pk > 15).sum()), "max", pk.max(), flush=True)
        for k in KS:
            y = theta(X, pk, N, k, int(np.random.SeedSequence([NEW, 8, tag, k]).generate_state(1)[0]))
            for m in y: TH.append(dict(data=nm, N=N, k=k, metric=m, theta=y[m].mean(), sigma=y[m].std(ddof=1), p95=np.quantile(y[m], .95)))
        for k, n in cells(N):
            for i in range(500):
                S = np.random.default_rng([NEW, 9, tag, k, n, i]).choice(N, n, replace=False)
                for z in reps(X, pk, S, k, n, (400, 1000), lambda M: int(np.random.SeedSequence([NEW, 10, tag, k, n, i, M]).generate_state(1)[0])): R.append(dict(data=nm, k=k, n=n, i=i, **z))
            print(nm, k, n, f"{time.time()-t0:.0f}s", flush=True)
    a, b = np.load(PC + "w1213_hour.npz"), np.load(PC + "w1314_hour.npz"); ua, ub = pd.Index(a["user"]), pd.Index(b["user"]); c = ua.intersection(ub); print("households in both winters", len(c))
    for nm, z, u in (("common_1213", a, ua), ("common_1314", b, ub)):
        X = z["X"][u.get_indexer(c)]; pk = X.max(1)
        for k in KS:
            y = theta(X, pk, len(X), k, int(np.random.SeedSequence([NEW, 11, k]).generate_state(1)[0]))
            for m in y: TH.append(dict(data=nm, N=len(X), k=k, metric=m, theta=y[m].mean(), sigma=y[m].std(ddof=1), p95=np.quantile(y[m], .95)))
    pd.DataFrame(R).to_csv(H + "/results/a8_reps.csv.gz", index=False); pd.DataFrame(TH).to_csv(H + "/results/a8_theta.csv", index=False)
def a9():
    R = []
    for nm in POP:
        X, pk, N = load(POP[nm]); tag = zlib.crc32(nm.encode())
        for k, n in cells():
            for i in range(500):
                S, _ = stored_pool(tag, N, k, n, i); g = n // k; P = np.random.default_rng([NEW, 12, tag, k, n, i]).permutation(n)[:g * k].reshape(g, k); a, c = grp(X[S], pk[S], P)
                for m, y in (("ADMD", a), ("CF", c)): R.append(dict(data=nm, k=k, n=n, i=i, g=g, metric=m, ybar=y.mean(), s2=y.var(ddof=1)))
        print(nm, f"{time.time()-t0:.0f}s", flush=True)
    pd.DataFrame(R).to_csv(H + "/results/a9_reps.csv.gz", index=False)
def a6():
    import importlib.util
    src = open(N0 + "/half_pool/code/half_goiener.py", encoding="utf8").read(); a, b = src.split("nb.set_num_threads(7)")[0], None
    for x, y in (("goi21.npz", "lcl_w.npz"), ("(120, 300, 700, 2000)", "(120, 300, 700, 1700)"), ("goiener2122", "lcl1314"), ("half_goiener_raw", "half_lcl_raw"), ("T_half_goiener", "T_half_lcl"), ("SEED = 20270329", f"SEED = {NEW}")): assert x in a; a = a.replace(x, y)
    a = a.replace("H = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))", f"H = {H!r}"); ns = {"__name__": "half", "__file__": __file__}; exec(compile(a, "half_lcl", "exec"), ns); assert ns["check"](); ns["run"]()
if __name__ == "__main__":
    nb.set_num_threads(7); t0 = time.time()
    if sys.argv[1] == "check": sys.exit(0 if check() else 1)
    for f in sys.argv[1:]: globals()[f](); print("DONE", f, f"{time.time()-t0:.0f}s", flush=True)
