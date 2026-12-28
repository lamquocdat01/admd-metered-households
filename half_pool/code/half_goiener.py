"""Half-pool test on GoiEner. Design in plans/RULE_half_pool.md. python half_goiener.py check | run"""
import sys, os, time, zlib, numpy as np, pandas as pd, numba as nb
H = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); NPZ = os.environ.get("ADMD_DATA", "data") + "/electricity/goi21.npz"; SEED = 20270329; KS = (10, 50, 100, 250); NS = (120, 300, 700, 2000); M = 400; EST = 10000; REPS = 200

@nb.njit(parallel=True, fastmath=True)
def grp(X, pk, G):
    m_, k = G.shape; T = X.shape[1]; A = np.empty(m_); C = np.empty(m_)
    for q in nb.prange(m_):
        v = np.zeros(T, np.float32); s = 0.0
        for j in range(k):
            r = X[G[q, j]]; s += pk[G[q, j]]
            for t in range(T): v[t] += r[t]
        m = v.max(); A[q] = m / k; C[q] = m / s
    return A, C

@nb.njit
def distinct(n, k, m_, seed):
    np.random.seed(seed); G = np.empty((m_, k), np.int64)
    for q in range(m_):
        seen = np.zeros(n, np.uint8)
        for i in range(k):
            j = n - k + i; t = np.random.randint(0, j + 1)
            if seen[t]: t = j
            seen[t] = 1; G[q, i] = t
    return G

def zeta1(nd, y, N):  # identical to cloud_blind/code/core.py
    k = nd.shape[1]; yc = np.repeat(y - y.mean(), k); t = nd.ravel(); c = np.bincount(t, minlength=N); ok = c > 1
    m = np.bincount(t, weights=yc, minlength=N)[ok] / c[ok]; v = np.bincount(t, weights=yc ** 2, minlength=N)[ok] / c[ok] - m ** 2
    return max(0.0, float(np.mean(m ** 2 - v / (c[ok] - 1))))

def u32(rng): return int(rng.integers(2 ** 32))
def params(X, pk, k, rng): n = len(X); nd = rng.integers(0, n, (EST, k)); return [(float(y.var(ddof=1)), zeta1(nd, y, n)) for y in grp(X, pk, nd)]
def truth(X, pk, k, n, rng, replace):
    o = []
    for _ in range(REPS):
        s = rng.integers(0, len(X), n) if replace else rng.choice(len(X), n, replace=False); o.append([y.mean() for y in grp(X, pk, s[distinct(n, k, M, u32(rng))])])
    return np.var(o, axis=0, ddof=1)

def check():
    rng = np.random.default_rng(1); x = rng.gamma(2., 1., 4000).astype(np.float32); X = np.repeat(x[:, None], 24, 1); nd = rng.integers(0, 4000, (200000, 10)); A, _ = grp(X, x, nd); r = 100 * zeta1(nd, A, 4000) / x.var(); G = distinct(50, 20, 2000, 3)
    ok = abs(r - 1) < .05 and all(len(set(g)) == 20 for g in G); a, c = grp(X, x, G); e = np.abs(a - x[G].mean(1)).max(); print(f"k2zeta1/var {r:.4f} | group error {e:.1e} | {'PASS' if ok and e < 1e-5 else 'FAIL'}"); return ok and e < 1e-5

def run():
    X = np.load(NPZ)["X"].astype(np.float32); pk = X.max(1); N = len(X); R = []; t0 = time.time(); print("N", N, X.shape, flush=True)
    for n in NS:
        P = [np.random.default_rng([SEED, 1, n, i]).choice(N, 2 * n, replace=False) for i in range(6)]
        for k in KS:
            if k > n / 2: continue
            VF = truth(X, pk, k, n, np.random.default_rng([SEED, 4, n, k]), False)
            for i in range(6):
                S = [P[i][:n], P[i][n:]]; pr = [params(X[s], pk[s], k, np.random.default_rng([SEED, 2, n, k, i, h])) for h, s in enumerate(S)]; tv = [truth(X[s], pk[s], k, n, np.random.default_rng([SEED, 3, n, k, i, h]), True) for h, s in enumerate(S)]
                for a in (0, 1):
                    b = 1 - a
                    for q, m in enumerate(("ADMD", "CF")):
                        s2, z = pr[a][q]; v = k * k * z / n + s2 / M; R.append(dict(data="goiener2122", metric=m, k=k, n=n, split=i, side=a, M=M, sigma2_A=s2, zeta1_A=z, sigma2_B=pr[b][q][0], zeta1_B=pr[b][q][1], var_pred=v, var_true=tv[b][q], ratio=np.sqrt(v / tv[b][q]), need_ratio=z / pr[b][q][1], var_full=VF[q], ratio_full=np.sqrt(v / VF[q])))
            print(n, k, f"{time.time()-t0:.0f}s", flush=True)
    d = pd.DataFrame(R); d.to_csv(H + "/results/half_goiener_raw.csv", index=False); d["e"] = (d.ratio - 1).abs(); d["ef"] = (d.ratio_full - 1).abs()
    g = d.groupby(["metric", "k", "n"]); T = g.agg(forecasts=("e", "size"), ratio_median=("ratio", "median"), ratio_min=("ratio", "min"), ratio_max=("ratio", "max"), abs_err_median=("e", "median"), abs_err_max=("e", "max"), within20=("e", lambda x: (x <= .2).mean()), need_ratio_min=("need_ratio", "min"), need_ratio_max=("need_ratio", "max"), full_abs_err_median=("ef", "median"), full_ratio_median=("ratio_full", "median"), full_within20=("ef", lambda x: (x <= .2).mean())).reset_index()
    T.insert(0, "data", "goiener2122"); T.insert(4, "M", M); T["band"] = np.select([T.abs_err_median <= .2, T.abs_err_median <= .5], ["usable", "order of magnitude"], "not usable"); T.to_csv(H + "/results/T_half_goiener.csv", index=False); print(T.round(3).to_string()); print("DONE", f"{time.time()-t0:.0f}s")

nb.set_num_threads(7)
if sys.argv[1] == "check": sys.exit(0 if check() else 1)
run()
