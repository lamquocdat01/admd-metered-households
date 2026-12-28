"""Coverage runs with 1,000 and 50 draws; definitions in plans/PLAN_electricity.md.
  python v2_coverage.py check <X.npz>
  python v2_coverage.py run <X.npz> <name> <electricity dir> <threads> [k ...]   (each k can be run separately)
"""
import sys, os, time, zlib, numpy as np, pandas as pd, numba as nb
from scipy import stats
SEED = 20270127; NS = (120, 300, 700, 2000); KS = (10, 40, 100, 250); Z = 1.96

@nb.njit(parallel=True, fastmath=True, cache=True)
def grp(X, pk, G):
    """Each row of G is a group. Returns A = max_t(sum)/k and C = max_t(sum)/sum of individual peaks."""
    M, k = G.shape; T = X.shape[1]; A = np.empty(M); C = np.empty(M)
    for q in nb.prange(M):
        v = np.zeros(T, np.float32); s = 0.0
        for j in range(k):
            r = X[G[q, j]]; s += pk[G[q, j]]
            for t in range(T): v[t] += r[t]
        m = v.max(); A[q] = m / k; C[q] = m / s
    return A, C

@nb.njit(parallel=True, cache=True)
def draw(n, k, M, seed):
    """M groups of k different positions in 0..n-1 (Floyd's algorithm)."""
    G = np.empty((M, k), np.int64)
    for q in nb.prange(M):
        np.random.seed((seed + 7919 * q) % 4294967291); seen = np.zeros(n, np.uint8)
        for i in range(k):
            j = n - k + i; t = np.random.randint(0, j + 1)
            if seen[t]: t = j
            seen[t] = 1; G[q, i] = t
    return G

def sd32(*a): return int(np.random.SeedSequence([SEED, *a]).generate_state(1)[0])

def dens(A): q = np.quantile(A, [.92, .95, .98]); return q[1], .06 / (q[2] - q[0])

def ij(G, y, n):
    M, k = G.shape; yc = y - y.mean(); s2 = y.var(ddof=1); c = np.bincount(G.ravel(), weights=np.repeat(yc, k), minlength=n) / M
    raw = max(0.0, float((c ** 2).sum() - k * (1 - k / n) * s2 / M)); return (n - 1) / n * (n / (n - k)) ** 2 * raw

def three(A, C):
    """Estimates and the jackknife variable y for (a), (b), (c)."""
    q, f = dens(A); return [("a", A.mean(), A), ("b", q, (A > q) / f), ("c", C.mean(), C)]

def cov(m, se, th, crit): return float((np.abs(m - th) <= crit * se).mean())
def se_p(p, R): return np.sqrt(p * (1 - p) / R)

def run(path, nm, out, ks):
    z = np.load(path); X = z["X"]; pk = X.max(axis=1); N = len(X); tag = zlib.crc32(nm.encode()); t0 = time.time(); print(nm, "N", N, "hours", X.shape[1], flush=True)
    R, RB, B, MB, RC, NT = 500, 200, 100, 200, 2000, 200000
    for k in ks:
        A = []; C = []
        for i in range(10): a, c = grp(X, pk, draw(N, k, NT // 10, sd32(tag, 1, k, i))); A.append(a); C.append(c)
        A = np.concatenate(A); C = np.concatenate(C); qb, _ = dens(A); th = dict(a=A.mean(), b=qb, c=C.mean()); w0 = np.subtract(*np.quantile(A, [.95, .05])); s0 = A.std()
        print(f"[{nm} k={k}] theta {th} {time.time()-t0:.0f}s", flush=True); con = {m: 0 for m in "abc"}
        for i in range(RC):
            a, c = grp(X, pk, draw(N, k, 1000, sd32(tag, 2, k, i)))
            for m, e, y in three(a, c):
                s = np.sqrt(.95 * .05 / 1000) / dens(a)[1] if m == "b" else y.std(ddof=1) / np.sqrt(1000); con[m] += abs(e - th[m]) <= Z * s
        cr = [dict(data=nm, k=k, metric=m, reps=RC, theta=th[m], cover=con[m] / RC, se=se_p(con[m] / RC, RC), passed=bool(.93 <= con[m] / RC <= .97)) for m in "abc"]
        pd.DataFrame(cr).to_csv(os.path.join(out, "results", f"v2_control_{nm}_k{k}.csv"), index=False); print("  control", {r["metric"]: round(r["cover"], 4) for r in cr}, f"{time.time()-t0:.0f}s", flush=True)
        if not all(r["passed"] for r in cr if r["metric"] != "b"): print("CONTROL FAILED -> stop"); sys.exit(1)
        rows, reps = [], []
        for var in ("without_replacement", "with_replacement"):
            for n in NS:
                if k > n / 2: continue
                L = []
                for i in range(R):
                    rng = np.random.default_rng([SEED, tag, 3, var == "with_replacement", k, n, i]); S = rng.choice(N, n, replace=var == "with_replacement"); Xs = X[S]; ps = pk[S]
                    for M in (50, 1000):
                        G = draw(n, k, M, int(rng.integers(2**32))); a, c = grp(Xs, ps, G); q = np.quantile(a, [.05, .95]); d = dict(i=i, M=M, width=q[1] - q[0], sdg=a.std(ddof=1))
                        for m, e, y in three(a, c): d.update({m: e, "s2" + m: y.var(ddof=1), "v" + m: ij(G, y, n)})
                        if M == 1000 and i < RB and var == "without_replacement":
                            E = []
                            for b in range(B):
                                J = rng.integers(0, n, n); a2, c2 = grp(Xs, ps, J[draw(n, k, MB, int(rng.integers(2**32)))]); E.append([a2.mean(), np.quantile(a2, .95), c2.mean()])
                            for m, v in zip("abc", np.var(E, axis=0, ddof=1)): d["w" + m] = max(v - d["s2" + m] / MB, 0) + d["s2" + m] / 1000
                        L.append(d)
                D = pd.DataFrame(L); D.insert(0, "k", k); D.insert(0, "n", n); D.insert(0, "var", var); reps.append(D)
                for M, g in D.groupby("M"):
                    for m in "abc":
                        s2 = g["s2" + m]; mc = s2 / M; t = stats.t.ppf(.975, n - 1); c1 = cov(g[m], np.sqrt(mc), th[m], Z); c2 = cov(g[m], np.sqrt(g["v" + m] + mc), th[m], t); c3 = cov(g[m], np.sqrt(g["v" + m] * (1 - n / N) + mc), th[m], t); Vt = g[m].var(ddof=1)
                        r = dict(data=nm, var=var, N=N, n=n, k=k, M=M, metric=m, reps=R, theta=th[m], cover_draw=c1, se_draw=se_p(c1, R), cover_ij=c2, se_ij=se_p(c2, R), cover_ij_fpc=c3, sd_pool_pct=100 * np.sqrt(max(0, Vt - mc.mean())) / th[m], sd_draw_pct=100 * np.sqrt(mc.mean()) / th[m], bias_pct=100 * (g[m].mean() / th[m] - 1), ij_var_over_true=(g["v" + m] + mc).mean() / Vt, width_ratio=g.width.mean() / w0, sd_ratio=g.sdg.mean() / s0)
                        if "w" + m in g and g["w" + m].notna().any(): b = g[g["w" + m].notna()]; c4 = cov(b[m], np.sqrt(b["w" + m]), th[m], t); r.update(cover_boot=c4, se_boot=se_p(c4, len(b)))
                        rows.append(r)
                p = [r for r in rows if r["n"] == n and r["var"] == var and r["M"] == 1000]
                print("  ", var, n, {r["metric"]: (r["cover_draw"], r["cover_ij"], r.get("cover_boot"), round(r["sd_pool_pct"], 2)) for r in p}, f"{time.time()-t0:.0f}s", flush=True)
        pd.DataFrame(rows).to_csv(os.path.join(out, "results", f"v2_cov_{nm}_k{k}.csv"), index=False); pd.concat(reps).to_csv(os.path.join(out, "results", f"v2_reps_{nm}_k{k}.csv.gz"), index=False)
    print("DONE", nm, ks, f"{time.time()-t0:.0f}s")

def check(path):
    X = np.load(path)["X"]; pk = X.max(axis=1); N = len(X); G = draw(N, 40, 200, 1); assert all(len(set(g)) == 40 for g in G); a, c = grp(X, pk, G)
    a0 = np.array([X[g].astype(float).sum(0).max() / 40 for g in G]); c0 = np.array([X[g].astype(float).sum(0).max() / X[g].max(1).astype(float).sum() for g in G]); e = max(np.abs(a / a0 - 1).max(), np.abs(c / c0 - 1).max())
    H = np.bincount(draw(50, 20, 200000, 5).ravel(), minlength=50) / 200000; h = np.abs(H - .4).max()
    # jackknife on a linear statistic: y = sum of x, Var(mean y | iid pool) = k^2 sigma^2 / n
    rng = np.random.default_rng(3); V = []; W = []
    for i in range(300): x = rng.standard_normal(120); g = draw(120, 40, 1000, 100 + i); y = x[g].sum(1); V.append(ij(g, y, 120)); W.append(y.mean())
    r = np.mean(V) / (40 ** 2 / 120); r2 = np.var(W) / (40 ** 2 / 120)
    ok = e < 1e-5 and h < .005 and .9 < r < 1.1 and .8 < r2 < 1.25; print(f"difference {e:.1e} | max error of inclusion probability {h:.4f} | jackknife/theory {r:.3f} | actual variance/theory {r2:.3f} | {'PASS' if ok else 'FAIL'}")

if __name__ == "__main__":
    if sys.argv[1] == "check": check(sys.argv[2])
    else: nb.set_num_threads(int(sys.argv[5])); run(sys.argv[2], sys.argv[3], sys.argv[4], [int(a) for a in sys.argv[6:]] or KS)
