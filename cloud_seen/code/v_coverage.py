"""Coverage on the three cloud traces that were seen first (Azure, Google, Globus).
  python v_coverage.py prep  <data root> <cache dir>
  python v_coverage.py check <cache dir> <cloud_seen dir>
  python v_coverage.py run   <cache dir> <cloud_seen dir> <trace|synth> <a|b> <workers> [reps]
"""
import sys, os, glob, time, zlib
import numpy as np, pandas as pd
from scipy import stats
from numba import njit
from concurrent.futures import ProcessPoolExecutor

SEED = 20270106; DAY = 86400.0; KS = (8, 32)
TS = ["received", "waiting_for_nodes", "waiting_for_launch", "execution_start", "execution_end", "result_received"]
BIN = {"azure": 300.0, "google": 300.0, "globus": 1800.0}


# ---------- loading the traces ----------
def load_globus(root):
    d = pd.read_csv(os.path.join(root, "globus2024", "GlobusComputeDataset-v1-tasks.csv"), usecols=["anonymized_user_uuid"] + TS)
    d["arr"] = d[TS].min(axis=1); t0 = d["arr"].min(); t = (d["arr"] - t0) / 1e9; end = float(t.max()) + 1e-3
    s = (d["execution_end"] - d["execution_start"]) / 1e9; lo, hi = 9 * 7 * DAY, min(31 * 7 * DAY, end)
    m = (s > 0) & (t >= lo) & (t < hi) & d["anonymized_user_uuid"].notna()
    return (t[m] - lo).to_numpy(), s[m].to_numpy(), d["anonymized_user_uuid"][m].astype(str).to_numpy(), hi - lo


def load_google(root):
    fs = sorted(glob.glob(os.path.join(root, "google2011", "job_events", "part-*.csv.gz")))
    d = pd.concat([pd.read_csv(f, header=None, usecols=[0, 2, 3, 4], names=["time", "job", "ev", "user"]) for f in fs], ignore_index=True)
    pv = d[d.ev.isin([0, 1, 4])].pivot_table(index="job", columns="ev", values="time", aggfunc="min"); u = d.groupby("job")["user"].first()
    pv = pv.dropna(); pv = pv[pv[0] > 0]; s = (pv[4] - pv[1]) / 1e6; pv, s = pv[s > 0], s[s > 0]
    a = ((pv[0] - pv[0].min()) / 1e6).to_numpy(); return a, s.to_numpy(), u.reindex(pv.index).astype(str).to_numpy(), float(a.max()) + 1e-6


def load_azure(root):
    d = pd.read_csv(os.path.join(root, "azure2021", "AzureFunctionsInvocationTraceForTwoWeeksJan2021.txt")); d = d[d.duration > 0]
    a = (d.end_timestamp - d.duration).to_numpy(); a = a - a.min(); return a, d.duration.to_numpy(), d["app"].astype(str).to_numpy(), float(a.max()) + 1e-6


def binned(a, s, u, n, L, w):
    """Mean load in each bin: integral of the number of running requests / bin length, through F(t) = sum of min(max(t-a,0), s)."""
    nb = int(L // w); e = np.arange(nb + 1) * w; X = np.empty((n, nb), dtype=np.float32)
    for i in range(n):
        m = u == i; x = np.sort(a[m]); y = np.sort(a[m] + s[m]); cx = np.r_[0, np.cumsum(x)]; cy = np.r_[0, np.cumsum(y)]
        ix = np.searchsorted(x, e, "right"); iy = np.searchsorted(y, e, "right")
        F = (e * ix - cx[ix]) - (e * iy - cy[iy]); X[i] = np.maximum(np.diff(F), 0) / w
    X[X < 1e-7] = 0; return X


def prep(root, cache):
    os.makedirs(cache, exist_ok=True)
    for nm, f in (("azure", load_azure), ("google", load_google), ("globus", load_globus)):
        a, s, u, L = f(root); c, names = pd.factorize(u, sort=True); n = len(names); X = binned(a, s, c, n, L, BIN[nm])
        t = np.r_[a, a + s]; ty = np.r_[np.ones(len(a), np.int8), np.zeros(len(a), np.int8)]; tn = np.r_[c, c].astype(np.int32)
        o = np.lexsort((ty, t))  # at equal times departures first, then arrivals
        load = np.bincount(c, weights=s, minlength=n) / L; req = np.bincount(c, minlength=n)
        np.savez(os.path.join(cache, nm + ".npz"), X=X, ten=tn[o], arrv=ty[o], load=load, req=req, L=L); np.savez(os.path.join(cache, nm + "_raw.npz"), a=a, s=s, c=c)
        p = np.sort(req)[::-1] / req.sum()
        print(nm, "tenant", n, "request", len(a), "days %.2f" % (L / DAY), "bins", X.shape[1], "top1/5/10 %.3f/%.3f/%.3f" % (p[0], p[:5].sum(), p[:10].sum()), "tenants with p99=0: %.3f" % (np.percentile(X, 99, axis=1) == 0).mean(), flush=True)


# ---------- quantities ----------
@njit(cache=True, nogil=True)
def ya(X, nodes):
    """ln(p99/mean) of each node; nan if p99 = 0."""
    M, k = nodes.shape; nb = X.shape[1]; out = np.empty(M); pos = (nb - 1) * 0.99; i0 = int(np.floor(pos)); f = pos - i0; top = nb - i0; heap = np.empty(top)
    v = np.empty(nb)
    for q in range(M):
        v[:] = 0.0
        for j in range(k):
            r = X[nodes[q, j]]
            for b in range(nb):
                v[b] += r[b]
        tot = 0.0
        # keep the `top` largest values in a min-heap
        for b in range(nb):
            x = v[b]; tot += x
            if b < top:
                c = b; heap[c] = x
                while c > 0 and heap[(c - 1) // 2] > heap[c]:
                    p = (c - 1) // 2; heap[p], heap[c] = heap[c], heap[p]; c = p
            elif x > heap[0]:
                heap[0] = x; c = 0
                while True:
                    l = 2 * c + 1
                    if l >= top: break
                    if l + 1 < top and heap[l + 1] < heap[l]: l += 1
                    if heap[l] >= heap[c]: break
                    heap[l], heap[c] = heap[c], heap[l]; c = l
        lo = heap[0]; hi = lo
        if top > 1:
            hi = heap[1] if top == 2 else min(heap[1], heap[2])
        p99 = lo + (hi - lo) * f; out[q] = np.log(p99 / (tot / nb)) if p99 > 0 else np.nan
    return out


@njit(cache=True, nogil=True)
def c99_many(ten, arrv, ptr, nd, wt, M):
    """C99 of M nodes in one sweep. ptr/nd/wt: for each tenant, the nodes that contain it and the multiplicity."""
    cur = np.zeros(M, np.int64); cap = 256; H = np.zeros((M, cap), np.int32)
    for e in range(len(ten)):
        t = ten[e]; a, b = ptr[t], ptr[t + 1]
        if a == b: continue
        if arrv[e] == 1:
            for j in range(a, b):
                q = nd[j]; c = cur[q]; w = wt[j]
                if c + w >= cap:
                    nc = max(2 * cap, c + w + 1); H2 = np.zeros((M, nc), np.int32); H2[:, :cap] = H; H = H2; cap = nc
                for z in range(1, w + 1):
                    H[q, c + z] += 1
                cur[q] = c + w
        else:
            for j in range(a, b):
                cur[nd[j]] -= wt[j]
    out = np.empty(M)
    for q in range(M):
        n = 0
        for v in range(cap): n += H[q, v]
        pos = (n - 1) * 0.99; i0 = int(np.floor(pos)); f = pos - i0; c = 0; lo = -1; hi = -1
        for v in range(cap):
            c += H[q, v]
            if lo < 0 and c > i0: lo = v
            if c > min(i0 + 1, n - 1): hi = v; break
        out[q] = lo + (hi - lo) * f
    return out


def yb(D, nodes, batch=400):
    out = []
    for i in range(0, len(nodes), batch):
        nn = nodes[i:i + batch]; M = len(nn); N = len(D["load"])
        key = np.sort((nn.astype(np.int64) * M + np.arange(M)[:, None]).ravel()); uq, w = np.unique(key, return_counts=True)
        t, q = uq // M, uq % M; ptr = np.searchsorted(t, np.arange(N + 1))
        c = c99_many(D["ten"], D["arrv"], ptr.astype(np.int64), q.astype(np.int64), w.astype(np.int64), M)
        out.append(np.log((stats.poisson.ppf(0.99, D["load"][nn].sum(axis=1)) + 1) / c))
    return np.concatenate(out)


D = None


def _init(path, met):
    global D
    if path:
        z = np.load(path); D = {k: z[k] for k in (("X",) if met == "a" else ("ten", "arrv", "load"))}; D["N"] = len(z["load"])


def val(nodes, met):
    return ya(D["X"], nodes) if met == "a" else yb(D, nodes)


def draw_pos(rng, n, k, M):
    return np.argpartition(rng.random((M, n)), k - 1, axis=1)[:, :k]


def nodes_from(rng, samp, k, M, met):
    """M nodes of k different positions in samp; nodes with p99 = 0 are redrawn. Returns (positions, y, number redrawn)."""
    pos = draw_pos(rng, len(samp), k, M); y = val(samp[pos], met); red = 0
    for _ in range(2000):
        bad = np.where(np.isnan(y))[0]
        if not len(bad): break
        red += len(bad); pos[bad] = draw_pos(rng, len(samp), k, len(bad)); y[bad] = val(samp[pos[bad]], met)
    return pos, y, red


def iid_nodes(rng, k, M, met):
    nd = rng.integers(0, D["N"], (M, k)); y = val(nd, met); red = 0
    while np.isnan(y).any():
        bad = np.where(np.isnan(y))[0]; red += len(bad); nd[bad] = rng.integers(0, D["N"], (len(bad), k)); y[bad] = val(nd[bad], met)
    return nd, y, red


def ij_var(pos, y, n):
    """Variance due to the tenant sample: infinitesimal jackknife minus Monte Carlo part. Returns (with Wager-Athey factor, without)."""
    M, k = pos.shape; yc = y - y.mean(); s2 = y.var(ddof=1)
    S = np.bincount(pos.ravel(), weights=np.repeat(yc, k), minlength=n) / M  # cov(1[i], y), because yc sums to 0
    raw = max(0.0, float((S ** 2).sum() - k * (1 - k / n) * s2 / M)); return (n - 1) / n * (n / (n - k)) ** 2 * raw, raw


def job_truth(j):
    k, M, met, seed = j; rng = np.random.default_rng(seed); nd, y, red = iid_nodes(rng, k, M, met); return nd, y, red


def job_rep(j):
    k, n, met, seed, boot = j; rng = np.random.default_rng(seed); N = D["N"]; samp = rng.integers(0, N, n); r = dict(k=k, n=n, metric=met)
    for M in (50, 400):
        pos, y, red = nodes_from(rng, samp, k, M, met); s2 = y.var(ddof=1); v, v0 = ij_var(pos, y, n)
        r.update({f"m{M}": y.mean(), f"s2_{M}": s2, f"vs{M}": v, f"vs0_{M}": v0, f"red{M}": red})
    if boot:
        b = []
        for _ in range(boot):
            b.append(nodes_from(rng, samp[rng.integers(0, n, n)], k, 100, met)[1].mean())
        r["vboot"] = max(float(np.var(b, ddof=1)) - s2 / 100 + s2 / 400, s2 / 400)
    return r


def job_indep(j):
    k, met, seed, R = j; rng = np.random.default_rng(seed); o = []
    for _ in range(R):
        y = iid_nodes(rng, k, 400, met)[1]; o.append((y.mean(), y.var(ddof=1)))
    return o


def zeta1(nd, y, N):
    """zeta_1 = Var(E[y | one tenant]) from iid nodes: tenant means of (y - theta) over all seats, minus noise."""
    k = nd.shape[1]; yc = np.repeat(y - y.mean(), k); t = nd.ravel(); c = np.bincount(t, minlength=N); ok = c > 1
    m = np.bincount(t, weights=yc, minlength=N)[ok] / c[ok]; v = np.bincount(t, weights=yc ** 2, minlength=N)[ok] / c[ok] - m ** 2
    return max(0.0, float(np.mean(m ** 2 - v / (c[ok] - 1))))


def cov_row(m, v, th, df):
    hw = stats.t.ppf(0.975, df) * np.sqrt(v); return float((np.abs(m - th) <= hw).mean())


def run(cache, out, nm, met, workers, reps):
    t0 = time.time(); path = os.path.join(cache, nm + ".npz"); N = len(np.load(path)["load"]); tag = zlib.crc32((nm + met).encode())
    RT = 100000 if met == "a" else 40000; RI = 4000 if met == "a" else 1000; B = 100 if met == "a" else 50; RB = 500 if met == "a" else 200
    rows, reprows, indrows = [], [], []
    with ProcessPoolExecutor(workers, initializer=_init, initargs=(path, met)) as ex:
        for k in KS:
            T = list(ex.map(job_truth, [(k, RT // 100, met, [SEED, tag, 1, k, i]) for i in range(100)])); nd = np.concatenate([x[0] for x in T]); y = np.concatenate([x[1] for x in T])
            th, s2p = float(y.mean()), float(y.var(ddof=1)); red = sum(x[2] for x in T) / (len(y) + sum(x[2] for x in T)); z1 = zeta1(nd, y, N)
            print(f"[{nm} {met} k={k}] theta {th:.4f} sd {s2p**.5:.4f} redrawn {red:.4f} zeta1 {z1:.5f} {time.time()-t0:.0f}s", flush=True)
            I = np.array([q for o in ex.map(job_indep, [(k, met, [SEED, tag, 2, k, i], RI // 50) for i in range(50)]) for q in o]); cI = cov_row(I[:, 0], I[:, 1] / 400, th, 399)
            indrows.append(dict(trace=nm, metric=met, k=k, M=400, reps=len(I), cover_node=cI, se=np.sqrt(cI * (1 - cI) / len(I)), var_ratio=I[:, 0].var(ddof=1) / (I[:, 1].mean() / 400), pass_93_97=bool(.93 <= cI <= .97)))
            print("   control without sharing:", indrows[-1], f"{time.time()-t0:.0f}s", flush=True)
            for n in (100, N):
                R = pd.DataFrame(list(ex.map(job_rep, [(k, n, met, [SEED, tag, 3, k, n, i], B if (n == N and i < RB) else 0) for i in range(reps)], chunksize=4))); R.insert(0, "trace", nm); reprows.append(R)
                V4 = R.m400.var(ddof=1); A = V4 - s2p / 400
                for M in (50, 400):
                    m, s2, v = R[f"m{M}"], R[f"s2_{M}"], R[f"vs{M}"]; Vt = m.var(ddof=1); c1 = cov_row(m, s2 / M, th, M - 1); c2 = cov_row(m, v + s2 / M, th, n - 1); c3 = cov_row(m, R[f"vs0_{M}"] + s2 / M, th, n - 1); se = lambda c, r=reps: np.sqrt(c * (1 - c) / r)
                    d = dict(trace=nm, metric=met, k=k, n=n, N=N, M=M, reps=reps, theta=th, sd_node=s2p ** .5, redraw=red, cover_node=c1, se_node=se(c1), cover_ij=c2, se_ij=se(c2), cover_ij_nocorr=c3, var_ratio=Vt / (s2.mean() / M), M_eq=s2p / Vt,
                             bias=m.mean() - th, ij_var_over_true=(v + s2 / M).mean() / Vt, zeta1=z1, var_theory_over_true=(k * k * z1 / n + s2p / M) / Vt, M_eq_theory=s2p / (k * k * z1 / n + s2p / M))
                    if M == 50: d["M_eq_pred50"] = s2p / (A + s2p / 50); d["pred50_err"] = d["M_eq_pred50"] / d["M_eq"] - 1
                    if M == 400 and "vboot" in R:
                        b = R[R.vboot.notna()]; d["cover_boot"] = cov_row(b.m400, b.vboot, th, n - 1); d["se_boot"] = se(d["cover_boot"], len(b)); d["boot_reps"] = len(b)
                    rows.append(d); print("   ", {a: (round(b, 3) if isinstance(b, float) else b) for a, b in d.items() if a in ("n", "M", "cover_node", "cover_ij", "cover_ij_nocorr", "cover_boot", "var_ratio", "M_eq", "M_eq_pred50", "M_eq_theory")}, f"{time.time()-t0:.0f}s", flush=True)
    r = os.path.join(out, "results"); pd.DataFrame(rows).to_csv(os.path.join(r, f"v_cov_{nm}_{met}.csv"), index=False); pd.DataFrame(indrows).to_csv(os.path.join(r, f"v_indep_{nm}_{met}.csv"), index=False)
    pd.concat(reprows).to_csv(os.path.join(r, f"v_reps_{nm}_{met}.csv.gz"), index=False); print(f"done {nm} {met} {time.time()-t0:.0f}s")


# ---------- control on an artificial population ----------
def job_synth(j):
    k, seed, mode = j; rng = np.random.default_rng(seed); o = []
    if mode == "fresh":   # a tenant gets a new series each time it enters a node
        y = np.empty(400)
        for q in range(400):
            y[q] = ya(np.exp(rng.standard_normal((k, 4000), dtype=np.float32)), np.arange(k)[None, :])[0]
        return y.mean(), y.var(ddof=1), 0.0, y[:50]
    X = np.exp(np.random.default_rng([SEED, 77]).standard_normal((200, 4000), dtype=np.float32))
    if mode == "truth":
        y = ya(X, rng.integers(0, 200, (2000, k))); return y.mean(), y.var(ddof=1), 0.0, y[:50]
    samp = rng.integers(0, 200, 200); pos = draw_pos(rng, 200, k, 400); y = ya(X, samp[pos]); return y.mean(), y.var(ddof=1), ij_var(pos, y, 200)[0], y[:50]


def synth(out, workers):
    rows = []; t0 = time.time()
    with ProcessPoolExecutor(workers) as ex:
        for k in KS:
            F = list(ex.map(job_synth, [(k, [SEED, 5, k, i], "fresh") for i in range(1000)], chunksize=8)); T = list(ex.map(job_synth, [(k, [SEED, 6, k, i], "truth") for i in range(50)])); S = list(ex.map(job_synth, [(k, [SEED, 7, k, i], "fixed") for i in range(1000)], chunksize=8))
            tf = float(np.mean([x[0] for x in F])); tt = float(np.mean([x[0] for x in T]))
            for lab, R, th in (("fresh", F, tf), ("fixed", S, tt)):
                m = np.array([x[0] for x in R]); s2 = np.array([x[1] for x in R]); v = np.array([x[2] for x in R]); c = cov_row(m, s2 / 400, th, 399)
                rows.append(dict(population=lab, k=k, reps=len(m), cover_node=c, se=np.sqrt(c * (1 - c) / len(m)), var_ratio=m.var(ddof=1) / (s2.mean() / 400), cover_ij=cov_row(m, v + s2 / 400, th, 199) if lab != "fresh" else np.nan, pass_93_97=bool(.93 <= c <= .97) if lab == "fresh" else None)); print(rows[-1], f"{time.time()-t0:.0f}s", flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(out, "results", "v_synth.csv"), index=False)


def check(cache, out):
    """Fast code against the direct formula on 24 random nodes per trace."""
    L = []; ok = True
    for nm in ("azure", "google", "globus"):
        z = np.load(os.path.join(cache, nm + ".npz")); r = np.load(os.path.join(cache, nm + "_raw.npz")); a, s, c = r["a"], r["s"], r["c"]; X = z["X"]; rng = np.random.default_rng([SEED, 9]); DD = dict(ten=z["ten"], arrv=z["arrv"], load=z["load"]); N = len(z["load"]); da = db = 0.0
        ix = [np.where(c == i)[0] for i in range(N)]
        for k in KS:
            nd = rng.integers(0, N, (12, k)); y1, y2 = ya(X, nd), yb(DD, nd)
            for q in range(12):
                g = np.concatenate([ix[t] for t in nd[q]]); aa = a[g]; ss = s[g]; o = np.argsort(aa, kind="stable"); aa = aa[o]; occ = np.arange(len(aa)) - np.searchsorted(np.sort(aa + ss[o]), aa, side="right") + 1
                db = max(db, abs(y2[q] - np.log((stats.poisson.ppf(.99, ss.sum() / float(z["L"])) + 1) / np.percentile(occ, 99))))
                v = X[nd[q]].astype(float).sum(axis=0); p = np.percentile(v, 99); da = max(da, abs(y1[q] - np.log(p / v.mean())) if p > 0 else (0 if np.isnan(y1[q]) else 9))
        # total load over bins against total service inside the window
        nb = X.shape[1]; W = nb * BIN[nm]; dl = abs(float(X.astype(float).sum()) * BIN[nm] / float(np.clip(np.minimum(a + s, W) - np.minimum(a, W), 0, None).sum()) - 1)
        good = da < 1e-6 and db < 1e-9 and dl < 1e-3; ok &= good; L.append(f"{nm}: difference (a) {da:.2e} (b) {db:.2e} total load {dl:.2e} {'PASS' if good else 'FAIL'}"); print(L[-1], flush=True)
    L.append("CHECK " + ("PASS" if ok else "FAIL")); print(L[-1]); open(os.path.join(out, "logs", "v_check.log"), "w", encoding="utf-8").write("\n".join(L) + "\n")


if __name__ == "__main__":
    c = sys.argv[1]
    if c == "prep": prep(sys.argv[2], sys.argv[3])
    elif c == "check": check(sys.argv[2], sys.argv[3])
    elif sys.argv[4] == "synth": synth(sys.argv[3], int(sys.argv[6]))
    else: run(sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5], int(sys.argv[6]), int(sys.argv[7]) if len(sys.argv) > 7 else (1000 if sys.argv[5] == "a" else 500))
