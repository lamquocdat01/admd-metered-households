"""Fast version of C99 (quantity b), same definition as v_coverage.yb. R[j, e] = number of requests of tenant j running just before arrival e
(columns in blocks by the tenant of the arrival). Busy slots of a node at e = sum_j w_j R[j, e] + z, z = 1..w_i.
  python v_fast.py prep <cache> | check <cache> <cloud_seen dir> | run <cache> <cloud_seen dir> <trace> <workers>"""
import sys, os, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import v_coverage as v
from numba import njit
from scipy import stats


def prep(cache):
    for nm in ("google", "azure", "globus"):
        z = np.load(os.path.join(cache, nm + ".npz")); ten, arr, N = z["ten"], z["arrv"], len(z["load"]); A = np.where(arr == 1)[0]; ta = ten[A]; o = np.argsort(ta, kind="stable"); ptr = np.searchsorted(ta[o], np.arange(N + 1)); mx = 0
        F = np.lib.format.open_memmap(os.path.join(cache, nm + "_R.npy"), mode="w+", dtype=np.int32 if nm == "x" else np.uint16, shape=(N, len(A)))
        for j in range(N):
            d = np.where(ten == j, np.where(arr == 1, 1, -1), 0); r = (np.cumsum(d) - d)[A][o]; mx = max(mx, int(r.max())); assert r.min() >= 0 and mx < 65535; F[j] = r
        F.flush(); np.save(os.path.join(cache, nm + "_ptr.npy"), ptr); print(nm, F.shape, "max", mx, "MB", F.nbytes >> 20, flush=True)


@njit(nogil=True)
def add(b, r, w):
    for t in range(min(len(b), len(r))): b[t] += w * np.int32(r[t])


@njit(nogil=True)
def c99(R, ptr, nodes):
    M, k = nodes.shape; out = np.empty(M); B = 4096; buf = np.empty(B, np.int32); H = np.zeros(1 << 16, np.int64)
    for q in range(M):
        nd = np.sort(nodes[q]); u = np.empty(k, np.int64); w = np.empty(k, np.int32); m = 0
        for x in nd:
            if m and u[m - 1] == x: w[m - 1] += 1
            else: u[m] = x; w[m] = 1; m += 1
        n = 0; top = 0
        for i in range(m):
            a, b = ptr[u[i]], ptr[u[i] + 1]
            for s in range(a, b, B):
                e = min(s + B, b); L = e - s
                bb = buf[:L]; bb[:] = 0
                for j in range(m):
                    add(bb, R[u[j], s:e], w[j])
                mx = 0
                mx = bb.max()
                mx += w[i]; top = max(top, mx)
                if mx >= len(H): H2 = np.zeros(2 * mx, np.int64); H2[:len(H)] = H; H = H2
                for t in range(L):
                    for zz in range(1, w[i] + 1): H[buf[t] + zz] += 1
            n += (b - a) * w[i]
        pos = (n - 1) * 0.99; i0 = int(np.floor(pos)); f = pos - i0; c = 0; lo = -1; hi = -1
        for x in range(top + 1):
            c += H[x]
            if lo < 0 and c > i0: lo = x
            if hi < 0 and c > min(i0 + 1, n - 1): hi = x
            H[x] = 0
        out[q] = lo + (hi - lo) * f
    return out


def yb(D, nodes, batch=0):
    return np.log((stats.poisson.ppf(0.99, D["load"][nodes].sum(axis=1)) + 1) / c99(D["R"], D["ptr"], np.asarray(nodes, np.int64)))


def _init(path, met):
    z = np.load(path); v.D = dict(load=z["load"], N=len(z["load"]), R=np.load(path[:-4] + "_R.npy", mmap_mode="r"), ptr=np.load(path[:-4] + "_ptr.npy")); v.yb = yb


if __name__ == "__main__":
    if sys.argv[1] == "prep": prep(sys.argv[2])
    elif sys.argv[1] == "check":
        old = v.yb; L = []
        for nm in ("google", "azure", "globus"):
            p = os.path.join(sys.argv[2], nm + ".npz"); z = np.load(p); D = {k: z[k] for k in ("ten", "arrv", "load")}; _init(p, "b"); r = np.random.default_rng(3); yb(v.D, r.integers(0, v.D["N"], (2, 8)))
            for k in v.KS:
                nd = r.integers(0, v.D["N"], (150, k)); t = time.time(); y = yb(v.D, nd); d = (time.time() - t) / 150 * 1e3; g = abs(y - old(D, nd, 150)).max(); L.append(f"{nm} k={k} max diff {g:.1e} | {d:.2f} ms/node | {'PASS' if g < 1e-12 else 'FAIL'}"); print(L[-1], flush=True)
        open(os.path.join(sys.argv[3], "logs", "v_fast_check.log"), "w").write("\n".join(L) + "\n")
    else:
        v._init = _init; v.run(sys.argv[2], sys.argv[3], sys.argv[4], "b", int(sys.argv[5]), 500)
