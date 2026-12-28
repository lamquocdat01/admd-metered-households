"""Core of the blind cloud test: quantities, drawing of nodes, three intervals. Definitions: plans/PLAN_cloud_blind_test.md, sections 5-6.
Random numbers are drawn in the same order as in cloud_seen/code/v_coverage.py, so that a run with the old seed can be compared replicate by replicate."""
import os, zlib, numpy as np
from numba import njit
from scipy import stats
DATA = os.environ.get("ADMD_DATA", "data"); P0B = DATA + "/cloud_seen/cache"; P2C = DATA + "/cloud_blind/cache"
OLD = ("azure", "globus", "google")


# ---------- requests to bins ----------
@njit(cache=True)
def addbins(a, s, w, nb, part, full):
    """Busy time in each bin. part: fractional part (seconds); full: difference array of fully covered bins (integers, no accumulated error)."""
    for q in range(len(a)):
        x = a[q]; y = x + s[q]; i = int(x // w); j = int(y // w)
        if i >= nb: continue
        if i == j: part[i] += y - x; continue
        part[i] += (i + 1) * w - x
        if j < nb: part[j] += y - j * w
        full[i + 1] += 1; full[min(j, nb)] -= 1


def toX(part, full, w): return (part + w * np.cumsum(full[:-1])) / w


# ---------- (a) ----------
@njit(cache=True, nogil=True)
def ya(X, nodes):
    M, k = nodes.shape; nb = X.shape[1]; out = np.empty(M); pos = (nb - 1) * 0.99; i0 = int(np.floor(pos)); f = pos - i0; v = np.empty(nb)
    top = nb - i0; h = np.empty(top)
    for q in range(M):
        v[:] = 0.0
        for j in range(k):
            r = X[nodes[q, j]]
            for b in range(nb): v[b] += r[b]
        tot = 0.0; h[:] = -1.0
        for b in range(nb):
            x = v[b]; tot += x
            if x > h[0]:
                c = 0
                while True:
                    l = 2 * c + 1
                    if l >= top: break
                    if l + 1 < top and h[l + 1] < h[l]: l += 1
                    if h[l] >= x: break
                    h[c] = h[l]; c = l
                h[c] = x
        lo = h[0]; hi = lo if top == 1 else (h[1] if top == 2 else min(h[1], h[2]))
        p = lo + (hi - lo) * f; out[q] = np.log(p / (tot / nb)) if p > 0 else np.nan
    return out


# ---------- (b) event by event ----------
@njit(cache=True, nogil=True)
def uniq(nd, u, w):
    nd = np.sort(nd); m = 0
    for x in nd:
        if m and u[m - 1] == x: w[m - 1] += 1
        else: u[m] = x; w[m] = 1; m += 1
    return m


@njit(cache=True, nogil=True)
def addto(b, r, w):
    for t in range(min(len(b), len(r))): b[t] += w * np.int32(r[t])


@njit(cache=True, nogil=True)
def c99_event(R, ptr, nodes):
    """R[j, e] = number of requests of source j running just before arrival e; columns are ordered in blocks by source. p99 by linear interpolation of R + z."""
    M, k = nodes.shape; out = np.empty(M); B = 4096; buf = np.empty(B, np.int32); H = np.zeros(1 << 16, np.int64); u = np.empty(k, np.int64); w = np.empty(k, np.int32)
    for q in range(M):
        m = uniq(nodes[q], u, w); n = 0; top = 0
        for i in range(m):
            a, b = ptr[u[i]], ptr[u[i] + 1]
            for s in range(a, b, B):
                e = min(s + B, b); bb = buf[:e - s]; bb[:] = 0
                for j in range(m): addto(bb, R[u[j], s:e], w[j])
                mx = bb.max() + w[i]; top = max(top, mx)
                if mx >= len(H): H2 = np.zeros(2 * mx, np.int64); H2[:len(H)] = H; H = H2
                for t in range(e - s):
                    for z in range(1, w[i] + 1): H[buf[t] + z] += 1
            n += (b - a) * w[i]
        pos = (n - 1) * 0.99; i0 = int(np.floor(pos)); f = pos - i0; c = 0; lo = -1; hi = -1
        for x in range(top + 1):
            c += H[x]
            if lo < 0 and c > i0: lo = x
            if hi < 0 and c > min(i0 + 1, n - 1): hi = x
            H[x] = 0
        out[q] = lo + (hi - lo) * f
    return out


# ---------- (b) 1-second grid ----------
@njit(cache=True, nogil=True, fastmath=True)
def addf(v, r, w):
    for t in range(min(len(v), len(r))): v[t] += w * r[t]


@njit(cache=True, nogil=True)
def c99_grid(V, nz, ptr, sec, cnt, nodes):
    """V[j, t]: mean load of source j in second t. nz[j, b]: block b of 4,096 seconds has non-zero load. (sec, cnt)[ptr]: arrivals per second, sparse.
    Returns the 99th percentile (smallest value with cumulative weight >= 99%) of load + 1, weighted by the number of arrivals."""
    M, k = nodes.shape; T = V.shape[1]; B = 4096; out = np.empty(M); v = np.empty(T, np.float32); u = np.empty(k, np.int64); w = np.empty(k, np.int32); NB = 8192; H = np.zeros(NB + 1)
    for q in range(M):
        m = uniq(nodes[q], u, w); v[:] = 0
        for b in range(nz.shape[1]):
            s = b * B; e = min(s + B, T)
            for j in range(m):
                if nz[u[j], b]: addf(v[s:e], V[u[j], s:e], w[j])
        hi = np.float64(v.max()); sc = NB / hi if hi > 0 else 0.0; H[:] = 0; W = 0.0
        for j in range(m):
            for x in range(ptr[u[j]], ptr[u[j] + 1]):
                g = w[j] * cnt[x]; H[int(v[sec[x]] * sc)] += g; W += g
        need = 0.99 * W; c = 0.0; b = 0
        while c + H[b] < need: c += H[b]; b += 1
        n = 0
        for j in range(m):
            for x in range(ptr[u[j]], ptr[u[j] + 1]):
                if int(v[sec[x]] * sc) == b: n += 1
        z = np.empty(n, np.float32); g = np.empty(n); n = 0
        for j in range(m):
            for x in range(ptr[u[j]], ptr[u[j] + 1]):
                if int(v[sec[x]] * sc) == b: z[n] = v[sec[x]]; g[n] = w[j] * cnt[x]; n += 1
        o = np.argsort(z); i = 0
        while i < n - 1 and c + g[o[i]] < need: c += g[o[i]]; i += 1
        out[q] = np.float64(z[o[i]]) + 1
    return out


# ---------- loading ----------
class Pop:
    """One population of sources and one quantity. sub: use only the sources with these indices."""
    def __init__(s, nm, met, sub=None):
        s.nm, s.met = nm, met; d = P0B if nm in OLD else P2C; mm = lambda f: np.load(f"{d}/{nm}_{f}.npy", mmap_mode="r")
        if met == "a":
            s.X = np.load(f"{d}/{nm}.npz")["X"] if nm in OLD else np.array(mm("X")); s.N0 = len(s.X)
        else:
            s.load = np.load(f"{d}/{nm}.npz")["load"] if nm in OLD else np.array(mm("load")); s.N0 = len(s.load); s.ptr = np.array(mm("ptr"))
            s.grid = os.path.exists(f"{d}/{nm}_V.npy")
            if s.grid: s.V, s.nz, s.sec, s.cnt = mm("V"), np.array(mm("nz")), np.array(mm("sec")), np.array(mm("cnt"))
            else: s.R = mm("R")
        s.sub = None if sub is None else np.asarray(sub); s.N = s.N0 if sub is None else len(sub)

    def y(s, nodes):
        nd = np.asarray(nodes if s.sub is None else s.sub[nodes], np.int64)
        if s.met == "a": return ya(s.X, nd)
        c = c99_grid(s.V, s.nz, s.ptr, s.sec, s.cnt, nd) if s.grid else c99_event(s.R, s.ptr, nd)
        return np.log((stats.poisson.ppf(0.99, s.load[nd].sum(axis=1)) + 1) / c)


# ---------- drawing nodes ----------
def pos_draw(rng, n, k, M): return np.argpartition(rng.random((M, n)), k - 1, axis=1)[:, :k]


def nodes_from(P, rng, samp, k, M):
    pos = pos_draw(rng, len(samp), k, M); y = P.y(samp[pos]); red = 0
    for _ in range(2000):
        bad = np.where(np.isnan(y))[0]
        if not len(bad): return pos, y, red
        red += len(bad); pos[bad] = pos_draw(rng, len(samp), k, len(bad)); y[bad] = P.y(samp[pos[bad]])
    raise RuntimeError("nodes with p99 = 0 left after 2,000 redraws")


def iid_nodes(P, rng, k, M):
    nd = rng.integers(0, P.N, (M, k)); y = P.y(nd); red = 0
    while np.isnan(y).any():
        bad = np.where(np.isnan(y))[0]; red += len(bad); nd[bad] = rng.integers(0, P.N, (len(bad), k)); y[bad] = P.y(nd[bad])
    return nd, y, red


# ---------- variance ----------
def ij(pos, y, n):
    M, k = pos.shape; s2 = y.var(ddof=1); c = np.bincount(pos.ravel(), weights=np.repeat(y - y.mean(), k), minlength=n) / M
    raw = max(0.0, float((c ** 2).sum() - k * (1 - k / n) * s2 / M)); return (n - 1) / n * (n / (n - k)) ** 2 * raw


def zeta1(nd, y, N):
    k = nd.shape[1]; yc = np.repeat(y - y.mean(), k); t = nd.ravel(); c = np.bincount(t, minlength=N); ok = c > 1
    m = np.bincount(t, weights=yc, minlength=N)[ok] / c[ok]; v = np.bincount(t, weights=yc ** 2, minlength=N)[ok] / c[ok] - m ** 2
    return max(0.0, float(np.mean(m ** 2 - v / (c[ok] - 1))))


def cover(m, v, th, df): return float((np.abs(m - th) <= stats.t.ppf(0.975, df) * np.sqrt(v)).mean())
def se(p, r): return float(np.sqrt(p * (1 - p) / r))
def tag(nm, met): return zlib.crc32((nm + met).encode())
