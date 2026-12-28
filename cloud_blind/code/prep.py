"""Builds the caches. python -I prep.py check | ibmweek <k> <pickle> | ibmmerge | ali
IBM pickles are read with a restricted unpickler (numpy/pandas classes only). Prints numbers of records and sources only, never loads."""
import sys, os, json, time
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); sys.dont_write_bytecode = True
import numpy as np, pandas as pd
from core import *
DAY = 86400.0; T0 = {"m": 17994.129}; TMP = P2C + "/weeks"; WA = 300.0


def sparse(A):
    r, c = np.nonzero(A); return np.searchsorted(r, np.arange(len(A) + 1)).astype(np.int64), c.astype(np.int32), A[r, c].astype(np.int32)


def blocks(V, B=4096): return np.stack([(V[:, i:i + B] != 0).any(axis=1) for i in range(0, V.shape[1], B)], axis=1)


def save(nm, **k):
    for f, x in k.items(): np.save(f"{P2C}/{nm}_{f}.npy", x)


def ibmweek(k, path):
    """One row per application. (a): fractional part and difference array on the 5-minute grid. (b): 1-second grid, weeks 1 and 9 only."""
    import safe_unpickle as su
    os.makedirs(TMP, exist_ok=True); d = su.load(path); main = k <= 8; t0 = T0["m"] if main else json.load(open(TMP + "/t9.json"))["t9"] if k == 10 else None
    if k == 9: t0 = min(float(np.min(x)) for x in d.InvocationTimes if len(x)); json.dump({"t9": t0}, open(TMP + "/t9.json", "w"))
    L = (56 if main else 10) * DAY; nb = int(L // WA); n = len(d); Pa = np.zeros((n, nb)); Fu = np.zeros((n, nb + 1), np.int64); req = np.zeros(n, np.int64); drop = late = 0
    sec = k in (1, 9); SB = 604800; ld = np.zeros(n)
    if sec: V = np.lib.format.open_memmap(f"{TMP}/V{k}.npy", mode="w+", dtype=np.float32, shape=(n, SB)); A = np.zeros((n, SB), np.uint32); rb = np.zeros(n, np.int64)
    for i in range(n):
        a = np.asarray(d.InvocationTimes.iat[i], float) - t0; s = np.asarray(d.TotalExecTimes.iat[i], float) / 1e3; assert len(a) == len(s)
        ok = np.isfinite(a) & np.isfinite(s) & (s > 0); drop += int((~ok).sum()); late += int((ok & (a >= L)).sum()); ok &= (a >= 0) & (a < L); a, s = a[ok], s[ok]; req[i] = len(a); addbins(a, s, WA, nb, Pa[i], Fu[i])
        if sec:
            m = a < SB; a, s = a[m], s[m]; p = np.zeros(SB); f = np.zeros(SB + 1, np.int64); addbins(a, s, 1.0, SB, p, f); V[i] = toX(p, f, 1.0); A[i] = np.bincount(a.astype(np.int64), minlength=SB); ld[i] = s.sum() / SB; rb[i] = len(a)
    if sec: V.flush(); np.save(f"{TMP}/A{k}.npy", A); np.savez(f"{TMP}/b{k}.npz", load=ld, req=rb)
    np.savez(f"{TMP}/a{k}.npz", part=Pa, full=Fu, req=req); d[["NamespaceHash", "AppHash"]].astype(str).to_csv(f"{TMP}/id{k}.csv", index=False)
    print(dict(week=k, rows=n, namespace=int(d.NamespaceHash.nunique()), records=int(req.sum()), dropped_invalid_times=drop, dropped_outside_window=late), flush=True)


def merge_a(nm, weeks, keys, L):
    ids = {k: pd.read_csv(f"{TMP}/id{k}.csv") for k in weeks}; key = {k: ids[k][keys].agg("|".join, axis=1) for k in weeks}; names = sorted(set().union(*key.values())); ix = {x: i for i, x in enumerate(names)}; nb = int(L * DAY // WA); Pa = np.zeros((len(names), nb)); Fu = np.zeros((len(names), nb + 1), np.int64); rq = np.zeros(len(names), np.int64)
    for k in weeks:
        z = np.load(f"{TMP}/a{k}.npz"); j = key[k].map(ix).to_numpy(); np.add.at(Pa, j, z["part"]); np.add.at(Fu, j, z["full"]); np.add.at(rq, j, z["req"])
    X = np.stack([toX(Pa[i], Fu[i], WA) for i in range(len(names))]).astype(np.float32); X[X < 1e-7] = 0; X = X[rq > 0]; save(nm, X=X); print(nm, "a", X.shape, "records", int(rq.sum()), flush=True); return X.sum(axis=1, dtype=float)


def merge_b(nm, k, keys):
    key = pd.read_csv(f"{TMP}/id{k}.csv")[keys].agg("|".join, axis=1); g, names = pd.factorize(key, sort=True); z = np.load(f"{TMP}/b{k}.npz"); V = np.load(f"{TMP}/V{k}.npy", mmap_mode="r"); A = np.load(f"{TMP}/A{k}.npy", mmap_mode="r")
    rq = np.bincount(g, weights=z["req"]); keep = np.where(rq > 0)[0]; n = len(keep); W = np.zeros((n, V.shape[1]), np.float32); C = np.zeros((n, V.shape[1]), np.int64)
    for i, t in enumerate(keep): r = np.where(g == t)[0]; W[i] = V[r].sum(axis=0, dtype=float); C[i] = A[r].sum(axis=0)
    p, c, q = sparse(C); ld = np.bincount(g, weights=z["load"])[keep]; save(nm, V=W, nz=blocks(W), ptr=p, sec=c, cnt=q, load=ld); print(nm, "b", W.shape, "records", int(rq.sum()), flush=True); return ld


def drop_a(nm, new, j): save(new, X=np.delete(np.load(f"{P2C}/{nm}_X.npy"), j, axis=0))


def ibmmerge():
    NS, AP = ["NamespaceHash"], ["NamespaceHash", "AppHash"]; W = range(1, 9)
    ta = merge_a("ibm", W, NS, 56); drop_a("ibm", "ibmtop", int(np.argmax(ta))); merge_a("ibmapp", W, AP, 56); merge_a("ibm910", (9, 10), NS, 10)
    lb = merge_b("ibm", 1, NS); merge_b("ibmapp", 1, AP); merge_b("ibm910", 9, NS); j = int(np.argmax(lb)); f = lambda x: np.load(f"{P2C}/ibm_{x}.npy")
    p = f("ptr"); m = np.ones(p[-1], bool); m[p[j]:p[j + 1]] = False; d = np.diff(p); save("ibmtop", V=np.delete(f("V"), j, 0), nz=np.delete(f("nz"), j, 0), load=np.delete(lb, j), sec=f("sec")[m], cnt=f("cnt")[m], ptr=np.r_[0, np.cumsum(np.delete(d, j))])


def events(nm, a, s, c, L):
    """R as in cloud_seen/code/v_fast.prep: at equal times departures come before arrivals; simultaneous arrivals keep file order."""
    n = int(c.max()) + 1; t = np.r_[a, a + s]; ar = np.r_[np.ones(len(a), np.int8), np.zeros(len(a), np.int8)]; tn = np.r_[c, c]; o = np.lexsort((ar, t)); ten, ar = tn[o], ar[o]; E = np.where(ar == 1)[0]; q = np.argsort(ten[E], kind="stable")
    R = np.lib.format.open_memmap(f"{P2C}/{nm}_R.npy", mode="w+", dtype=np.uint16, shape=(n, len(E))); sg = np.where(ar == 1, 1, -1).astype(np.int32)
    for j in range(n):
        d = np.where(ten == j, sg, 0); r = (np.cumsum(d) - d)[E][q]; assert r.min() >= 0 and r.max() < 65535; R[j] = r
    R.flush(); save(nm, ptr=np.searchsorted(ten[E][q], np.arange(n + 1)), load=np.bincount(c, weights=s, minlength=n) / L)


def binX(a, s, c, w, nb):
    n = int(c.max()) + 1; Pa = np.zeros((n, nb)); Fu = np.zeros((n, nb + 1), np.int64)
    for i in range(n): m = c == i; addbins(a[m], s[m], w, nb, Pa[i], Fu[i])
    X = np.stack([toX(Pa[i], Fu[i], w) for i in range(n)]).astype(np.float32); X[X < 1e-7] = 0; return X


def ali():
    D = DATA + "/alibaba_gpu2020"; cols = open(D + "/data_pai_job_table.header").read().strip().split(","); d = pd.read_csv(D + "/job_table/pai_job_table.csv", header=None, names=cols, dtype={x: str for x in ("job_name", "inst_id", "user", "status")})
    d["t"] = d.start_time - d.start_time.min() - 7 * DAY; L = 49 * DAY; base = d.user.notna() & (d.end_time > d.start_time) & (d.t >= 0) & (d.t < L)
    for nm, m in (("ali", base & (d.status == "Terminated")), ("aliall", base)):
        x = d[m]; c, names = pd.factorize(x.user, sort=True); a = x.t.to_numpy(); s = (x.end_time - x.start_time).to_numpy(); X = binX(a, s, c, WA, int(L // WA)); save(nm, X=X); events(nm, a, s, c, L); print(nm, "sources", len(names), "job", len(x), X.shape, flush=True)
        if nm == "ali":
            j = int(np.argmax(np.bincount(c, weights=s))); k = c != j; c2 = np.where(c > j, c - 1, c)[k]; drop_a("ali", "alitop", j); events("alitop", a[k], s[k], c2, L)


def check():
    """Cache code and grid kernel against the direct formula, on previously seen traces ONLY."""
    ok = True
    for nm, w in (("azure", 300.0), ("google", 300.0), ("globus", 1800.0)):
        z = np.load(f"{P0B}/{nm}.npz"); r = np.load(f"{P0B}/{nm}_raw.npz"); X = binX(r["a"], r["s"], r["c"], w, z["X"].shape[1]); e = np.abs(X - z["X"]).max() / z["X"].max(); g = e < 1e-5; ok &= g; print(nm, "relative difference in X", f"{e:.1e}", "PASS" if g else "FAIL", flush=True)
    r = np.load(f"{P0B}/google_raw.npz"); events("chk", r["a"], r["s"], r["c"], float(np.load(f"{P0B}/google.npz")["L"])); g = np.array_equal(np.load(f"{P2C}/chk_R.npy", mmap_mode="r"), np.load(f"{P0B}/google_R.npy", mmap_mode="r")); ok &= g; print("R google equal to cloud_seen", g, flush=True)
    r = np.load(f"{P0B}/azure_raw.npz"); a, s, c = r["a"], r["s"], r["c"]; m = a < 604800; a, s, c = a[m], s[m], np.unique(c[m], return_inverse=True)[1]; n = c.max() + 1; V = np.zeros((n, 604800), np.float32); A = np.zeros((n, 604800), np.int64)
    for i in range(n): m = c == i; p = np.zeros(604800); f = np.zeros(604801, np.int64); addbins(a[m], s[m], 1.0, 604800, p, f); V[i] = toX(p, f, 1.0); A[i] = np.bincount(a[m].astype(int), minlength=604800)
    p, sc, ct = sparse(A); nz = blocks(V); rng = np.random.default_rng(1); mx = 0; c99_grid(V, nz, p, sc, ct, rng.integers(0, n, (2, 8)))
    for k in (8, 32):
        nd = rng.integers(0, n, (40, k)); t = time.time(); y = c99_grid(V, nz, p, sc, ct, nd); dt = (time.time() - t) / 40 * 1e3
        for q in range(40): v = V[nd[q]].astype(float).sum(0); g = A[nd[q]].sum(0); o = np.argsort(v); cw = np.cumsum(g[o]); mx = max(mx, abs(np.log((v[o[np.searchsorted(cw, .99 * cw[-1])]] + 1) / y[q])))
        print("grid k", k, f"{dt:.2f} ms/node, max difference of ln {mx:.1e}", flush=True)
    ok &= mx < 1e-5; [os.remove(f"{P2C}/chk_{x}.npy") for x in ("R", "ptr", "load")]; print("CHECK", "PASS" if ok else "FAIL")


if __name__ == "__main__":
    m = sys.argv[1]; {"check": check, "ibmmerge": ibmmerge, "ali": ali}[m]() if m != "ibmweek" else ibmweek(int(sys.argv[2]), sys.argv[3])
