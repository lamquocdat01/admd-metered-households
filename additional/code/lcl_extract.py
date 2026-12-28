"""LCL zip -> matrices for plans/RULE_additional_analyses.md A8. python lcl_extract.py <zip> <outdir>. Reader identical to electricity/code/d2_lcl.py."""
import sys, io, queue, threading, zipfile, zlib, inflate64, time, numpy as np, pandas as pd, pyarrow as pa, pyarrow.csv as pc, pyarrow.compute as C
t0 = time.time(); z = zipfile.ZipFile(sys.argv[1]); I = z.infolist()[0]; fh = open(sys.argv[1], "rb"); fh.seek(I.header_offset); h = fh.read(30); fh.seek(int.from_bytes(h[26:28], "little") + int.from_bytes(h[28:30], "little"), 1)
class R(io.RawIOBase):
    def __init__(s): s.q = queue.Queue(8); s.b = b""; s.crc = 0; threading.Thread(target=s.w, daemon=True).start()
    def w(s):
        x = inflate64.Inflater(); left = I.compress_size
        while left:
            c = fh.read(min(1 << 22, left)); left -= len(c); o = x.inflate(c); s.crc = zlib.crc32(o, s.crc)
            if o: s.q.put(o)
        s.q.put(None)
    def readable(s): return True
    def readinto(s, m):
        if s.b == b"":
            s.b = s.q.get()
            if s.b is None: s.b = b""; s.q.put(None); return 0
            s.b = memoryview(s.b)
        n = min(len(m), len(s.b)); m[:n] = s.b[:n]; s.b = s.b[n:] if n < len(s.b) else b""; return n
rr = R(); W = {"w1314": ("2013-11-30", "2014-03-01", "2014-02-28 00:00"), "w1213": ("2012-11-30", "2013-03-01", "2013-02-28 00:00")}; K = {w: [] for w in W}
r = pc.open_csv(io.BufferedReader(rr, 1 << 22), read_options=pc.ReadOptions(block_size=1 << 26, column_names=["id", "tar", "dt", "v"], skip_rows=1), convert_options=pc.ConvertOptions(column_types={c: pa.string() for c in ("id", "tar", "dt", "v")}))
for b in r:
    for w, (a, e, _) in W.items():
        s = b.filter(C.and_(C.greater_equal(b["dt"], a), C.less(b["dt"], e)))
        if len(s): K[w].append(pa.Table.from_batches([s]))
print("CRC", "ok" if rr.crc == I.CRC else "BAD", f"{time.time()-t0:.0f}s", flush=True); assert rr.crc == I.CRC
for w in W:
    d = pa.concat_tables(K.pop(w)).to_pandas(); d["dt"] = pd.to_datetime(d.dt.str[:19]); d["v"] = pd.to_numeric(d.v.str.strip(), errors="coerce"); d = d[d.dt.dt.second.eq(0) & d.dt.dt.minute.isin([0, 30]) & d.v.notna()].drop_duplicates(["id", "dt"])
    ix = pd.date_range(end=W[w][2], periods=4320, freq="30min"); tar = d.groupby("id").tar.first(); p = d.pivot(index="id", columns="dt", values="v").reindex(columns=ix); std = tar.reindex(p.index) == "Std"; m = std & (p.isna().sum(axis=1) <= 43)
    Y = p[m].interpolate(axis=1, limit_direction="both"); A = Y.to_numpy(np.float32); H = A.reshape(len(A), 2160, 2).sum(2); pos = H.sum(1) > 0; ok = pos & (H.max(1) <= 15); u = Y.index.to_numpy(str)
    print(w, ix[0], ix[-1], "households", len(p), "Std & <=1% missing", len(A), "sum>0", pos.sum(), "peak<=15", ok.sum(), flush=True)
    np.savez(f"{sys.argv[2]}/{w}_hour.npz", X=H[ok], user=u[ok]); np.savez(f"{sys.argv[2]}/{w}_hour_nofilter.npz", X=H[pos], user=u[pos]); np.savez(f"{sys.argv[2]}/{w}_half.npz", X=A[ok] * 2, user=u[ok])  # half-hour kWh x2 = kW
print("DONE", f"{time.time()-t0:.0f}s")
