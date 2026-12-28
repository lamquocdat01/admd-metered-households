"""LCL-FullData.zip (Deflate64) -> hourly matrix, rules in plans/PLAN_electricity.md (supplement). d2_lcl.py <zip> <out.npz>. Counts households and missing slots only; prints no load."""
import sys, io, queue, threading, zipfile, zlib, inflate64, time, numpy as np, pandas as pd, pyarrow as pa, pyarrow.csv as pc
t0 = time.time(); z = zipfile.ZipFile(sys.argv[1]); I = z.infolist()[0]; fh = open(sys.argv[1], "rb"); fh.seek(I.header_offset); h = fh.read(30); fh.seek(int.from_bytes(h[26:28], "little") + int.from_bytes(h[28:30], "little"), 1)
class R(io.RawIOBase):
    """Reads the Deflate64 stream in its own thread."""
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
rr = R()
r = pc.open_csv(io.BufferedReader(rr, 1 << 22), read_options=pc.ReadOptions(block_size=1 << 26, column_names=["id", "tar", "dt", "v"], skip_rows=1), convert_options=pc.ConvertOptions(column_types={c: pa.string() for c in ("id", "tar", "dt", "v")}))
K = []; n = 0
import pyarrow.compute as C
for b in r:
    n += len(b); m = C.greater_equal(b["dt"], "2013-11-25"); b = b.filter(m)
    if len(b): K.append(pa.Table.from_batches([b]))
d = pa.concat_tables(K).to_pandas(); print("rows", n, "kept from 2013-11-25", len(d), f"{time.time()-t0:.0f}s", flush=True)
print("CRC", "ok" if rr.crc == I.CRC else "BAD"); d["dt"] = pd.to_datetime(d.dt.str[:19]); d["v"] = pd.to_numeric(d.v.str.strip(), errors="coerce"); print("households", d.id.nunique(), "Null", d.v.isna().sum(), "latest time stamp", d.dt.max())
g = d.dt.dt.second.eq(0) & d.dt.dt.minute.isin([0, 30]); print("time stamps off grid", (~g).sum()); d = d[g & d.v.notna()]; a = len(d); d = d.drop_duplicates(); print("exact duplicates", a - len(d), "same time stamp, different value", d.duplicated(["id", "dt"]).sum()); d = d.drop_duplicates(["id", "dt"])
end = d.dt.max(); ix = pd.date_range(end=end, periods=4320, freq="30min"); print("window", ix[0], "->", ix[-1]); tar = d.groupby("id").tar.first(); w = d[d.dt >= ix[0]].pivot(index="id", columns="dt", values="v").reindex(columns=ix); mis = w.isna().sum(axis=1); std = tar.reindex(w.index) == "Std"
print("households by tariff", std.value_counts().to_dict(), "| no missing slot:", (mis == 0).sum(), "| <=1%:", (mis <= 43).sum())
for step, m in (("A", std & (mis == 0)), ("B", mis == 0), ("C", std & (mis <= 43)), ("D", mis <= 43)):
    Y = w[m]; Y = Y.interpolate(axis=1, limit_direction="both") if step in "CD" else Y; H = Y.to_numpy(np.float32).reshape(len(Y), 2160, 2).sum(2); ok = (H.max(1) <= 15) & (H.sum(1) > 0); print("step", step, "before peak filter", len(Y), "after", ok.sum(), flush=True)
    if ok.sum() >= 3000: np.savez(sys.argv[2], X=H[ok], user=Y.index.to_numpy(str)[ok]); print("CHOSEN step", step, "N =", ok.sum()); break
else: print("FEWER THAN 3000 -> fallback (ii)")
print(f"{time.time()-t0:.0f}s")
