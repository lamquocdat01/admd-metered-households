"""GoiEner raw.tzst -> two winters (2020-21, 2021-22). d1_goiener.py <raw.tzst> <metadata.csv> <out.npz>
Writes hourly matrices only. Winter 2020-21 goes to a separate file and was not analyzed."""
import sys, tarfile, time, numpy as np, pandas as pd, zstandard, io
t0 = time.time(); m = pd.read_csv(sys.argv[2], dtype={"cnae": str})
ok = m[(m.contracted_tariff == "2.0TD") & m.cnae.fillna("").str.startswith("98") & (m.missing_samples_pct < 2)]; print("metadata", len(m), "2.0TD, code 98, missing<2%", len(ok), "duplicate users", ok.user.duplicated().sum(), flush=True); S = set(ok.user)
W = {y: (np.datetime64(f"{y}-12-01T01"), 2160) for y in (2020, 2021)}; X = {y: [] for y in W}; U = {y: [] for y in W}; why = {y: dict(missing=0, duplicate=0) for y in W}; seen = 0
f = zstandard.ZstdDecompressor().stream_reader(open(sys.argv[1], "rb"), read_size=1 << 20)
T = tarfile.open(fileobj=f, mode="r|")
for e in T:
    if not e.isfile(): continue
    u = e.name.split("/")[-1][:-4]
    if u not in S: continue
    seen += 1; L = T.extractfile(e).read().decode().split("\n")
    for y, (a, n) in W.items():
        lo = str(a).replace("T", " ") + ":00:00"; hi = str(a + np.timedelta64(n - 1, "h")).replace("T", " ") + ":00:00"
        r = [q.split(",") for q in L if lo <= q[:19] <= hi]
        d = {q[0]: q[1] for q in r}
        if len(r) != len(d): why[y]["duplicate"] += 1
        if len(d) != n or any(v.strip() in ("", "NA", "NaN") for v in d.values()): why[y]["missing"] += 1; continue
        X[y].append(np.array([d[k] for k in sorted(d)], np.float32)); U[y].append(u)
    if seen % 4000 == 0: print(seen, f"{time.time()-t0:.0f}s", flush=True)
for y in W:
    np.savez(sys.argv[3].replace(".npz", f"_{y}.npz"), X=np.array(X[y], np.float32), user=np.array(U[y])); print(y, "complete 2160 hours:", len(X[y]), why[y], flush=True)
print("read", seen, "done", f"{time.time()-t0:.0f}s")
