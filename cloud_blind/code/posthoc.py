"""Post hoc description, written after the main results were seen and not in the plan: direction of the misses of the jackknife interval."""
import os, sys, json, numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from core import Pop
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + "/results"; o = []
for t in ("ali", "ibm"):
    for me in "ab":
        T = json.load(open(f"{R}/truth_{t}_{me}.json")); d = pd.read_csv(f"{R}/reps_main_{t}_{me}.csv.gz")
        for (k, n), x in d.groupby(["k", "n"]):
            th = T[str(k)]["theta"]; V = x.vs400 + x.s2_400 / 400; h = stats.t.ppf(.975, n - 1) * np.sqrt(V); e = x.m400 - th
            o.append(dict(trace=t, metric=me, k=k, n=n, coverage=(e.abs() <= h).mean(), interval_below=(e < -h).mean(), interval_above=(e > h).mean(), bias=e.mean(), sd=e.std(), corr_estimate_width=np.corrcoef(x.m400, h)[0, 1], variance_ratio=V.mean() / e.var(), coverage_true_variance=(e.abs() <= stats.t.ppf(.975, n - 1) * e.std()).mean()))
D = pd.DataFrame(o); D.to_csv(R + "/T7_posthoc_miss.csv", index=False); print(D.round(3).to_string())
g = pd.read_csv(R + "/T1_main16.csv"); rng = np.random.default_rng(1); s = (rng.normal(g.cover_ij.values, g.se_ij.values, (100000, len(g))) >= .88).sum(1); print("D2 settings after adding Monte Carlo noise: 5/50/95 %", np.percentile(s, [5, 50, 95]), "P(>=13)", (s >= 13).mean())
