"""Peak filter (<= 15 kWh per hour) and total > 0 for GoiEner 2021-22. d3_filter.py <in> <out>"""
import sys, numpy as np
z = np.load(sys.argv[1]); X = z["X"]; p = X.max(1); ok = (p <= 15) & (X.sum(1) > 0) & (X.min(1) >= 0)
print("in", len(X), "peak>15:", (p > 15).sum(), "total=0:", (X.sum(1) == 0).sum(), "negative values:", (X.min(1) < 0).sum(), "out", ok.sum()); np.savez(sys.argv[2], X=X[ok], user=z["user"][ok])
