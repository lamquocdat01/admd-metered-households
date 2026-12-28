"""Collects the 12 settings with n = N from results/v_*.csv. python -I v_summary.py <cloud_seen dir>"""
import sys, glob, os, pandas as pd
P = sys.argv[1]; rd = lambda k: pd.concat([pd.read_csv(f) for f in glob.glob(f"{P}/results/{k}_*_[ab].csv")], ignore_index=True)
c, i = rd("v_cov"), rd("v_indep"); c = c[c.trace != "synth"]; i = i[i.trace != "synth"]
m = c[(c.n == c.N) & (c.M == 400)].merge(i[["trace", "metric", "k", "cover_node", "pass_93_97"]].rename(columns={"cover_node": "cover_indep"}), on=["trace", "metric", "k"], how="left")
p = c[(c.n == c.N) & (c.M == 50)][["trace", "metric", "k", "cover_node", "cover_ij", "M_eq"]].rename(columns=lambda x: x if x in ("trace", "metric", "k") else x + "_M50"); m = m.merge(p, on=["trace", "metric", "k"], how="left")
m["pred50"] = [c[(c.trace == r.trace) & (c.metric == r.metric) & (c.k == r.k) & (c.n == c.N)].M_eq_pred50.dropna().max() for r in m.itertuples()]
cols = ["trace", "metric", "k", "n", "reps", "redraw", "cover_indep", "pass_93_97", "cover_node", "se_node", "cover_ij", "se_ij", "cover_ij_nocorr", "cover_boot", "var_ratio", "M_eq", "M_eq_theory", "cover_node_M50", "cover_ij_M50", "M_eq_M50", "pred50"]
m = m[[x for x in cols if x in m]].sort_values(["metric", "trace", "k"]); m.to_csv(f"{P}/results/v_gate.csv", index=False)
print(m.round(3).to_string()); a, b = (m.cover_node <= .80).sum(), (m.cover_ij >= .88).sum()
print("settings", len(m), "| over nodes <=80%:", a, "| tenant >=88%:", b, "| control passed:", (m.pass_93_97 == True).sum(), "/", m.pass_93_97.notna().sum())
print("RESULT:", "FEWER THAN 12 SETTINGS" if len(m) < 12 else "FAILED" if a < 10 else "NARROWED" if b < 10 else "PASSED")
