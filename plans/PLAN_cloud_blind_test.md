# Plan for the blind test on two cloud traces: IBM Code Engine and Alibaba GPU 2020 (English translation)

Version 1, 27 December 2026. Hashed; not sent to any registry. Changes after hashing would have to be written in an addendum before the affected part was run.

## 1. Question
When M nodes (or scenarios) are built by drawing k sources from the same set of n sources, does the interval computed from the number of draws under-cover on traces not seen before, and does the interval over sources repair this?

## 2. How blind the test is
| Trace | Known before hashing |
|---|---|
| IBM (commit 06884363) | README: 62 days, 1,780 applications, more than 1.9 billion requests; `app_configs`: 192 namespaces. Dhanda (2026) had published for **weeks 9-10**: 882 applications, 124 namespaces, 3.6 effective customers by requests and 19.5 by cost, largest customer 12% of cost. Rows and time stamps by week and by day, over all namespaces, had also been counted (section 4); the run-time column was not read. **Not completely blind** |
| Alibaba GPU 2020 | 1,433 users (1,307 with a Terminated job), 1,055,501 jobs, share of missing values by week and by status. Load, slots and concentration not computed |
| Method | Had been run on Azure 2021, Google 2011, Globus 2024, GoiEner and Low Carbon London. The predictions in section 8 come from there |

## 3. Source unit and filters
| | IBM | Alibaba |
|---|---|---|
| Source | `NamespaceHash` | `user` |
| Records kept | call time present; `TotalExecTimes` finite and > 0 | `status` = Terminated, `end_time` > `start_time`, `user` present |
| Arrival | `InvocationTimes` | `start_time` (submission) |
| Slot holding time | `TotalExecTimes` / 1,000 seconds | `end_time` - `start_time`, **including waiting** |
| N | namespaces with at least one record in the window | users with at least one record in the window |

No threshold on the number of requests; large sources are not removed. A namespace can be smaller than a real customer (Dhanda, pp. 6 and 8); the interval over namespaces is then **too narrow**. For IBM a version with source = application is reported, as description only.

## 4. Time window, chosen by completeness
IBM rule: a week is complete if it has 7 calendar days and no gap longer than 10 minutes without any row in the whole trace. Quantity (a) uses the longest run of complete weeks within **weeks 1-8**; quantity (b) uses the **first** complete week of that run. Weeks 9-10 are left out of the main version because Dhanda published on them.

Count (rows and time stamps only): weeks 1-9 each have 10,081 minutes, with rows in every minute; week 10 has only 3.0 days. Hence **(a) = weeks 1-8 (56 days); (b) = week 1 (7 days)**. The time stamps span 66.0 days whereas the README says 62; the reason is unknown and will be reported. "Rows in every minute" excludes only a failure of the whole system, **not** missing data of a single namespace. During the count the number of rows per day over all namespaces (a form of total load) and the number of application records per week were also seen; nothing by namespace.

Alibaba rule: a week is usable if the share of jobs without `end_time` (any status) is at most 1/3; take the longest run. Week 0 has 40.1% missing, week 8 has 51.1%, the others 18.0-32.0%, hence **weeks 1-7 (49 days)** for (a) and (b). The threshold 1/3 was set after the table of missing data had been seen, but before any load. The Terminated filter removes 30.6% of the jobs of the whole trace; a secondary version uses every job with an `end_time`.

## 5. Quantity of a node
- **(a)** y = ln(p99 / mean) of the load in 5-minute bins; an incomplete last bin is dropped; p99 by linear interpolation.
- **(b)** y = ln(ERL / C99). ERL = Poisson.ppf(0.99; total holding time / L) + 1.
  - Alibaba: C99 = 99th percentile over jobs of (jobs present + 1), event by event.
  - IBM: there are too many requests for an event sweep, so C99 is computed **on a 1-second grid**: 99th percentile of (mean load in the second + 1), weighted by arrivals in that second. True value and estimate use the same definition. Check on a trace seen before: on Azure the 1-second grid differs on average by -0.037 (k = 8) and 0.004 (k = 32) from the exact computation, with correlations 0.990 and 0.997. The level of (b) on IBM is therefore **not directly comparable** with (b) on other traces.
- **Nodes with p99 = 0 in (a):** dropped and redrawn, in the sample, the bootstrap and the true value alike; the target is the mean conditional on p99 > 0. The share of redraws is reported; if it exceeds 20% in a setting, the setting is marked "strongly conditional target" but still counts.

## 6. Design
| Parameter | Value |
|---|---|
| Population | uniform distribution on the N sources. True value = mean over nodes that draw k iid sources directly: 100,000 nodes (a), 40,000 nodes (b) |
| One repetition | draw n sources with replacement into n positions; each node is k different positions |
| k | 8; 32 |
| n | 100; N |
| M | 400 (main); 50 (secondary), two separate sets of nodes from the same n positions |
| Repetitions | (a) 1,000; (b) 500 |
| Root seed | 20270128 |

**Three 95% intervals:**
1. *Over draws:* mean +/- t(M-1) s/sqrt(M).
2. *Over sources, infinitesimal jackknife (main):* c_i = cov(1[i in node], y); V_s = (n-1)/n (n/(n-k))^2 max(0, sum c_i^2 - k(1-k/n)s^2/M); V = V_s + s^2/M; mean +/- t(n-1) sqrt(V).
3. *Over sources, bootstrap (check):* resample the n positions, 100 nodes; B = 100 (a), 50 (b); V = Var_boot - s^2/100 + s^2/400, floor s^2/400. Only M = 400, n = N; 500 repetitions (a), 200 (b).

**Control without shared sources:** each node takes its own k iid sources; 4,000 repetitions (a), 1,000 (b), M = 400. The interval over draws must cover 93-97% in all 8 settings (2 traces x 2 quantities x 2 k). If not: stop, find the error, do not read the main result.

**Code check before loads are opened:** the new code must reproduce the 12 settings of `cloud_seen/results/v_gate.csv` with a difference in coverage of at most 3 percentage points (jackknife, M = 400).

## 7. Main settings
2 traces x 2 quantities x 2 k x 2 n = **16 settings**, at M = 400. If N < 100 on a trace, its settings with n = 100 are dropped and this is reported.

## 8. Predictions written in advance
| | Prediction |
|---|---|
| D1 | The interval over draws covers at most 80% in at least 80% of the main settings (at least 13 of 16) |
| D2 | The interval over sources (jackknife) covers at least 88% in at least 80% of the main settings (at least 13 of 16) |
| **Main** | D1 and D2 both hold in the same setting, in at least 13 of 16 settings |

**Why M = 400 is the main case.** On the 12 settings seen before, M = 400 met both conditions in 11 of 12, and M = 50 in only 2 of 12 (draws at most 80%: 9 of 12; sources at least 88%: 5 of 12). With both M pooled the prediction is already known to be wrong. M = 50 is therefore a secondary table with the stated prediction **not met**, and the paper must say that the jackknife under-covers when M is small.

**Risk on IBM known in advance:** Dhanda 2026 (p. 4) reports that a 95% bootstrap over customers covered only 58% on a Huawei trace with 100 customers, and weeks 9-10 of IBM have only 3.6 effective customers by requests. D2 may therefore fail on IBM; the threshold is kept.

**Hardest setting:** Alibaba, k = 8, n = N. Extrapolation from the three earlier traces gives a coverage over draws of 75-81%, close to the threshold.

## 9. Results that would weaken the paper
| Result | Consequence written in advance |
|---|---|
| Main holds in fewer than 13 of 16 | Report the prediction as wrong; change neither thresholds nor settings |
| D1 fails at n = N on Alibaba | The problem is mild when the pool is large; the scope must be limited to pools of a few hundred sources |
| D2 < 88% on IBM | An interval over sources is not enough when a few sources dominate; the tool may only be recommended with conditions, and the rule for n and M does not apply to concentrated traces |
| D2 > 99% in many settings | Interval too wide; report the ratio of widths |
| Jackknife and bootstrap differ by more than 5 points in more than 1/4 of settings | Do not recommend a single method |
| Control fails | No result to report |
| Redraws > 20% in at least 4 settings | Quantity (a) does not suit this trace |

Every setting is reported, including those that fail. Coverage refers to the sources in the trace as population, not to all customers of the provider.

## 10. Secondary analyses (not used for conclusions)
M = 50; source = application (IBM); every status with an `end_time` (Alibaba); IBM weeks 9-10; equivalent number of nodes M_eq and the formula k^2 zeta_1/n + sigma^2/M; largest source removed.
