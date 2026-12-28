# Rule for the additional electricity analyses (English translation)

Written on 28 December 2026, after the internal review of the draft, before the analyses were computed.

**Known when written:** all coverage results on both electricity sets at M = 50 and 1,000 (including the column with finite population correction and the 95th percentile) and the half-pool result on GoiEner. A2, A3 and A5 therefore **present existing numbers again** and are not new tests. Not known: A1, A4 (example), A6, A7, A8, A9. Low Carbon London (LCL) is **no longer blind**. Only GoiEner and LCL are used; the cloud traces and the GoiEner winter 2020-21 are not touched.

## General
- Settings: k in {10, 40, 100, 250}, n in {120, 300, 700, 2000}, k <= n/2: 13 pairs; ADMD and CF: 26 settings per set. 500 pools per setting, drawn without replacement. New seed 20280328.
- V = V_s + s^2/M (infinitesimal jackknife). **Finite population correction (FPC):** V_f = (1 - n/N) V_s + s^2/M. Interval +/- t(n-1) sqrt(V). Interval over draws +/- 1.96 s/sqrt(M).
- Reading of coverage: Clopper-Pearson 95% interval for each setting. "Below nominal" if the upper limit is under 95%; "above nominal" if the lower limit is over 95%; otherwise "consistent with nominal". The thresholds 80% and 88% are not used for electricity.
- Both versions are reported. **Conclusions use the version with FPC**, because the population is finite and the target is its own value.

## Analyses
| # | Design | Wording by result |
|---|---|---|
| A1 | M = 100, 200, 400; the same pools as in the coverage runs, new groups, independent between M. Joined with the existing M = 50 and 1,000 | For each n, a number of draws M is "sufficient" if, at that M **and every larger M tested**, over all k, both quantities and both sets, at most 1 setting is below nominal (FPC version). The paper recommends the smallest sufficient M for each n; if none, it says "no tested number of draws was sufficient". Lowest coverage and width relative to M = 1,000 are also reported |
| A2, A3 | From stored repetitions, M = 1,000 | Number of settings below / consistent / above, both versions |
| A4 | True value (kW per household) and true 95th percentile; example k = 100, n = 300, M = 1,000. Half-width = 1.96 x measured SD between pools, converted to kW for a group of 100, next to the distance between mean and 95th percentile of the groups | Numbers only; no conclusion on transformer size |
| A5 | 95th percentile of ADMD, M = 1,000: bias; coverage of draws, jackknife, jackknife + FPC, bootstrap (200 pools) | A method "passes" on a set if at most 1 of 13 settings is below nominal. If none passes on both sets, the paper says "the paper supports intervals for the mean only" in abstract and conclusion |
| A6 | Half-pool test on LCL, same rule as on GoiEner (6 splits, 2 directions, 10,000 groups, 200 repetitions, M = 400), k in {10, 50, 100, 250}, n in {120, 300, 700, **1700**}. LCL has only 3,419 households, so n = 2,000 is impossible. 26 settings. Levels: median error at most 20% usable; 20-50% order of magnitude; above 50% not usable | Add the 80th percentile of the error (for GoiEner too). The paper must give the median, the 80th percentile and the worst forecast |
| A7 | zeta_1 and sigma^2 of the **population**: 200,000 groups of k households drawn independently with replacement. Predicted Var = (1 - n/N) k^2 zeta_1/n + sigma^2/M, M = 1,000, against the sample variance of 500 means. Also without FPC. Chi-square 95% interval for the measured variance | Range of predicted SD / measured SD and number of settings whose interval excludes 1, separately for k/n > 0.2. Within +/-10% everywhere: "within 10%"; otherwise name the worst setting |
| A8 | Four populations, 26 settings each, M = 400 and 1,000, 500 pools, true value from 200,000 groups: (i) LCL one winter earlier, same window one year back, Std tariff, at most 1% missing, interpolated; (ii) LCL 2013-14 at 30 minutes, same households; (iii) GoiEner without the 15 kWh filter; (iv) LCL 2013-14 without the 15 kWh filter | Read as A3. For (i): change of the true value between the winters on **households present in both**, against the SD between pools at n = 300. Settings with n >= N are dropped |
| A9 | Two references named in the review. (a) Disjoint groups: each pool is split at random into g = floor(n/k) groups; interval mean +/- t(g-1) s/sqrt(g), FPC version times (1 - n/N) on the variance. (b) Load research sample size: n = 1.96^2 CV^2/0.1^2 with the CV of household loads at the peak hour of the population, against n from the variance formula | (a) Coverage read as A3, and ratio of widths to the jackknife. (b) Within 20% for every k: "close to"; otherwise give the ratio |

- Monte Carlo error of the true value: sigma/sqrt(200,000), in % of the true value, largest over the settings.
- The table of rules in the paper is recomputed with zeta_1 and sigma^2 from A7.

**Code check before results are read:** a few stored repetitions with M = 1,000 recomputed with the new code must give the stored numbers; additive check as in the half-pool rule. Otherwise stop.

**Order of cuts if the runs exceed 6 hours:** A9, A8, A6. Estimated time: under 1 hour.

Unfavorable results go into the paper. The rule is not changed after the numbers are seen; deviations are recorded.
