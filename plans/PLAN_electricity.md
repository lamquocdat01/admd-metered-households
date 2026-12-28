# Plan for the electricity coverage runs (English translation, coverage part)

Written and hashed before any run. Sections on a literature count and on the novelty search are omitted because the paper does not use them.

**Stated in advance.** A pilot on GoiEner, winter 2021-22 (16,268 households), had been run and its result table had been read. The GoiEner part is therefore a replication, not blind. The confirmation data are blind.

## Decision rule for coverage
On the confirmation data, M = 1,000, quantities (a) and (c):
- the interval over draws covers at most 80% in at least 80% of the settings;
- the interval over households (jackknife) covers at least 88% in at least 80% of the settings;
- the standard deviation between pools of (a) at n = 300, k = 100 is at least 2.5%.

If the first or the last condition fails, the test fails. If only the middle one fails, the scope is narrowed to describing the problem.

## Design
1. **GoiEner:** tariff 2.0TD, activity code starting with 98, less than 2% missing (metadata column), all 2,160 hours from 2021-12-01 01:00 to 2022-03-01 00:00, hourly peak at most 15 kWh; households with zero total are removed.
2. **Group quantities:** A = max_t(sum of loads)/k; C = max_t(sum of loads)/sum of individual peaks. (a) mean of A over groups; (b) 95th percentile of A; (c) mean of C.
3. **True value:** 200,000 groups drawn directly from the population (no household twice in a group) for each k.
4. **One repetition:** draw n households without replacement from the population; form M groups of k different households. M = 50 and M = 1,000 are two separate sets of draws on the same n households. Grid k in {10, 40, 100, 250}, n in {120, 300, 700, 2000}, k <= n/2: 13 pairs, times 2 quantities = 26 settings; "80% of settings" means at least 21 of 26. 500 repetitions.
5. **Interval over draws:** (a), (c): m +/- 1.96 SD/sqrt(M). (b): sample percentile +/- 1.96 sqrt(0.95*0.05/M)/f, with f = 0.06/(q98 - q92).
6. **Interval over households, infinitesimal jackknife (main version):** c_i = cov(1[i in group], y); V = (n-1)/n (n/(n-k))^2 max(0, sum c_i^2 - k(1-k/n)s^2/M) + s^2/M; +/- t(n-1). For (b), y* = 1[A > q95]/f. No finite population correction; a version with (1 - n/N) on the household part is also reported.
7. **Bootstrap over households:** resample the n positions with replacement, form 200 groups; B = 100; 200 repetitions; M = 1,000; V = max(Var_boot - s^2/200, 0) + s^2/1000. Two positions of a group may hold the same household.
8. **SD between pools (%)** = 100 sqrt(max(0, Var(m over repetitions) - mean(s^2)/M))/theta at M = 1,000. The ratio of ranges (q95 - q5 of A inside the pool over the true one), the ratio of SDs, and the bias of (b) are also reported.
9. **Control:** M = 1,000 groups drawn directly from the population, 2,000 times for each k: (a) and (c) must cover 93-97% (8 settings per data set); otherwise stop and correct. (b) is only reported.
10. **Confirmation data:** in order, (i) Low Carbon London, then Fluvius, then another set of at least 3,000 households; (ii) GoiEner winter 2020-21. The 3,000 households are counted after filtering. Same filter as item 1 in spirit: the last complete winter in the data, 90 days (2,160 hours), hourly values, no missing slot, peak at most 15 kWh per hour, total > 0. Details go into a supplement that is hashed before any load is computed. The run is done exactly once. Before that, only counts of households and missing slots and the license may be looked at.
11. **Noted in advance:** the confirmation population is much smaller, so that at n = 2,000 the pool is a large part of it: the SD between pools shrinks, the interval over draws covers more (against the hypothesis), and the interval over households covers too much. The rules stay as they are. A version with pools drawn with replacement is reported outside the rule.
12. Applied to at least five papers that draw groups at random (n, k, M of the paper): SD between pools on GoiEner, as an illustration only.

Root seed: 20270127.

# Supplement 1: confirmation data (written before the data file was downloaded)
1. **Chosen set:** Low Carbon London, London Datastore, `LCL-FullData.zip`, November 2011 to February 2014, 5,567 households, half-hourly, CC BY 4.0. Fluvius has 2,400 meters, fewer than 3,000, and is not enough.
2. **Window:** 90 days (4,320 half-hours, 2,160 hours) that end at the latest time stamp in the file. A stamp marks the end of a half-hour; an hour is the sum of two consecutive slots.
3. **Exact duplicates** (household, stamp) are kept once; stamps not at :00 or :30 are dropped; "Null" is missing.
4. **Households, in this order, stopping at the first step with at least 3,000:** (A) Std tariff, no missing slot; (B) Std and ToU, no missing slot; (C) Std, at most 1% of slots missing, linear interpolation; (D) Std and ToU, as C. Then hourly peak at most 15 kWh and total > 0 (the 3,000 are counted after this step). If no step is enough, use the fallback (ii).
5. The code is checked and run on GoiEner 2021-22 first; then the same code is run once on Low Carbon London.
