# Rule for the half-pool test on GoiEner (English translation)

Written on 28 December 2026 before any number of the test was computed. Known at that time: all coverage results on GoiEner (including zeta_1 and the SD between pools), the half-source results on Alibaba and IBM, and the first draft of the paper. GoiEner is the **development set**; the test is not blind and was made **after the first draft**.

## Design
1. Data: GoiEner winter 2021-22, 16,270 households, 2,160 hours. No other set.
2. Quantities: ADMD = max_t(sum of loads)/k; CF = max_t(sum of loads)/sum of individual peaks.
3. Settings: k in {10, 50, 100, 250}, half-pool size n in {120, 300, 700, 2000}, k <= n/2: 13 pairs x 2 quantities = **26 settings**. (k = 50 here, 40 in the coverage grid.)
4. Splits: for each n and each split i = 0...5, draw 2n households without replacement and divide them at random into two halves of n. Both directions, A to B and B to A: 12 forecasts per setting. All k share the splits.
5. Parameters from half A: 10,000 groups of k households drawn independently with replacement from A; sigma^2 = sample variance; zeta_1 from the function `zeta1`. Forecast V_A = k^2 zeta_1/n + sigma^2/400.
6. "Actual" value on half B: 200 times, draw n positions with replacement from B and form M = 400 groups of k different positions; V_B = sample variance of the 200 means.
7. Ratio of half-widths = sqrt(V_A/V_B). Error = |ratio - 1|.
8. Root seed 20270329.

## Main measure per setting
Median error over 12 forecasts; share of forecasts within +/-20%; median, minimum and maximum of the ratio; minimum and maximum of zeta_1(A)/zeta_1(B).

## Levels and wording (by the unrounded median error)
| Level | Condition | Wording in the paper |
|---|---|---|
| 1 | at most 20% in all 26 settings | "The rule was usable on this data set." |
| 2 | no setting above 50%, some above 20% | "The rule gave only the order of magnitude" for settings at 20-50%, with their number; the others stated as a number |
| 3 | some setting above 50% | "The rule was not usable" in those settings, each named; the others as above |

At any level the paper must state the range of the median error, the worst forecast, the lowest share within +/-20%, that GoiEner is the development set, and that the test had not been made on Low Carbon London.

## Secondary, does not decide the level
The same 12 forecasts against the actual variance when pools are drawn from **all** 16,270 households: 200 pools of n households without replacement, M = 400. The range of the median error is reported even if it is worse.

## Code check before results are read
Additive artificial data (load constant over hours, y = mean of k independent variables): k^2 zeta_1 must equal the variance of the variable within 5%. Otherwise stop, correct and record.

The rule is not changed after the numbers are seen; deviations are recorded.
