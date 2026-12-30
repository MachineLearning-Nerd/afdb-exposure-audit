# e432 amendment 1: Monte Carlo noise in the jackknife

> Written 2026-12-30 after the registered run and the blind recount, before the script below is run. Code:
> `experiments/e432_jackknife_noise.py`, committed with this file.

**Problem.** Part B used 400 random orderings per left-out protein. The delete-one jackknife multiplies the spread of
the 141 means by n - 1, so ordering noise inflates the standard error. The recount showed it: ten sets of 400 orderings
gave 0.0032 to 0.0044 at 0.90 and 0.0019 to 0.0029 at 0.95, and all 4,000 together 0.0015 and 0.0011. The registered
interval is therefore too wide, and its reading at both levels depends on the orderings.

**Known when writing this.** The numbers above. With 4,000 orderings both intervals end below their targets, so the
outcome of this amendment can be guessed. It is a repair of an estimator, not a blind test.

**Repair.** 20 new sets of 400 orderings (keys from `default_rng(20000 + s).random(141)`, s = 0-7999), every other rule
as registered. With v[b, k] the mean coverage in set b without protein k, and d[b, k] its deviation from the set's mean
over k, the variance is (n-1)/n * sum over k of the average of d[b, k] * d[c, k] over all pairs of different sets b, c.
Ordering noise is independent between sets, so it averages out of these products. The plain jackknife on all 8,000
orderings is reported next to it.

**Interval.** 2,200-split mean +/- 1.96 * sqrt(jackknife variance + squared MCSE of the 2,200-split mean).

**Stability.** The same interval from the first and the last ten sets separately.

**Reading.** As registered: an interval containing the target means the data cannot tell coverage from it; an interval
below it means coverage falls short. If the two halves disagree about that, the paper says the reading is unstable.
The paper reports the registered 400-ordering interval too, and says why it was replaced.
