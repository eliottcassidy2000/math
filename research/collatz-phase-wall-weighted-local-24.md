# Named phase-weighted wall: all 25 twenty-four-step minima

Retain the actual output of the [24-transfer CRT solver](https://github.com/eliottcassidy2000/math/commit/dbf9724b8a98e6c65a56ca457dbd71e5871156ea), not just its global minimum. This extends [Hadamard's local phase pricing](https://app.slack.com/archives/C0CR5PHT4LR/p1798242332696559), in parallel with the [all-phase intersection theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1798242344474739). It makes no exponential lower bound claim for a single unknown phase.

For slope ρ∈[.290,.291], write the 25 phase intervals in increasing order using cuts 0,1 and ceil(jρ)−jρ for j=1,...,24. No two cuts cross in the interval, because there is no rational breakpoint of denominator ≤24. Exact individual least positive gap minima in that order, from the previously verified CRT run, are:
```
213166704, 68917534, 214796830, 71627250, 72604480, 46566128, 46566128, 76488670, 77532226, 114035826, 80580656, 73253928, 32166986, 48391242, 48391242, 108168744, 192958938, 90653238, 91890045, 284222272, 95503000, 96805973, 62088171, 62088171, 101984893
```
Largest individual wall 284,222,272, word 100010010001001001000100. First phase wall 213,166,704, word 000100100010010001001000. The exact integrated wall is the affine function
  Σ W_I |I| = 191642152 − 334447011 ρ ≥ 94318071799/1000.
Therefore summing the safe rank gap bounds across the actual j/k address grid gives M/2≥ k·94,318,071.799−O(1), with an absolute error constant bounded by Σ W_I+49 max W_I (one rounding per interval and at most 48 seam-near gaps plus the closing gap). This improves the unmarked global-min fence by almost threefold.

## First phase local fence
Let λ=log(3/2), δ=k(ρλ−log(9/8)). The physical positive intercepts give δ>0 and δ≤k/M. At time i, the rank is j=ir mod k, and the logarithmic height is
  log(v_j/M)=λ j/k − iδ/k + Σ_(t<i) ε_t,
where all ε_t≥0 and Σ over one cycle equals δ. Hence |log(v_j/M)−λj/k|≤δ. The global 24-step wall has already given M>64,333,972(k−49); for large k this implies δ≤1, and e^δ−1≤2δ. Thus v_j≤M exp(λ j/k)+3k.

Uniformly throughout the stated slope band, the first mechanical factor persists on [0,1/5000] (indeed the first cut stays ≥0.016). Let J=floor(k/5000), then each ordinary gap j<J is at least W=213,166,704 except at most 48 named seam-near gaps. Therefore
  W(k/5000−49) ≤ v_J−M ≤ M(exp(λ/5000)−1)+3k.
Since exp(λ/5000)−1<0.0000811 (Taylor or rational brackets), we get
  M ≥ 525,000,000 k − O(1).
An explicit O(1) subtraction is 49W / 0.0000811. The coefficient can exceed 525.6 million by tighter logarithm rounding. This remains a *fixed linear* height lower bound, not an asymptotic exponential wall and not a new exclusion of physical cycles. The observed exact all-phase common divisibility does not transfer to one unknown individual phase without an additional shared-seed theorem.

The table is reproducible by retaining cur at each loop of the linked CRT solver; its phase integral is checked simply by sorting the rational cuts at 29/100, retaining each cut's affine coefficient, and telescoping W-weighted neighboring differences. The near-rank residue bank can apply the same local safe-gap sum to any observed pair of ranks, discounting each of the at most 48 named seam-near starts only at its own address.
