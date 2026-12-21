# The optimistic non-restarting Gilbreath ledger has a closed-form ceiling

The [2,901 ceiling](https://github.com/eliottcassidy2000/math/blob/61fdd6b3ad48dcbd44fb447329ac64475866be70/research/shannon-gilbreath-arbitrary-quotas-universal-row-path-ceiling-2901.md) is for restarting at every height. For [Gauss's suffix ledger](https://github.com/eliottcassidy2000/math/blob/6a8e1f72a33a77bc7ed05dd497ce0ce74abd6ce0/research/gauss-gilbreath-suffix-charge-overlapping-height-ledger.md), recording **every** integer cap and granting each suffix its independently best possible Pascal baseline gives exact optimistic width **3,057** at the same anchor and deadline. Even granting the [parity-rounded ledger](https://github.com/eliottcassidy2000/math/blob/0da11409dae5f56371f8fdd311949cc4701dc12c/research/hadamard-gilbreath-parity-rounded-suffix-plateau-ledger.md) a one-tick credit at *every* reset cannot pass **3,058**. These are ceilings for specified cap-ledger relaxations, not claims of attainment on the prime-derived tape, or restrictions on the actual triangle.

## All cap levels give the best release schedule

For fixed actual source parities, adding cap levels and taking their earliest derived certification times can only tighten the predecessor cap function H(r), not delay a later target in the max-plus inequality. This is unlike requiring another restart at each recorded height. Therefore a sparse quota schedule cannot improve on the dense set of caps in this suffix scheme.

Let cap B=8192, start d=16, and let T_j(h) be the optimistic time to certify height h permanently after j+1 appended columns. Give the already-binary old column T_{−1}(h)=d for h≥1. For h<B and current distance j,
```
T_j(h)=max_{1≤q≤B−h} [T_{j−1}(h+q−1)+g(j,q)],
```
where g(j,q) is the best-baseline stopwatch for q odd charges with j free Pascal bits. Indeed a reset at height H=h+q stops being possible when predecessor height H−1 is certified; the suffix released there needs q charges. The independent initial-cap term is already covered by H=B, because the predecessor release at B−1 is no earlier than d. Simultaneous releases and absent plateaus cause no problem: if a cap disappears instantaneously, its test is redundant with the higher cap at that release; if its release is at d, it is redundant with the initial-cap term. This recurrence is exact for the **optimistic stopwatch replacement**, not a claim that one tape realizes all its favorable windows.

## Solve the max-plus recurrence without searching quotas

Unroll a path backwards across the m columns. If it assigns q_j to column j, its target height increases by q_j−1 as one moves to the left. Thus its entire surplus budget is Σ(q_j−1)≤B−h−1. The sharp [half-rate envelope](https://github.com/eliottcassidy2000/math/blob/75a93f828b998d7399f95eb46df31078cdb7a515/research/littlewood-gilbreath-pascal-optimistic-half-rate-surplus.md) gives
```
g(j,q) ≤ j+1+2(q−1),    g(j,1)=j+1,    g(1,q)=2q.
```
Put *all* surplus in column j=1 and q=1 everywhere else. This attains the upper bound on the maximum, giving the exact optimistic finish time for m≥2:
```
d + m(m+1)/2 + 2(B−h−1).
```
At h=1 this is 4,690,549 for m=3,057 and 4,693,607 for m=3,058, on opposite sides of the deadline 4,692,519. This explains why a bound based on one horizontal row in the old restart problem should not be imported unchanged.

## The parity credit cannot make a window more than one tick shorter

For an even cap the corrected reset penalty is the extended suffix charge including its last plateau tick. For an odd cap it is the suffix plus 1[plateau all zero], bounded above by the suffix plus the **complement** of that last plateau bit. Maximizing the feasible worst-case charge over all baselines cannot distinguish a first-bit complement; it merely translates the Pascal coset. So, even on odd plateaus, the test cannot pay q with fewer than g(j,q) total observations including the last plateau tick. This proves the at-most-one-tick credit in the corresponding optimistic ceiling. The same backward witness now gives at least 4,680,286 + 16,380 − 3,059 = **4,693,607** ticks at m=3,059. Thus the parity-aware cap-only version still cannot certify that width. This does not use a global superposition of adversarial parity words: one necessary local stopwatch inequality is enough at each edge of the witness path.

The open computational step is to replay the actual anchored source in the non-restarting ledger. Favorable local stopwatches do not constitute an actual witness.
