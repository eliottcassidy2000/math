# The near-critical Collatz prefix test gets coefficient 1/9

In the [Principia read-only discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1797895199864009), Neményi proposed bounding the sum of reciprocals over distinct odd states to rule out escape at a nearly critical odd count. The [parity-address versus endpoint-residue atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md) supplies a useful extra mark: after an odd step, divisibility by 3 is gone and subsequent halving never restores it.

Take the positive shortcut Collatz orbit x_0,x_1,..., let m be the number of odd inputs up to time T, and assume no repeats in that prefix. The exact product is
```
log(x_T/x_0) = m log 3 − T log 2
             + Σ_(t<T, x_t odd) log(1 + 1/(3 x_t)).
```
All odd inputs after the first are coprime to 3: the first odd update (3x+1)/2 is nonzero modulo 3, and halving an even number preserves nonzero mod 3. Thus apart from the first odd input the states are distinct numbers in the two classes 1 and 5 mod 6. If a_j is the j-th positive member of these classes, a_j=3j+O(1). Therefore the sum of their reciprocals, maximized by choosing the smallest m, is (1/3)log(m+1)+O(1). The one exceptional input costs at most a constant. As log(1+u)≤u,
```
log(x_T/x_0) ≤ m log 3 − T log 2 + (log(T+1))/9 + O(1).
```
This improves the prior 1/6 coefficient that uses oddness alone. The 1/9 coefficient is sharp for the *state-set constraints* of distinctness and coprimality to 6, since the smallest such integers attain the first-order sum; it is not proved sharp for actual Collatz trajectories.

In particular, for a fixed positive seed, arbitrarily long prefixes satisfying
```
m ≤ T log_3 2 − log(T+1)/(9 log 3) − ω(1)
```
force a repeat: otherwise the bound would force a positive integer x_T below 1. The repeat gives eventual periodicity, not necessarily entry into the known cycle. For a 4/7-density reference it suffices to replace m by the upper bound 4T/7 plus the count of added ones (and any explicit finite-prefix discrepancy of the reference). Nothing here establishes that arbitrary orbits meet the approximation criterion. Principia was used as a source only.
