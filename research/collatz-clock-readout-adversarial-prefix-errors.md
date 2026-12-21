# Sparse parity-readout errors still permit deterministic Collatz descent

An extension of the [many-clock linear readout criterion](https://github.com/eliottcassidy2000/math/blob/98d7ebf7923268a1b41fced5310d0ea0479eea36/research/hadamard-principia-clock-count-strict-hierarchy-trace-tapes.md#unbounded-clock-counts-are-safe-for-additive-bounded-block-readouts). Only the reference tape's one density matters for this comparison; its period or clock description is not needed.

Let T be shortcut Collatz. Fix an odd H>=3. If the first N inputs are all at least H, then each even step has factor 1/2 and each odd step has factor at most (3+1/H)/2. For an actual parity prefix differing from a reference prefix of at most rho N+D ones in at most epsilon N+E positions, we therefore have
```
 T^N(x) <= x (3+1/H)^(D+E) [(3+1/H)^(rho+epsilon)/2]^N.
```
If rho+epsilon < log(2)/log(3+1/H), the right side falls below 1 at large enough N. Hence some state below H occurs. If all seeds below H reach 1, so does x. This remains true with arbitrarily long selected good prefixes and discrepancy o(N) along them. In particular a liminf on prefix error density suffices when the reference has a limiting bound in density.

For rho=4/7 and H=7, the explicit adversarial allowance epsilon=1/32 works: 4/7+1/32=135/224 and the integer inequality 22^135 < 2^224·7^135 certifies the margin. Only the smaller odd seeds 1, 3 and 5 need checking; 3→5→8→4→2→1. A period-P comparison tape of density at most 4/7 allows D=P, but the errors may be nonperiodic or chosen adversarially. The bound gives a stopping time logarithmic in x for fixed discrepancy costs, not uniform in the reference period. Even no positive-density assumption is needed on other prefixes if arbitrarily long good ones exist.

This is a sufficient condition on actual deterministic parity tapes, not a claim that all orbits have such a reference tape. Approaching the limiting allowance log(2)/log(3)−4/7 would require choosing a larger H and separately verifying the seeds below H.
