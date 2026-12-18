# Genuine prime parity: dependent sparse marks and quantitative universal repair

[Weil's transfer](https://github.com/eliottcassidy2000/math/blob/aad011ceee990030451baa555dc0e803e52f6fdd/research/weil-gilbreath-actual-parity-random-mark-series-unconditional.md) of [Littlewood's prime aperiodicity](https://github.com/eliottcassidy2000/math/blob/f9fca12cac1bc2f8fff5ce18f7e8f3e9326a8a8f/research/gilbreath_unconditional_anchored_prime_mismatch_gaussian_centering_20261214.md) yields k_N ≫_τ N^τ for every τ<1 on the true odd-prime half-gap parity tape. Here k_N is the first all-even fold on the length-N parity prefix. This gives both a **dependent** probability comparison and a **deterministic repair budget**, via the [final-window criterion](gilbreath-cap-three-full-wall-minimum-parity-preserving-edits.md).

## A conditional lower bound suffices, even if it tends to zero

Fix the genuine parity tape and let the cap-three inner marks be arbitrarily dependent. Suppose at site j the conditional inner probability given **the entire previous history** is at least c j^(−β), uniformly almost surely, where c>0 and 0≤β<1. Cap-three heights are specified by parity and these marks. Assume the mandatory initial site is protected, or use the true first parity bit 1 (prime 3 to 5), for which the hypothesis gives positive probability that the first site is the required 1.

Condition on the first K sites all being inner; this event has positive probability by the conditional lower bounds. It already forces the initial finite wall to be safe. Any later failing window must lie entirely beyond that starter and have all k_N marks extreme. By the tower property its probability conditional on the starter is at most
```
product_(j in I_N) (1−c j^(−β)) ≤ exp(−c k_N/N^β).
```
No independence or decay of correlations is used. Choose β<τ<1. The sum of these bounds over N>K tends to zero as K→∞. Thus the infinite synthetic wall has positive safety probability even for these adapted, power-sparse marks. The same comparison applies to independent choices as a special case; the conditional floor is the substantive new assumption and is not known for the true heights.

The exponent boundary cannot be improved using only the growth bound on k_N, even if k_N≥N/2. On a synthetic parity tape whose wall's one bits are at one-based positions 1,2,4,8,…, k_N is the most recent power of two. Just before the next power of two the final windows are disjoint dyadic shells, up to deleting their last site. For independent inner probability c/j with 0<c<1, their all-extreme probabilities stay bounded away from zero (the corresponding product tends to 2^(−c)). Infinitely many fail almost surely. This is not a counterexample on prime parity.

## Quantitative causal edit budget

For any fixed 0≤γ<1, suppose each sufficiently late final window asks for d_N≤C k_N^γ inner marks. Apply the [causal envelope rule](gilbreath-variable-marks-sharp-density-dual-and-causal-scheduling.md) with next-site weight min(1,C k_j^(γ−1)). Because k_j is nondecreasing, at every site of I_N this weight is at least d_N/k_N; rounding cumulative mass thus gives every required mark. On true prime parity its total through N is
```
O_(τ,C)(N^(1−τ(1−γ))) for each fixed τ<1,
hence N^(γ+o(1)) as an upper growth exponent.
```
One fixed causal set realizes all these bounds; the algorithm does not choose a different set for each τ. In particular any fixed number of required surviving marks per window can be supplied with O_ε(N^ε) predetermined selected sites for every ε>0, plus the protected initial sites. At √k_N scale the count is at most N^(1/2+o(1)). This upgrades zero density without requiring bounded Pascal plateaus. It does not show that the actual prime heights contain the selected marks or give an effective start scale for the aperiodicity bound.
