# Large deviations of the powerful conversion with a prime-only period

The [joint-residue large-deviation law](https://github.com/eliottcassidy2000/math/blob/cb4279e60ec73867324937eae07faf36e1cdceba/research/gauss-erdos-powerful-conversion-large-deviations.md) has speed k/log k for (log R_k−μ_k)/k, where μ_k is the exact CRT mean. The existing direct transfer uses the squared-prime period and covers k≤(1/2−ε)log X on [X,2X). This note extends the **same rate function** to k≤(1−ε)log X. The whole period need not fit: prime-square hits are superexponentially negligible at this displacement scale.

More generally let H be the number of consecutive starts and Θ_k=Σ_{p<k}log p. If k→∞ and
```
(log H − Θ_k) / (k/log k) → +∞,
```
the same LDP holds on any window of H consecutive positive starts, with the same exact center μ_k. The argument is uniform in the starting location.

## A prime-only proxy

At p<k put C_p=#multiples of p in the k sites and B_p=#multiples of p². Write E_p=(C_p−B_p) 1_{C_p≥2}, as in the exact conversion formula. Fix η>0, small. Delete all centered contributions with p≤ηk. This changes the normalized statistic by O(η) uniformly because the range of E_p is bounded independently of p,k, and Σ_{p≤ηk} log p ≪ ηk. For p>ηk replace E_p by F_p=C_p 1_{C_p≥2}, preserving exact centering for each statistic under uniform joint CRT phase. For k sufficiently large, B_p∈{0,1}. The expected correction to the unnormalized centered sum is bounded by
```
Σ_{p>ηk} (log p) k/p² = O_η(1).
```
The centered F sum depends only on n modulo the product of p (not p²) for ηk<p<k.

## A rare square-hit bound on actual starts

If the remaining unnormalized correction is more than u k for fixed u>0, at least r=ceil(u k/(2 log k)) distinct large primes must have B_p=1 once k is sufficiently large. For a given set S of r such primes, at each p² there are **k** residues for the start (one per position), not one residue. Thus the product set of CRT classes has size k^r, and a union bound gives
```
Pr(all hits in S) ≤ k^r / ∏_{p∈S} p² + k^r/H.
```
The first term is exp(−(u/2+o(1))k) but the second term is only good for small u. For arbitrary deviation threshold one may test for any smaller fixed positive u first: choose u≤1/2, and use log H≥(1−o(1))k from the hypothesis and the prime number theorem. Number of prime subsets is ≤exp(O(k/log k)), so both bounds together are exp(−c_u k), superexponential at speed k/log k. The same bound under uniform full phase drops the 1/H error. If r exceeds the number of available primes the event is empty.

## Transfer without the squared modulus

For any error tolerance δ>0 choose η small enough that the deleted centered contribution is below δ/4. Couple the prime-only proxy under the actual start law and the independent product phase law. Its total variation error is at most the prime-only period divided by H, which by hypothesis is superexponentially small at speed k/log k. Lift the two sides of the coupling by their conditional square phases and deleted prime phases. The marginals are then the two original start laws. Outside the two rare square-hit events and the proxy discrepancy, the normalized statistics differ by less than δ. This is exponential equivalence; applying the elementary rectangle inclusions with δ-enlargements and thickenings transfers the full open/closed LDP with the same good rate. The prime number theorem gives Θ_k=k+o(k), hence the stated full-band range.

This extends the [address retention](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/archive-notes.md) principle: a rare correction needs its own multiplicity budget, but not every prime square needs to be remembered on every start. The [shared probe](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) is the same physical window for all its square hits; the [error versus exact read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/archive-notes.md) distinction is that we preserve exponential probabilities, not exact phase classes. This is an overlap-factor law, not any all-start bound on powerful parts.
