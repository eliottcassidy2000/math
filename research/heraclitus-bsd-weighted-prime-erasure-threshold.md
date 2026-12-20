# BSD's triangular trace statistic has an exact worst-case prime-erasure threshold

The [BSD rank manuscript, §1.3.1 and Corollary 16.1](https://www.alphaxiv.org/abs/2612.birch-and-swinnerton-dyer-rank-conjecture.pdf#page=889) uses a triangular cutoff of prime-power traces. Our [marked Paley trace recovery](https://github.com/eliottcassidy2000/math/blob/main/research/heraclitus-paley-four-mark-elliptic-trace-separation.md) can reconstruct some of its local data, and our [weighted unread-bank work](https://github.com/eliottcassidy2000/math/blob/a1549585c24590783b17d854dddd465fc0b97054/research/heraclitus-gilbreath-one-extra-pair-uniform-spanning-star.md) distinguishes ordinary counts from performance under adversarial loss. This note makes that distinction exact at the prime stage, without assuming that arbitrary synthetic completions arise from elliptic curves.

For every good prime let a_p be the first trace and define A(p^j) by the power sums of the roots of X²−a_p X+p. For convenience keep all bad primes fixed. The normalized score is
```
S(T)=−(2/T²) Σ_(j log p<T) A(p^j) p^(−j) log p (T−j log p).
```
Fix the traces at every prime outside a missing set M. At the missing primes allow any integer a_p satisfying the Hasse bound. Let Δ(T) be the diameter of the set of possible S(T) over those completions, and put
```
H(X)=Σ_(p≤X, p∈M) (log p)/sqrt(p).
```
**Then Δ(T)→0 if and only if H(X)=o(log X).** It is a worst-case local-data criterion, not a criterion for identifying an actual curve up to isogeny or for the manuscript's global descent. In particular a finite missing bank is harmless in the quadratic term. Merely knowing that the missing primes have density zero among primes is not sufficient.

## Upper bound and sharp converse

The roots of each allowed Hasse polynomial have absolute value sqrt(p), so two completions differ in A(p^j) by at most 4p^(j/2). Summing the geometric series and bounding the triangular weight by T gives Δ(T)≤C H(exp T)/T. This yields sufficiency.

For necessity choose opposite completions at every missing prime:
```
a_p^+ = floor(sqrt(p)),  a_p^− = −floor(sqrt(p)).
```
Negating a trace negates the two Frobenius roots, so even powers cancel exactly. For all odd j≥3 the difference in the normalized scores is O(1/T), using Σ_p (log p)p^(−3/2)<∞; the j=1 contributions all have the same sign. Since floor(sqrt(p))≥sqrt(p)/2,
```
Δ(T) ≥ (2/T²) ∫_[0,T] H(exp t) dt − O(1/T).
```
The integral is the triangularly weighted first-prime sum. If its normalized value tends to zero, monotonicity of H gives H(exp T)/T→0 by integrating from T to 2T. This proves necessity, including irregular missing sets.

## Zero-density counterexample in the synthetic model

In each dyadic block [2^k,2^(k+1)) select the first enough available good primes so their combined (log p)/sqrt(p) mass first exceeds log 2. There is ample mass by the prime number theorem in dyadic intervals. Each overshoot is O(k 2^(−k/2)), so H(exp T)=T+O(1), including within blocks. The selection uses only O(2^(k/2)/k) primes per block, hence its relative prime density is zero. In the opposite completions above the difference between floor(sqrt(p))/p and 1/sqrt(p) gives at most O(1/T) in the normalized score: Σ_(p∈M) (log p)/p converges by the displayed block counts. The higher odd powers likewise vanish after normalization. The two possible scores thus differ in the limit by 2 in absolute value.

These assignments are local formal trace sequences obeying the Hasse bound and the prime-power recurrence, **not two global elliptic curves**. The distinction is the point: local trace recovery and an unweighted coverage statistic cannot substitute for the weighted input control required by the manuscript's analytic score. Applying the manuscript's identification of the score with rational rank is a separate step and is not proved here.
