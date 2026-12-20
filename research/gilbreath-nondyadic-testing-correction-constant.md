# Exact nondyadic testing correction: count the shortest dual masks

[Euler's even projection](https://github.com/eliottcassidy2000/math/blob/684598254fe4869917aa5db18ce6208d8ba291df/research/euler-gilbreath-omission-even-projection-testing-bound.md) shows the correction to testing TV is nonnegative and quadratic in the discarded likelihood. Here is the leading constant at every fixed replication depth, strengthening the earlier big-O rates.

Use the [all-offset Gaussian setup](https://github.com/eliottcassidy2000/math/blob/3cdbf315c14d90f77992f9bf14bba521cdb3f5a5/research/gilbreath-omission-rate-all-offsets.md): j omissions, Q its next dyadic size, B coded extra likelihood, B₀ independent folding, and independent paired lognormal likelihood A with information λ>0 fixed. Take nondyadic j with P equal to the next power of two at least Q−j. Assume s=Q/P is a fixed power of two ≥2 while Q→∞. For Q−j<P put D equal to the next power of two at least P−(Q−j). Then
```
d=2s,      N_d = D binom(P/D,2)
```
are the minimum dual mask weight and its multiplicity. If Q−j=P, instead use d=s and N_d=P. For T and T₀ the testing TVs of AB and AB₀ against uniform, respectively,
```
T−T₀ ∼ [exp(−λ/8)/(2 sqrt(2πλ))] · N_d · (2λ/Q)^d.
```
The error is relative o(1) uniformly over the offsets with this fixed s. At an exactly dyadic j, T−T₀=0 instead. The regime Q−j bounded, in which s diverges, is not asserted here.

## Count the minimum words

The dual C(Q,Q−j) consists of s repeats of a prefix Pascal word of length P. The shorter code contains only even words when P/2<Q−j<P. In the latter subcase the shorter code would be full, so treat it separately: its minimum weight is 1, and in that subcase replace d,N_d above by s,P. For the proper shorter prefix, identify a mask with a polynomial in x. The prefix Pascal basis is (1+x)^(P−1),…,(1+x)^(P−(Q−j)), so the code is divisibility by (1+x)^(P−(Q−j)). A weight-two polynomial x^u+x^v has valuation 2^v₂(v−u) at x=1. Thus precisely the pairs congruent modulo D survive, giving the displayed count. In particular N_d≥P/2 in the proper-prefix case. For the full shorter prefix, every singleton survives.

## Preserve the quadratic correction through the projection

Let V=E(B−B₀)² and let U be the contribution from the masks of minimum weight d. With v=2λ/Q, the orthogonal expansion from the all-offset law gives
```
V ∼ E U² ∼ N_d v^d.
```
Indeed in the proper-prefix case the next shorter-block weights are at least four; their sum after repetition is bounded by O(P⁴ v^(4s))=o(P v^(2s)) for fixed s≥2. In the full-prefix case the next weights start at two, with bound O(P² v^(2s))=o(P v^s). The factor (cosh v)^Q tends to one.

Let f(x)=E|Ax−1|/2, extended to real x. Its derivative is globally Lipschitz and f''(1)=exp(−λ/8)/sqrt(2πλ). Expanding at B₀, the linear term vanishes for both B−B₀ and U because their conditional means given absolute Gaussian coordinates vanish. Replacing B−B₀ by U in the quadratic Taylor remainder costs o(V): the Lipschitz derivative bounds the difference by O(||B−B₀−U||₂ (||B−B₀||₂+||U||₂)). Moreover E U⁴=O_{λ,d}(V²). To see this, condition on the Gaussian magnitudes; the minimum support part is a degree-d Rademacher polynomial, so its fourth moment is bounded by a constant depending only on d times the square of its conditional second moment (the standard fourth-moment hypercontractive inequality). In that square each pair of supports contributes O_{λ,d}(v^(2d)): Gaussian even factors have fourth moments 1+O(v²), each mixed even/odd square contributes O(v), and an odd fourth moment contributes O(v²). Summing over at most N_d² ordered pairs gives the claim.

Since B₀→1 and U→0 in probability, the Taylor coefficient at the marked magnitude projection tends to f''(1)/2. The fourth-moment bound makes U²/V uniformly integrable, so the averaged coefficient really is f''(1)/2. Combine with the L² count to obtain the formula.

The significant shift here is not a new prime statistic. It says exactly which previously invisible dual configurations contribute when the orientation of the paired Gaussian score is retained. The [marked rank versus Smith distinction](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd), [cycle-wired digit coupling](https://github.com/eliottcassidy2000/math/blob/330c78fad82890eb3f2026e0e567236eaae27b73/research/moonshine-wired-open-leg-cycle-digit-dp-and-hexagon-obstruction.md), and [endpoint uniformity versus integer debt](https://github.com/eliottcassidy2000/math/blob/b1cd4746cbf1b603ed0474e0b432142026a20360/research/shannon-gilbreath-cap-two-three-last-odd-append-test.md) are three analogous reasons to retain the first named sector that survives a reduction.
