# All proper Gaussian marginals can miss a single full-height coordinate

The [three-column same-quota gap](./absolute-shtuka-gaussian-pairs-and-quotas-not-height.md) has an exact n-column form, with arbitrary marked shifts and a sharp extremum in a natural conditional sign model. In particular **even all (n−1)-variable laws**, not merely all pairs, can agree with independent standard Gaussians while the full mark has a different expected maximum. This is a statement about what the lower marginal constraints alone determine.

Let H_1,…,H_n be independent half-normal magnitudes. Conditional on H, suppose every proper subset of the n signs is uniform, without making any additional independence assumption on the full sign vector. Then necessarily its conditional law has the form
```
Pr(S=s | H) = 2^(−n) [1+η(H)∏ s_i],   |η(H)|≤1.
```
This follows by Fourier expansion on the sign cube: each proper nonconstant sign character has zero expectation, leaving only the full product. Conversely every measurable η in this range defines such a law. Each proper subset of the full Gaussian coordinates X_i=S_i H_i is therefore independent standard Gaussian; integrating out the unobserved signs kills the extra term pointwise, even when η depends on all the magnitudes.

## Exact shifted height and sharpness in this class

At real marked shifts β_i, form the intersection
```
I(H,β) = ∩_i [β_i−H_i, β_i+H_i).
```
Compare with independent signs conditional on the magnitudes. At a threshold t the parity term in the conditional maximum CDF is
```
2^(−n) η(H) ∏_i [1_(β_i+H_i≤t) − 1_(β_i−H_i≤t)]
 = (−1)^n 2^(−n) η(H) 1_(t∈I(H,β)).
```
Integrating the CDF difference, with the opposite sign for the mean, gives
```
E max_i(β_i+X_i) − E max_i(β_i+X_i^ind)
 = (−1)^(n+1) 2^(−n) E[η(H)|I(H,β)|].
```
The intersection has finite mean length. Thus constant parity η=±1 gives the **sharp upper and lower heights for every shift β simultaneously** in this conditional-sign class. At any finite shifts the gap is strictly positive because the half-normal magnitudes can all be large enough to give a common interval of positive length. An optimizer for one shift only needs the corresponding parity almost surely on the event that the intersection is nonempty.

At zero shifts the two extreme laws are exchangeable, so every winning quota is exactly 1/n in both. Their height separation becomes
```
2^(2−n) E min_i H_i.
```
Either extreme moves the independent height by half that amount. This recovers the three-column gap and shows why it persists even with all proper joint laws. The quantity that prices it is the common overlap of all shifted intervals, not the sum of pair overlaps.

The [sharp three-column quota region](./absolute-shtuka-gaussian-pair-data-sharp-three-column-quota-region.md) concerns a much larger family of couplings and its variation in winning probabilities; the present sharpness is only within the stated conditional-sign family. The [rank-one greedy shift comparison](./absolute-shtuka-height-shift-rank-coarea-tournament-gradient.md) identifies the equal quotas with the gradient at the marked zero shift, not at every shift. The [four-state XOR overlap](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/rule90-four-state-overlap-gram.md) is a separate literal binary model for why the highest parity character can be invisible under projections. No assertion is made that these examples satisfy any additional source axioms.
