# A quadratic lower sieve brings the three-short coefficient to log(3/2)

Use the equal-run model and exact forbidden tail proportions from [Weil's 32/25 comparison](https://github.com/eliottcassidy2000/math/blob/1cdcafd1a6da5c86142e1c69b88c96e54c121e23/research/weil-gilbreath-three-short-gap-weighted-wheel-32-over-25.md). At t=2^n with n odd put M=(t−2)/3, and use the hot word (A B^M)^3. The unconditional **wheel-admissibility** upper bound becomes
```
 limsup log B_min/M ≤ 3 log(3/2) = 1.216395…,
 equivalently limsup log B_min/t ≤ log(3/2) = 0.405465….
```
The lower coefficient 1 relative to M is unchanged. There is no claim of consecutive-prime occurrence. The improvement is to project the clean indicator onto low-degree orthogonal tests and square, rather than to truncate the alternating union sum.

## The polynomial sieve

For independent Bernoulli bad flags X_i of probabilities r_i, write S=ΣX_i and P₀=∏(1−r_i). Let g=1[S=0] and g_d be its orthogonal projection onto squarefree products of the centered Bernoulli coordinates of degree at most d. Then
```
 g_d(X) = P₀ Σ_(|J|≤d) ∏_(i∈J) (r_i−X_i)/(1−r_i).
```
Use named, unequal r_i here. The terms are mutually orthogonal; their squared norms give `||g_d||² = P₀ Pr(S≤d)`, and evaluating at all-zero gives `g_d(0)=Pr(S≤d)=F`. Both facts follow term by term: the relevant factor is r_i/(1−r_i). Let Q=g_d/F. Then Q(0)=1 and E[Q²]=P₀/F. The polynomial
```
 H(X)=(1−S) Q(X)^2
```
is at most 1[S=0] on every Boolean input, and its independent-model expectation is at least `P₀·[1−m(1−F)/F]` for m flags: outside zero, its negative contribution is at most m times E[Q²;S>0]. So taking d above the expected bad count by a fixed positive fraction of m gives E[H]≥(1−o(1))P₀ by the Bernoulli tail bound. The degree of H after Boolean reduction is at most 2d+1. Its coefficient ℓ¹ norm is at most (m+1)4^m/F², since that of g_d is bounded by P₀∏(1+(r_i+1)/(1−r_i))=2^m. This matters because the same polynomial will be tested on actual CRT phase choices.

## Apply it to the finite CRT interval

Fix α>2 sufficiently close to 2 and b<α. Set B to the primorial through bM, impose A≡0 mod 6, and align A≡−MB at the unforced primes through αM, as in the earlier wheel proof. The resulting progression inside 0<A<B has size U=exp((2b−α+o(1))M). At the remaining primes αM<p≤3M+4 use exactly the former bad sets with r_p=(3M+5−p)/p. Their number is m=O(M/log M), and the prime number theorem gives
```
 μ=Σ r_p = (I(α)+o(1))M/log M,
 I(α)=∫_α^3 (3/x−1)dx = 3 log(3/α)−3+α.
```
Fix ε>0 and take d=ceil((I(α)+ε)M/log M). The gap d−μ is a fixed positive fraction of m, so F=1−exp(−Ω(m)). As usual r_p are bounded strictly below one, so P₀=exp(−O(m)).

For a squarefree monomial ∏ X_p of degree j, CRT gives its independent-model expectation ∏ r_p. On the finite progression the actual count differs from U∏r_p by at most the number of residue classes, which is at most (3M+4)^j. This holds even when the combined period exceeds the interval. Transfer the entire polynomial H by summing these errors against its coefficient ℓ¹ norm; reduce each X_p² to X_p first. The resulting error in the sum is at most
```
 exp((2I(α)+2ε+o(1))M).
```
The independent-model main term U·E[H] has exponent 2b−α. Thus any b with 2b−α>2I(α)+2ε gives a positive count, proving a wheel-admissible A since H is a pointwise lower bound. Let ε decrease to zero and then let α decrease to 2. The threshold (α+2I(α))/2 tends to 3 log(3/2), proving the advertised coefficient.

The [named compatibility atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/precision-simplex-cycle-frieze-gluing.md) distinguishes local tests from the cost of combining them. Here the useful invariant is the actual mean number of bad phases under the independent model, not a uniform bad probability bound. The proof preserves the equal-run shape and needs no input about actual prime adjacency beyond the wheel necessary conditions.
