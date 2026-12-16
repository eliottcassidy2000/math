# The entropy of balanced prime-power arithmetic menus

The [odd-divisor classification](https://github.com/eliottcassidy2000/math/blob/2a95b71e3ecff3186d03eb65d8f37a3ef518f928/research/mondrian-prime-power-balanced-port-exact-menu-ideals.md) identifies distinct integral menus at driver drop p^k with the order ideals of [1,k] under d≼e iff e/d is an odd positive integer. Let I(k) count these menus. The maximal number of independent probes was 2k/3+O(1), but the logarithm of the *total* number of menus is strictly larger. The count does not involve p.

**Theorem.** The limit H=lim (log₂ I(k))/k exists and is computable by finite poset counts with an explicit truncation error. In particular,
```
0.74466166… = 2/3+(2/15)log₂(3/2) ≤ H
H ≤ (4/9) Σ_{j≥1} 3^{1−j} log₂(j+1) = 0.83837583….
```

## Two transparent bounds

On the top interval (k/5,k], the only possible odd factor between distinct indices is 3. The pairs are exactly {d,3d} for k/5<d≤k/3, pairwise disjoint; everything else is isolated. Each pair has three ideals, against two choices if only its upper member were retained. This gives the lower bound from the k−⌊k/3⌋ upper sites and the ⌊k/3⌋−⌊k/5⌋ pairs. Every ideal on the top interval extends uniquely by taking its *minimal* downward closure in [1,k], so counting there does not introduce fictitious menus. For the upper bound forget all requirements except the 3-multiple chains. Each chain of size j has j+1 ideals, and there are (4/9)k 3^{1−j}+O(1) such chains (bases not divisible by 3 in (k/3^j,k/3^{j−1}]). The tail after j=J contributes O(k 3^(-J)log(J+2)) because there are at most k/3^(J−1) starting points with sufficiently long chains. This proves the displayed series bound.

## Convergent algorithm

Let L≥3 be any integer and let I_L(k) count ideals in the induced tail (k/L,k]. Then
```
I_L(k) ≤ I(k) ≤ 2^floor(k/L) I_L(k).
```
Every comparison on this tail has odd ratio less than L. Write each index as r·s, with s smooth over the set P of odd primes at most L, and r coprime to their product. Comparisons preserve r, so log₂ I_L(k) is the sum, over permitted r, of a function of x=r/k: the logarithm of the number of ideals among smooth s with 1/L < xs ≤1. For x≥δ>0 this function is a bounded step function with finitely many explicitly rational breaks, at 1/s and 1/(Ls) for s≤1/δ. If the product of primes in P is W, the allowed r have periodic density φ(W)/W. The normalized sum over r/k≥δ therefore converges to φ(W)/W times this step-function integral over [δ,1].

The ignored terms divided by k are at most
```
δ · #{s smooth : s ≤ M} + Σ_{s smooth, s>M} 1/s
```
for every cutoff M. Indeed each such omitted term contributes at most its number of available smooth indices; for a fixed small s there are at most δk stems and for a fixed large s at most k/s. The tail sum is computable and tends to zero by the finite Euler product ∏_{p∈P}(1−1/p)⁻¹. First choose M large and then δ small. Thus H_L=lim (log₂ I_L(k))/k exists with an explicit finite approximation. The limsup and liminf of the full sequence differ by at most 1/L for every L, giving H and the enclosure H_L≤H≤H_L+1/L. This counts arithmetic menus, not arrangements of coupled seams. In particular it does not confer a packing or forced menu for a square.

The cutoff is analogous to separating a named wheel from a common large-prime remainder: truncation removes limited information, while fixed small-prime fibers are exact rather than modeled as independent. No primality or prime-gap conjecture enters the count.
