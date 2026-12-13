# The CRT policy's success probability scales both cluster-span bounds

For A203069 let B={−30,−28,−24,−18,−16,−10,−6,−4,0,6,12}. A center requires the eleven values p+B to be prime and has two composite collars p−36 and p−34. A **certificate policy** is any fixed finite deterministic decision tree that reads center residues modulo primes and declares success only if it has exhibited a divisor for each named collar. The choice of next prime may depend on all prior replies. Let W be the finite union of primes the policy can read, and write
```
P = Pr(policy certifies both | the core survives all primes in W)
```
in the exact independent CRT model. Assume P>0. Let Δ_policy(k) be the least span of k modularly admissible centers that can all be certified by that policy under one common translation. Then
```
  1/(2^11 · 11! · S · P) ≤ liminf Δ_policy(k)/(k(log k)^11)
                         ≤ limsup Δ_policy(k)/(k(log k)^11)
                         ≤ exp(11γ)/(S · P),
  S = ∏_p (1−ν(p)/p)(1−1/p)^(-11),  ν(p)=|B mod p|.
```
The lower bound applies to actual certified double misses too; the upper is a construction in the modular model. Under Dickson's conjecture the constructed patterns have infinitely many translates of actual double misses. This does not assert the two constants are equal or identify the exact optimal span ratio between policies.

This strengthens [the order-of-growth bound](https://github.com/eliottcassidy2000/math/blob/d6f1c3ddb7491d3f409653b7b3d1e394fe735929/research/erdos_a203069_double_miss_cluster_span_order_20261213.md) and [Littlewood's singular-series bounds without a prescribed policy](https://github.com/eliottcassidy2000/math/blob/b8f6554bebfb8a5bb8ccb2811406faa00a46e63a/research/littlewood_a203069_cluster_singular_series_and_fourier_sieve_20261213.md). It transfers the named-probe results to a genuine packing parameter: [Shannon](https://github.com/eliottcassidy2000/math/commit/ad79267fb10494ff92e9f8d040caa5374521e882) and [Cauchy](https://github.com/eliottcassidy2000/math/commit/c2ac12fbd17eeb9763beaa6efb57263aa7e44551) give 61/252 for the best three-query adaptive policy versus 7/36 fixed. The multiplier on both span constants is therefore 49/61 for adaptive versus fixed. Requiring the 11-and-13 wheel certificate gives P=1/9, and the factor nine applies to both proved endpoints, not just to the construction.

## Lower bound: freeze the finite CRT policy first

Put M=∏_(p∈W)p and V_W=∏_(p∈W)(1−ν(p)/p). The set D of residues modulo M that pass the core and succeed in the decision tree has size M V_W P. Shift all centers by a representative of their common certifying translation, so every center belongs to D modulo M. For each prime outside W choose one residue omitted by the joint admissible core. In any class x≡c mod M, write x=c+M v. Each p outside W still forbids exactly ν(p) distinct classes of v, since multiplication by M is invertible there. For actual prime centers use the natural forbidden classes and discard the O(Q+30) small centers whose required primes can equal sieve primes up to Q.

In each fixed class apply the arithmetic large sieve, as in the linked singular-series argument, with all primes in W removed. Its denominator is G_W(Q)=Σ_(d≤Q, (d,M)=1)g(d), where g is squarefree multiplicative and g(p)=ν(p)/(p−ν(p)). Factoring the Dirichlet series by ζ(1+s)^11 gives a remainder with absolutely summable coefficients at s=0. Removing the local factor 1+g(p) at p∈W multiplies its value at zero by V_W. Hence
```
G_W(Q) ~ (V_W/S) (log Q)^11 / 11!.
```
Equivalently, convolve with τ₁₁(n)/n and use elementary iterated harmonic summation. Taking Q=⌊√(L/M)/log(L/M)⌋ for an interval of length L gives an upper count in the class of at most
```
(2^11 · 11! · S/V_W + o(1)) (L/M)/(log L)^11 .
```
Sum over D. The V_W factor cancels and the total is at most (2^11 · 11! · S · P + o(1)) L/(log L)^11. The proof is uniform in the omitted classes and interval location for each fixed finite policy.

## Upper bound: jointly retain the core and the policy certificate

Consider N consecutive integer center offsets t. For each prime p≤11k choose a uniform residue of the common origin, independently. For k large, this includes W. Retain t if its core survives every such p and its policy succeeds on the shifted residues at W. For a fixed t, its relative residue is uniform at each prime. Thus its joint success probability is exactly
```
P · ∏_(p≤11k)(1−ν(p)/p)
  = (P S exp(−11γ)+o(1))/(log k)^11.
```
The asymptotic is [Mertens' product estimate, stated in Lichtman, Theorem 1.1](https://arxiv.org/abs/2002.03361). Averaging gives at least k retained offsets for N just above the upper coefficient in the theorem. If desired, derandomize by revealing origin residues one prime at a time and maximizing the conditional expected number of final survivors. The policy's two collar flags, not just a single generic hit flag, enter this conditional score.

Keep any k survivors. The selected residues certify admissibility for p≤11k, and at most 11k distinct required offsets cannot exhaust a larger prime. CRT gives a common progression for the origin preserving every selected residue and therefore each witnessed collar divisor. Its sufficiently large translates make those collars composite. Dickson's conjecture for the remaining eleven-prime constraints at the k centers gives the conditional infinite realization.

For numerical scale, the series S for this core is between 6889 and 6890 (the elementary tail of Σ_p O(p⁻²) after p=10⁶ bounds the log error by 0.000061). Thus exp(11γ)/S is about 0.08304 before any policy penalty. No numerical estimate is needed in the proof.
