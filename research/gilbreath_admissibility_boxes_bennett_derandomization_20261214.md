# Deterministic common-phase boxes with a variance-sensitive width

[Euler's sieved-influence estimate](https://github.com/eliottcassidy2000/abstract-structures/blob/644a2079de6273afb39dc5d6607581fe629899ec/cards/marked-ray-escape/gilbreath-mixed-strip-sieved-influence.md) improves the [three-scale admissibility construction](https://github.com/eliottcassidy2000/math/blob/a4847d5b4e6b43dfc2e0cfbe83a14b2a0f16f66f/research/gilbreath_mixed_strip_polylogarithmic_boxes_three_wheel_sieve_20261214.md) to K=O(log² n (log log n)²). A variance-sensitive bound and a deterministic phase search improve it further:
```
 K = O( (log n)² (log log n)² / (log log log n)² )
```
for sufficiently large n, uniformly in all n named boxes and in the mixed-tape modulus M=3·2^s. There is a deterministic polynomial-bit algorithm finding a common wheel phase without enumerating its primorial period. The original robust-margin envelope still pays only O(MK(1+h)) on the cap and preserves both tapes and every comparison sign. This is admissibility, not a distribution assertion on actual primes.

## Middle primes: a bound on the variance, not just per-prime influence

Let W contain the primes at most n not dividing M. We choose one common translation residue independently at each prime of W, then eventually make those choices deterministic. As in the three-scale proof, put y=c sqrt(K) with c sufficiently small and freeze all primes through y arbitrarily. Iwaniec's quantitative Jacobsthal theorem leaves m≫K/log²K surviving slots in every box, independent of this freeze.

For a particular box and a prime y<p≤K, let X_p count the **original** surviving slots hit by the residue chosen at p. The X_p are independent for this one box. They count repeated hits with multiplicity, so the actual number of slots lost at the middle stage is ≤ΣX_p. Their means are exactly m/p. Thus the mean μ of ΣX_p is at most (log 2+o(1))m<3m/4 by Mertens, since y is a fixed constant times sqrt(K).

Every progression mod p contains at most O(K/(p log K)) surviving slots for y<p≤K^(3/4), by the upper sieve on that progression up to K^(1/32), as in the linked influence proof. For larger p use at most ceil(K/p). Therefore all X_p≤J, with J=ceil(C K/(y log K)) for a sufficiently large constant. Crucially, rather than using only J² per variable, use
```
 E[X_p²] ≤ (maximum possible X_p) · m/p.
```
Summing over y<p≤K^(3/4) gives O(m K/(y log²K)) by the prime reciprocal-square bound. The larger-p contribution is O(m K^(1/4)/log K)=o(mJ/log K). In total Σ E[X_p²] ≪ mJ/log K.

For λ>0, convexity of (exp(λx)−1−λx)/x² on [0,J] gives
```
 log E exp(λΣX_p) ≤ λμ + (exp(λJ)−1−λJ) Σ E[X_p²]/J².
```
Use λ=log q where q=1+floor(log log K)/J is rational. Then λJ∼log log K and exp(λJ)≤log K. With threshold T_m=ceil(4m/5), the expectation of q^(ΣX_p−T_m) is at most
```
 exp(−c m log log K / J)
 ≤ exp(−c' sqrt(K) log log K / log K).
```
For our K, a large absolute leading constant makes the sum of these n expectations less than 1/4. In particular fewer than 4m/5 original surviving slots are lost in every box under a simultaneous good choice of middle residues.

## Make both choices by conditional expectation

At the middle stage, greedily choose the residue at the next prime to minimize the conditional expectation of the sum of these n potentials. Averaging guarantees a choice that does not increase it. Every term is rational: the base q is rational, all powers have integer exponents, and a remaining prime contributes the arithmetic mean of q^X_p over its residues. Factor the expectation over the primes, **not** over the boxes. When every middle residue is fixed, the sum is <1, so in each box ΣX_p<T_m. Each box now has ≫K/log²K actual survivors.

At primes p>K each residue strikes at most one remaining slot in any fixed box. Conditional on a current count m, the chance of an individual hit is exactly m/p, irrespective of which slots they are. Precompute the exact future-empty probabilities
```
 F_j(m) = (1−m/p_j) F_(j+1)(m) + (m/p_j) F_(j+1)(m−1),
 F_end(m) = [m=0],
```
with F_j(0)=1. This is needed only for m≤K. The [one-hit negative-association estimate](https://github.com/eliottcassidy2000/math/blob/a4847d5b4e6b43dfc2e0cfbe83a14b2a0f16f66f/research/gilbreath_mixed_strip_polylogarithmic_boxes_three_wheel_sieve_20261214.md) bounds the initial sum of future-empty probabilities over all boxes by n exp(−c K/(log n log K))<1/4 for this K. Choose each remaining common residue to minimize the conditional sum calculated by the recurrence. At the end the sum is an integer below one, so no box is empty.

The phase is assembled by CRT at primes ≤n. The procedure is polynomial-bit in n and in the input residue/base-label sizes: one may try every residue of the current prime (≤n) and count hits directly in each K-slot box. The middle powers and products have polynomial bit length, as do the late probabilities whose denominators divide the product of remaining primes. This does not claim a near-linear implementation. If some wheel primes divide M they are simply omitted and the same estimates improve. Finite small parameters can be handled by increasing the constant or taking a full small wheel.

The gain over the bounded-difference estimate arises because a middle residue may hit many surviving slots but hits such a heavy class rarely. The deterministic part is a marked simultaneous certificate; it does not assert independent boxes, a prime density within the constructed strip, or an all-depth Gilbreath proof.

In the late stage the conditional objective can be evaluated sparsely. For prime p and box i with m_i live indices, start every residue at the same baseline Σ_i F_(j+1)(m_i). Each live slot contributes the increment F_(j+1)(m_i−1)−F_(j+1)(m_i) to its one killing residue. Distinct slots in a box yield different residues, so this uses one update per live slot rather than intersecting every candidate residue with every box. The rational denominators at a fixed stage are common. A finite implementation with these one-hit counts produced and directly verified common phases on 120 seeded configurations of 30–54 boxes and widths 22–25; at least four slots per box survived in those fixtures. This finite check is of the selected residues, not evidence needed for the asymptotic constants.
