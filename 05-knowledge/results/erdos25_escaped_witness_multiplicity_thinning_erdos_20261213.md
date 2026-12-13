# Erdős #25: thinning detects escaping witnesses even on already covered points

**PROVED reduction, not a resolution.** The unrestricted question is equivalent to saying that no active witness multiplicity escapes to large moduli in a harmonic limit after the visible witness pattern is retained. An escape may be invisible in the unthinned union because the same integer already has a small witness; a fixed independent thinning detects it.

This builds on [the excess-to-oscillation reduction and lower bound under thinning](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/erdos25_excess_heredity_and_thinning_erdos_20261210.md) and [the guard-independent startup residual](https://github.com/eliottcassidy2000/math/blob/ff5654f0c8dfbb98e7b8fe1a3732f83857c8aaaa/research/erdos25_startup_residual_is_canonical_modulo_density_zero_20261213.md). Like [the marked phase transfer](https://github.com/eliottcassidy2000/math/blob/761f3df8e9ec81214061f4e8227ab40b93959d23/01-canon/theorems/THM-4581-haar-coalescence-affinely-related-collatz-orbits-merge-almost-surely.md), retain the limiting mark and the sampling law separately. The latter analogy is structural; no Collatz result is used.

## The marked harmonic limit

Index the distinct moduli by m, with each activation threshold at least m. At n let B(n) be the binary vector of active witnesses and V(n) their total number. Along any cutoff subsequence on which the harmonic empirical laws of (B(n),V(n)) converge weakly, call the limit ν. Such subsequences exist by compactness of the binary product times the one-point compactification of the nonnegative integers. Write (B,V) for the coordinates under ν, and W=Σ_m B_m including the value ∞.

The B-marginal is the Haar law of the unactivated witness vector: every finite prefix has a periodic pattern after its last activation. Also V≥W almost surely, since V≥Σ_{m≤K} B_m is a closed condition for each K. The event V>W (necessarily W finite) is the escaping-multiplicity event. For the unthinned union, the excess at this subsequence is just ν(W=0,V>0), since 1_{V>0} is continuous in the count compactification.

## Exact thinned law

Retain rules independently with probability p in (0,1), let q=1−p, and denote the retained set of indices by J. The normalized harmonic reading of the retained union converges in L² of J along the chosen sequence, with a further deterministic subsequence giving almost sure convergence. Its limit exceeds the Haar union mass of that same retained board by
```
Δ(J) = ∫_{W<∞} 1{B has no retained witness} (1−q^(V−W)) dν.
```
Here q^∞=0. In particular the averaged excess is
```
E Δ(J) = ∫(q^W−q^V) dν.
```
This is strictly positive iff there is an escaping-multiplicity event of positive ν-measure. For W=0 it gives the previous lower bound p times the escape mass; it also detects excess hidden beneath any finite positive number of Haar witnesses.

**Proof.** Condition on retaining the first K physical moduli (equivalently the decisions for m≤K). The conditional miss probability at n is the indicator that none of the retained prefix rules hits, times q raised to V(n)−Σ_{m≤K} B_m(n). This test is continuous in the empirical state, including at V=∞ with value zero. Its normalized harmonic average therefore converges for every retained prefix. The uniform tail variance of the normalized hit reading is ≤Σ_{m>K}m^(−2): flipping the bit of rule m changes the reading by at most 1/m, because the kth hit m-period progression lies at or above km. Orthogonal martingale increments or the bounded-difference variance argument gives the bound. Thus the readings have an L² limit once the limiting conditional miss probabilities converge as K grows.

For W finite the prefix sum eventually equals W, giving the limit integrand 1{B has no retained witness}q^(V−W). For W infinite, independent p-retention hits the infinite B-support almost surely; Fubini gives this simultaneously for ν-almost every such B for almost every J. Bounded convergence applies, and the limit is also in L² of J. The Haar miss probability for that same J has integrand 1{B has no retained witness}; it too is zero on the W-infinite part. Subtraction gives the first formula and averaging the second. L² convergence supplies a deterministic further sequence of cutoffs with summable squared errors and hence almost sure convergence.

## Equivalent formulation and a possible proof target

If an escaping-multiplicity event has positive measure, then for *any fixed* p∈(0,1) a positive-probability set of retained boards has positive excess along a subsequence. The previous excess-to-oscillation reduction then gives a single-residue counterexample to the existence question from at least one retained board. Conversely, if every such marked harmonic limit for every board has V=W almost surely, all cutoffs have the expected Haar hit density: otherwise extract a marked limit along an excess subsequence. Thus this stronger-looking total-count tightness problem is equivalent to unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25), in its universal form.

For a finite-cut formulation, write V_X(n) for the total active count (at n≤X), and W_K(n) for the count contributed by moduli ≤K. For each fixed nonnegative integer M, set E_(K,M)={W_K(n)≤M and V_X(n)>W_K(n)}. No escapes in any limit is equivalent to lim_(K→∞) limsup_(X→∞) h_X(E_(K,M))=0 for every M. The tests are clopen in the compact marked state and decrease in K for fixed M. If their upper averages stay positive, choose cutoffs X_j with the K=j test positive, extract a weak limit, and use monotonicity to retain that mass at every fixed K and hence in its intersection. Conversely any positive escaping event has a positive subset with W≤M for some M, forcing those upper averages to stay positive. In particular, a positive answer to the universal conjecture would imply that the integers with exactly j active witnesses have logarithmic densities equal to the Haar probabilities of exactly j witnesses, for every finite j. The entire marked law, not just the zero-count indicator, would stabilize. An integer already covered by earlier rules must not be thrown away before this multiplicity test; those integers can matter after thinning. This formulation supplies no nonzero escape and no uniform tightness proof.
