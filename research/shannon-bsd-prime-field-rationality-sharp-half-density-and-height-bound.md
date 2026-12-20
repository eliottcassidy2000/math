# Sharp half-density rationality test for Chapter 15

**Source.** The proposed BSD proof's [Lemma 15.10, Chapter 15.7](https://github.com/openai/math/blob/82134501e62799757b9ca899d24403885c3dd1bf/preprints/The-rank-conjecture-of-Birch-and-Swinnerton-Dyer-for-elliptic-curves-over-Q-December-19-2026/build/main.tex#L61470-L61530) first identifies a fixed algebraic point, then bounds the prime-field kernel fraction by the relative local-degree sector weight. For a coordinate α generating F=Q(α), put d=[F:Q] and a_p=# degree-one primes above p (outside a finite bad set). Its inequality is λ_p≤a_p/d. The source uses λ_p≥0.98 at every sufficiently large p and a counting-ideals contradiction. Here we isolate the arithmetic step and show exactly how many primes can be discarded, even if their certified kernel fractions vary.

## Theorem: aggregate marked evidence suffices

Let 0≤λ_p≤1 be any certified weights with λ_p≤a_p/d outside finitely many p. We may set λ_p=0 at every untested prime. Then

    limsup_(X→∞) (Σ_{p≤X} λ_p/p)/(Σ_{p≤X} 1/p) ≤ 1/d.

In particular, a limsup strictly above 1/2 forces d=1. More generally above 1/k forces d≤k−1. No Chebotarev or distribution of individual splitting types is required.

Here is an elementary proof using the source's linear ideal count. If A_F(T)=# integral nonzero ideals of norm≤T ≤ C_F T, then for real s>1 partial summation gives ζ_F(s)≤ C_F s/(s−1). Its Euler product with positive terms gives Σ_p a_p p^(−s)≤log ζ_F(s). For X>e choose s=1+1/(log X · loglog X). Every p≤X then satisfies p^(s−1)≤exp(1/loglog X). Consequently

    Σ_{p≤X} a_p/p
       ≤ exp(1/loglog X) log(C_F s/(s−1))
       ≤ loglog X + logloglog X + O_F(1).

For completeness the denominator is asymptotic to loglog X by the same upper bound with F=Q and a lower bound from the finite Euler product over p≤X: it includes all integer reciprocal terms with n≤X, and taking logarithms changes ∑1/p by a bounded contribution from higher prime powers. The result follows after dividing by d. Finitely many discarded primes change only a bounded reciprocal mass.

Thus retaining the manuscript's κ=0.98 kernel fraction on a tested set of upper harmonic density δ suffices when κδ>1/2, that is δ>25/49. This replaces the all-large-prime requirement in this *rationality step alone*, assuming the same fixed support and local-degree bound have already been established. It does not weaken the hypotheses used earlier to construct the point.

## Sharpness and the two-pencil split

The constant 1/2 is sharp. For F=Q(i), a_p is 2 on primes p≡1 mod4 and 0 on p≡3 mod4. Its ideal count is asymptotic to πX/4 by counting Gaussian lattice points up to units; Gaussian integers are Euclidean, hence every nonzero ideal is principal. The partial Euler product over rational primes p≤X contains all ideals of norm≤X, whose reciprocal sum exceeds a constant times log X. Taking logarithms yields Σ a_p/p≥loglog X−O(1), since prime ideals of residue degree≥2 and higher powers contribute a bounded total. Together with the upper bound above this proves that splitting primes have harmonic density 1/2. The weights a_p/2 attain exactly 1/2 but i is irrational.

This also has a concrete elliptic-pencils example: E:y²=x³−x−1, point (0,i). The curve is nonsingular (discriminant −368). The x-pencil is rational at every prime; the y-pencil's prime-field sector is all or nothing according to splitting in Q(i). Hence the average of the two ideal sector fractions is exactly 3/4 asymptotically, while the point is nonrational. If the harmonic aggregate of (λ_{x,p}+λ_{y,p})/2 is strictly above 3/4 along a subsequence, then each coordinate's harmonic aggregate is strictly above 1/2 along that same subsequence, forcing both coordinates rational. Separate coordinate tests can of course use different subsequences. This is why merely counting successful pencil reads or pooling their common mass can miss the named second coordinate.

## A completely explicit finite-height certificate

The source's ideal-count bound can be made explicit for an integral primitive generator α with degree d and monic minimal polynomial of coefficient height H≥1. All conjugates have |α_i|≤1+H by the elementary root bound. Put

    C = [d(1+H)^(d−1)]^d,
    D_F = 3^d (C+1)^(d(d+1)/2+1).

Given integral ideal I of norm N≤X, the integer coefficient box {0,...,floor(N^(1/d))}^d maps via 1,α,...,α^(d−1) to more than N candidate elements. Two have equal residues modulo I. Their nonzero difference u belongs to I, has coefficient magnitudes ≤N^(1/d), and norm |N_F/Q(u)|≤C N. There are at most 3^d X possibilities for u. The integral ideal J=(u)I^−1 has norm ≤C. The additive subgroup underlying J is a sublattice of rank d in the integral lattice O_F. Hermite normal form gives at most j^(d(d+1)/2) such sublattices of index j (each triangular entry bounded by j), hence at most (C+1)^(d(d+1)/2+1) for j≤C. The pair (u,J) determines I. Therefore A_F(X)≤D_F X.

For a rational algebraic generator, clear denominators first and use the resulting integral generator and its height. Exclude the finite primes at which the local-degree comparison is not valid. For every s>1 and every X,

    d Σ_(p≤X, good tested) λ_p/p
      ≤ X^(s−1) log(D_F s/(s−1)).

If only upper bounds d≤d_max and H≤H_max are known, substitute the monotone D bound obtained from d_max,H_max. If the actual certified test sum strictly exceeds half the right-hand side, every nonrational field in that bounded-height family is impossible. This is a finite (very conservative) certificate, not an efficient algorithm for finding the point; unlike the asymptotic rationality test it explicitly prices a height bound.

## Archive connections and scope

- [Paley half-prime trace alias](https://github.com/eliottcassidy2000/math/blob/a4a2e0bdc7add144c550af97ed05eb4d50bd2984/research/riemann-paley-half-prime-traces-isogeny-and-cm-rank-alias.md): a half-prime bank can preserve genuine arithmetic ambiguity. Here the sharp half arises from degree weights in the field test rather than a trace alias.
- [Mazur cusp archive](https://github.com/eliottcassidy2000/math/commit/9c0a0c9a47c373b95e9d0118e6156193cbc09e5c): distinguish named residue sectors rather than treating a local rational coordinate as the full point.
- [Prime splitting archive](https://github.com/eliottcassidy2000/math/commit/72c0036ad82d82387c3220848ac5b389100703f0): arithmetic relational data is priced by local degrees; a density argument is robust to which specific good primes supply the marks.

The theorem and finite bound are ordinary number theory. They only apply to the BSD argument after the fixed algebraic point and uniform sector inequality are justified. Neither the manuscript's global comparison theorem nor its point-realization step is independently established here.
