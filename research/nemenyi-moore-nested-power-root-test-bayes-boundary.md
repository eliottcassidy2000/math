# The root-support test is Bayes-optimal for nested prime powers, not all nested powers

The [cross-power root-test rate](https://github.com/eliottcassidy2000/math/blob/938c3a9daec8e91f9a1e28e7d6b3f925ebb34e26/research/moore-cross-power-root-test-sharp-rate.md) concerns the explicit decision to accept the larger power law whenever the named return has such a root. For equal priors and nested prime powers pᵃ,pᵇ (0≤a<b), that test is in fact optimal at every n. This need not hold for nested composite powers, even with identical prime support.

## Optimality at one prime

Fix a named permutation σ and write R_r(σ) for its number of r-th roots in S_n. The probability of σ under the r-power law is R_r(σ)/n!. The same likelihood comparison holds for a conjugacy class, since its class size multiplies both probabilities.

Roots preserve the decomposition into packets of output cycles of the same length ℓ. One root cycle joining j of these ℓ-cycles is possible exactly if gcd(ℓj,r)=j. It can be formed in (j−1)!ℓ^(j−1) ways: order the component cycles cyclically and choose their offsets relative to one reference. More explicitly, the relative shifts have one sum constraint modulo ℓ so that stepping j times acts as the inverse of r/j modulo ℓ on every component cycle. Thus the possible packet sizes and weights are otherwise independent of r.

If p∤ℓ, the allowed packet sizes for r=pᵃ are 1,p,…,pᵃ, a subset of those for pᵇ; hence the latter root count dominates on that slice. If p|ℓ, every packet must have exactly g=pᵃ for the first law and h=pᵇ for the second. With c output cycles and h|c, the count with packet size g is
```
L_g(c) = c! ℓ^(c−c/g) / (g^(c/g)(c/g)!).
```
Put h=gd and c=hu. Then
```
L_h(c)/L_g(c) = (ℓg)^((d−1)u) · (du)!/(d^u u!) ≥ 1,
```
where the factorial quotient is the product of the positive integers ≤du not divisible by d. Therefore R_(pᵇ)(σ)≥R_(pᵃ)(σ) everywhere on the pᵇ-power support. Outside it the second probability is zero. This proves the likelihood rule exactly, including ties, and gives equal-prior optimal error
```
(1/2) Pr(U_n^(pᵃ) admits a pᵇ-th root).
```
In particular the sharp error exponent n^(−p^(−a−1)) from the linked packet law is optimal, not merely an upper bound, for this nested family.

## Why divisibility alone is insufficient

For a fixed σ consisting of four transpositions, cubic roots permit packet sizes 1 and 3, giving 1+4·2!·2²=33 roots. Sixth roots permit sizes 2 and 6, giving only 3·2²=12. The pure support test has strictly worse risk than the likelihood rule on this positive-mass class. The phenomenon persists with identical prime support: for eight transpositions, sixth roots give 216,720 and twelfth roots give 80,640. Indeed the sixth-root packets are size 2 and 6, with either four pairs or one sextuple and one pair; twelfth roots allow size 4 and 12, leaving just two quadruples. The same counterexamples occur at infinitely many larger sizes by adjoining one distinct cycle of length coprime to both exponents; that separate slice has exactly one root for either exponent.

The composite examples only disprove exact optimality of the support rule; they do not determine the best large-n exponent for those pairs. This is a finite permutation palette decision problem, not an arithmetic bound on primes.
