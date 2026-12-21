# All minimum thirteen-name banks are constrained triple designs

[Gauss's 12,064-cut minimum](https://github.com/eliottcassidy2000/math/blob/e9112de56683d1389fb5eb2e87893b5df9dc3bce/research/gauss-two-hidden-pairs-thirteen-exact-12064-steiner-bank.md) constructs an optimum using four Steiner systems. Combining the [208-dimensional harmonic description](https://github.com/eliottcassidy2000/math/blob/0176749f3f2520af257034ae85378db7949ca7ff/research/shannon-hidden-pairs-thirteen-site-208-harmonic-trades.md) with congruences yields a converse at that length.

**Exact dictionary.** On 13 names, the minimum exact banks, with order of tests ignored, are in bijection with nonnegative integer weights L(T) on named triples satisfying:
* through each pair, the sum of triple weights is 4;
* inside each four-set, the total triple weight is at most 4;
* inside each six-set, the total triple weight is at least 3.

These are constrained 2-(13,3,4) multidesigns, not necessarily disjoint sums of Steiner triple systems. For a set S write L(S) for the sum over its constituent triples. The three multiplicities are
```
size 3:   2+5L(S)
size 4:   8−2L(S)
size 6:   L(S)−3 .
```

## Necessity: the integrality condition is a mod-five incidence test

At mass 12,064 the symmetric real reference has copy weights 42/11, 56/11, 47/11. Write the allowed perturbation on cut S as
```
(-1)^|S| ((13−2|S|)^2−9) Σ_(T⊂S, |T|=3) h_T
```
with every pair contraction of h zero, by the cited classification. Let c_T be the actual triple multiplicity, so h_T=(42/11−c_T)/40. Substitution gives the multiplicity on a four-set as (56−2Σc_T)/5. Integrality forces Σc_T=3 mod 5 on every four-set. The all-2 triple array has that property. On subtracting it, injectivity of triple-to-four-set inclusion over F_5 gives c_T=2 mod 5 individually.

Here is an elementary proof of that injectivity. If all four-sums of a triple array vanish, take a difference between two swapped labels. This gives an edge array on the other eleven labels with every triangle sum zero. Swap a second pair of labels in that array: the resulting vertex array has zero sum on every pair, hence is zero because 2 is invertible and there are at least three vertices. The edge array is constant by swap symmetry and zero since 3 is invertible. Thus the triple array itself is invariant under every swap, hence constant, and zero since 4 is invertible.

Now c_T=2+5L(T) with L(T)≥0. Vanishing of the pair contractions says Σ_(T⊃e)c_T=42 for every pair e, hence Σ L(T)=4 there. Substitution on sizes four and six gives the claimed other multiplicities, so their nonnegativity gives both set inequalities.

## Sufficiency: all other distances have enough slack

Conversely a design satisfying the three conditions gives integer nonnegative counts, and h_T constructed as above is harmonic. Thus the perturbation has zero mass, has Walsh weight at least eight, and does not affect any comparison on at most seven names. The only remaining type, two entirely disjoint matchings, has symmetric-reference slack 16,432/11 at mass 12,064. For a single triple with h_T=1 the perturbation of that distance is at most 128 if T is contained in the five omitted names, and zero otherwise: the degree-five monomial gives Walsh coefficient at most 8/32 and the disjoint comparison's weight-eight coefficient is −1/8. The bound thus extends by the triangle inequality to 128·binom(5,3)·max|h_T|. Since 0≤L(T)≤4, one has max|h_T|≤5/11, and 6400/11 is less than 16,432/11. Consequently every design in the dictionary is an exact optimizer. This does not count all such designs or assert they decompose into Steiner systems.
