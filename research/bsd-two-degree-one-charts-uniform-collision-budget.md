# Two fixed degree-(d+1) charts bound common exceptional primes independently of the translate

The [one-degree common-bundle repair](https://github.com/eliottcassidy2000/math/blob/5fcaee825effcccf95bfc5e933ba5f2d9fcaaa96/research/bsd-translation-common-bundle-one-degree-two-charts.md) leaves one rational basepoint, and [Euler's marked difference height](https://github.com/eliottcassidy2000/math/blob/eebb567bafc21a27b4f0db0e44f18c68b8a889d4/research/euler-bsd-one-degree-basepoint-exception-height.md) prices its lost primes for a fixed chart. That height can grow with translation. If the comparison allows a choice between **two fixed bundle classes of the same degree d+1**, the primes lost to *both* charts instead have a height budget independent of the translate. The choice can be made once per rational prime for all conjugates of the mark, not separately at each named place. This is a basepoint result only, not a global arithmetic comparison.

## Simultaneous collision is a marked difference of conjugates

Let P have field degree D and conjugates P_i in a normal closure M. Choose two degree-(d+1) bundles with group-law classes Lambda_1,Lambda_2, and put T=Lambda_2−Lambda_1. On the translated pencil at S their basepoints B_1(S),B_2(S) differ by T independently of S. Say that a chart fails at a good rational prime if its basepoint meets *some* reduced conjugate of the marked point. Fix one place of M above p. Since the basepoints and S are rational, allowing different places above p is equivalent to allowing all conjugates in this one place.

If both charts fail, there exist i,j such that
```
P_j − P_i ≡ T
```
at that place. The same formula holds if every mark is transported by -S, since this shift cancels in the difference. Thus the union of bad primes for each chart can change with S, but their intersection is contained in the same fixed set of primes for every rational S. Conversely the congruence need not cause failure, because neither absolute basepoint need lie on the marked reductions.

The rational elements of the exact conjugate-difference set are the finite group A of rational translations realized by Aut_Q(Q(P)). For the only nontrivial direction of this statement, if σ_j P−σ_i P=T is rational, the two embedded coordinate fields agree because translation by T is a rational isomorphism. Transporting through σ_i gives an automorphism g of Q(P) with gP=P+T. The other implication follows from the definition. Hence choosing T outside A makes every point Q_ij=P_j−P_i−T nonzero. This is always possible when E(Q) is infinite, for example with a point of infinite order. On a rank-zero curve the same argument applies whenever a rational choice outside A exists.

## A field-degree budget that does not use the full normal closure degree

Choose one representative Q_O=P_j−P_i−T for each Galois orbit O of ordered pairs (i,j). Its field degree D_O is at most |O|, including the diagonal orbit representing -T. At a good prime where both charts fail, some conjugate of one of these nonzero Q_O reduces to O_E. Applying the exact pole-of-order-two height budget in its own coordinate field and summing gives
```
Σ_(common collision primes) log p ≤ (1/2) Σ_O D_O h(x(Q_O)).
```
The latter is independent of S, and Σ_O D_O≤D². In particular the lost weighted tail above cutoff U is at most this budget divided by U, uniformly even if S varies. This improves the dependence on the translation for collision losses only; it says nothing about the changing height of the two augmented section families or about choosing their arithmetic comparison at each prime.

## Scope and fixed-chart tradeoff

This trades an extra *bundle class* for the extra *degree* in the [two-chart construction](https://github.com/eliottcassidy2000/math/blob/5fcaee825effcccf95bfc5e933ba5f2d9fcaaa96/research/bsd-translation-common-bundle-one-degree-two-charts.md). With one fixed bundle, degree d+2 is still needed if the charts must cover every point. If a finite family of distinct translated marks must use one common chart at a prime, compare every pair of the entire marked list after including its specific shifts; the uniform formula stated above is for one translate at a time and all its conjugates.

* [Pair-sum torsion exceptions](https://github.com/eliottcassidy2000/math/blob/288580442190ba1718fc3af32e40ac6d5689738e/research/bsd-secant-translation-torsion-fibers-and-uniform-reduction.md): the translating subgroup A appears again, now as the exact forbidden set of differences between global bundle classes.
* [Named split-sector comparison](https://github.com/eliottcassidy2000/math/blob/7efcf390dce1c05fd2a20c87e8178b2878dba898/research/gauss-bsd-rationality-named-sector-double-coset.md): simultaneous failures can hit different conjugates. The normal-closure argument keeps them named and only charges the smaller pair-orbit fields.
* [Observation gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): two views can lose different coordinates. To certify their joint loss, keep the overlap displacement, not a maximum of their separate losses.
