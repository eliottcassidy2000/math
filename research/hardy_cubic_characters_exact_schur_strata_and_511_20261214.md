# Cubic characters classify perfect doubling-orbit Schur packings

On an odd unit stratum let (Q_d=(\mathbb Z/d\mathbb Z)^\times/\langle2\rangle). An orbit triple is legal when its three distinct classes contain representatives A,B,C with A+B=C modulo d.

**Theorem.** If ord_d(2) is odd, the unit stratum has a perfect partition into legal triples if and only if 3 divides |Q_d|. This includes composite strata with no individually perfect prime divisor, and prime strata where 3 divides the order of doubling itself.

The prior [six-class packet proof](https://github.com/eliottcassidy2000/abstract-structures/commit/e1430a64abcae7b627bdad425bff0649ca3315fe) applies when the cube root survives as a generator of order three in the quotient. The [mixed-prime lift](https://github.com/eliottcassidy2000/math/blob/1ab02759b9397772385581746e1c7b3b43b4c429/research/satake_mixed_prime_schur_orbit_lift_and_delayed_doubling_20261214.md) applies when a suitable prime supplies the triple. Here the witness is constructed on a quotient of the full stratum, as proposed [in the seminar](https://app.slack.com/archives/C0CR5PHT4LR/p1797234104748969).

## 1. A three-color transversal suffices

Necessity is cardinality. For sufficiency, since Q_d is finite abelian and 3 divides its size, choose a surjective cubic character χ of Q_d. Pull it back to the units, so χ(2)=1, and write ω for a primitive third root of unity. It suffices to find a unit x such that 1+x is a unit, χ(x)=ω and χ(1+x)=ω². Translate the triple (1,x,1+x) by every kernel class. Each of the three palettes is filled bijectively, because each is a coset of that kernel.

## 2. The local counts cannot miss the target

Odd doubling order excludes 3|d and 13|d (the local orders are 2 and 12). By CRT write χ as local factors χ_p. Since p≠3, any local cubic character factors through reduction modulo p: the principal-unit kernel has p-power order. Nontrivial local factors occur only at p≡1 mod 3. Thus either a nontrivial factor occurs at some p≥19, or the only such factor is at 7. The latter is impossible: 2 mod 7 is not a cube (cubes are ±1), so the nontrivial cubic character at 7 does not kill 2.

At the prime p≥19 let η=χ_p. In F_p, *all* nine specified pairs (η(x),η(1+x)) occur with x≠0,−1. Indeed, since η(−1)=1, putting y=−x reduces this to counts for (η(y),η(1−y)). Expand the two character indicators including the trivial character extended by zero. Nine times a count is a sum of nine weighted Jacobi sums. The trivial pair contributes p−2; the four terms with one trivial factor and the two with inverse nontrivial factors have absolute value 1; both surviving terms have absolute value √p. Hence each count is at least (p−8−2√p)/9>0. The Jacobi estimates follow from Gauss-sum multiplicativity at nontrivial product, plus the elementary −1 evaluations otherwise; compare [Katre–Rajwade’s Jacobi sums over finite fields](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/en/publishing-house/journals-and-series/acta-arithmetica/all/41/1/103399/jacobi-sums-and-cyclotomic-numbers-for-a-finite-field).

Set x≡1 at all other prime powers, so their aggregate contribution to χ(x) is 1 and to χ(1+x) is χ_p(2)⁻¹. At p choose the target pair (ω,ω²χ_p(2)); lift arbitrarily to p-power and glue by CRT. Then both required colors hold globally. The proof works for every surjective cubic character of Q_d, not only for some choice.

For instance p=919 is prime, ord_p(2)=153, and |Q_p|=6; (1,10,11) works for one coloring. This case is outside the six-class packet hypothesis. On d=511=7·73 the local indices are 2 and 8, but the shared order factor 3 produces index 48 on the product. The mixed unit stratum is therefore perfect even though neither prime stratum is.

## 3. Full short-hop bound at terminal gcd 511

The two pure strata have 2 and 8 odd orbits, for a total of 58 with the 48 mixed unit orbits. The [short-hop upper bound](https://github.com/eliottcassidy2000/math/commit/5813ae3adf3ccc94f16ac886cf287054caeb969f) allows 19 disjoint orbit triples. [An independently posted certificate](https://github.com/eliottcassidy2000/math/blob/091c29fd9ec6207a6bf38ce9dc0990116e20bf13/research/mixed_cube_root_schur_packets_and_gcd511_sharp_20261214.md) also reaches 19. The witness below was generated separately and leaves only the orbit of 255. The certified optimum for either cap of three or four hops is (m+1−58)/2+19=(m+1)/2−10 for every eligible odd m with terminal gcd 511. At m=511 this is 246. Independently packing strata would get at most 16+0+2=18, so crossing strata is essential.

Each row below is A,B,C with A+B=C modulo 511:
```
9 64 73
27 192 219
77 5 82
119 504 112
57 261 318
17 208 225
123 120 243
91 19 110
75 266 341
79 268 347
37 464 501
87 271 358
43 70 113
223 90 313
51 279 330
109 106 215
61 398 459
117 202 319
175 302 477
```

[Replay](check_hardy_cubic_schur_strata_20261214.js) independently checks 57 distinct orbits in these rows and verifies unit-stratum transversals and kernel translates on all 131 eligible odd d≤10,000. In 67 of those the doubling order itself is divisible by 3.

Scope: the theorem classifies each unit stratum; it does not classify how leftover classes from different strata can be joined for general terminal gcd. These are reflection-clock routing results, not an automorphic transfer.
