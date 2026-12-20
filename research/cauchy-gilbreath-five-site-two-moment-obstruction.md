# A five-site collision defeats every fixed weighted-average menu on the two-moment chart

This extends the scope audit of [Littlewood's four-site near-quadratic construction](https://github.com/eliottcassidy2000/math/commit/6e26a230ad4cfe2cf60160d85a17267ce8b32368) and [Euclid's independent chart](https://github.com/eliottcassidy2000/abstract-structures/commit/25893a17b4f83509aff962ae3c6e0613649e1663). Their four-site theorem is unchanged. At five sites, eliminating a fixed finite menu of weighted three-point averages is no longer enough to guarantee distinct entries on the modular parabola, for *any* fixed prime congruence class.

For every integer h>=4 use parameters

    (x0,x1,x2,x3,x4) = (0,1,3h²−3h+1,3h²−2h+1,3h²).

The coefficient stencil c=(-1,1,2,-3,1) annihilates their degrees zero, one and two. For the last identity put b=x2, x3=b+h and x4=b+3h−1: the quadratic combination is 6h²−6h−2b+2=0. The linear combination is zero by the same substitution. Consequently for arbitrarily large primes p>(3h²)² the modular chart A(x)=Lp x+[x²]_p for any fixed positive integer L preserves this exact relation, since the square never wraps. This works regardless of the congruence class of p; one can additionally require x4<p/32. It also gives arbitrarily large witness parameters.

To see the actual absolute-value chamber, name the four chart gaps a,b',c',d. The parameter gaps are 1, 3h²−3h, h, 2h−1 respectively, so for sufficient p the chart gaps satisfy b'>c'>a and d>c'. The linear relation reads d−c'=c'−a. The first difference row of the gap row is (b'−a,b'−c',d−c'), and the first entry of its next row is exactly c'−a=d−c'. Thus this is a genuine repeated magnitude, not merely an equation appearing under a wrong comparison sign.

No fixed finite set of positive rational gap ratios can cut out these examples for all large h. For any triple other than (x2,x3,x4), its two consecutive gaps have different polynomial degrees (one bounded or of degree one, the other of degree two), so their ratio tends to zero or infinity. For (x2,x3,x4), the ratio is (2h−1)/h, distinct for all h; its reduced total weight is 3h−1. For example h=4 gives (0,1,37,41,48), for which the smallest reduced total weight among all ten triples is 10, already beyond the four-site menu of weight eight. Translating/scaling the chart values does not change the collision.

The mark lost by the two-moment test is precise: the third moment of this stencil is 3h²(9h²−10h+3), by expansion, and is nonzero for h>=4. A third moment blocks this family but is not a proven five-site construction. Nor have we shown that every specific same-norm digit shell contains one of these witnesses. The statement rules out the implication from a bounded three-point menu plus the two-moment chart alone.

### Archive crosswalk

- [Session 199's digital source net](https://github.com/eliottcassidy2000/math/blob/ee99ed472c3411cecf8003e303924941da766401/session199/digital-source-net/PROOF.md) uses a separate zero-run correction: an exact marked statistic can differ even where its leading digital projection agrees.
- [Odd-cycle packing and scaffold Burnside](https://github.com/eliottcassidy2000/math/blob/6e85ac32e58e41d8a84f62121d03547ebc7e4981/05-knowledge/results/chanpak_h9_cycle_metagraph_20261114/PACKING_BURNSIDE.md) keeps marks lost under quotienting; here the explicit comparison chamber has to be kept rather than treating every stencil zero as a board collision.
- [September's additive Gilbreath comparison](https://github.com/eliottcassidy2000/math/blob/acd10b369791be51c5a222f8dca97476005630b4/05-knowledge/results/collatz_oscillation_gilbreath_20260926.md) distinguishes a parity carrier from the magnitude defects. This collision is about magnitudes; it is not a claim about the prime-2 wall, all prime adjacency, or the optimum five-site host exponent.

Integer replay checked both vanishing moments, the cubic formula, and the stated comparison chamber for h=4 through 1000. The identities above give the all-h assertion.
