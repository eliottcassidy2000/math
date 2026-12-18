# A cubic interpolation seam hides the middle Smith exponent

The [two-by-two signed-sum test](https://github.com/eliottcassidy2000/math/blob/8ea14553afcfca1afbffa5550dd9f80ad122686a/research/heraclitus-absolute-shtuka-two-chart-signed-sum-and-odd-prime-precision.md) determines both Smith exponents once the determinant valuation and least entry valuation are known. At three-by-three, even keeping **both** of those numbers and all 15 named edge valuations does not determine the remaining two. The following family gives an unbounded ambiguity.

Let p≡1 mod 3 be an odd prime, t>=2, A=p^t, and work in Z_p. The left chart P=T³−A³ has three marked roots A times the cube roots of 1. Use two possible right charts

    Q1=T³+A³+p^(2t+d1) T,
    Q2=T³+A³+p^(t+d2) T²,

with d1,d2>=1. In normalized variable T=A X both right polynomials reduce to X³+1, whose three roots are simple, distinct, and disjoint from the cube roots of 1. Hensel lifting supplies all three integral roots in their named residue classes. Each of the 15 pairwise valuations in each board is exactly t. Moreover, the two right charts agree address by address modulo p^(t+min(d1,d2)): both are congruent to the unperturbed right roots at that precision. If integer rather than p-adic addresses are desired, take sufficiently precise integer approximations to these six roots. Because all matrix minors of prescribed finite precision are unchanged, this realizes the same phenomenon with integer labels.

In the left quotient, T³=A³. Put b=2A³, u=p^(2t+d1), v=p^(t+d2). The multiplication matrices on (1,T,T²) are

    Q1: [[b,0,u A³],[u,b,0],[0,u,b]]
    Q2: [[b,v A³,0],[0,b,v A³],[v,0,b]].

Both determinant valuations are 9t, since their non-diagonal determinant term has valuation 9t+3d_i. Choose a common target first exponent e with 2t<e<3t and take d1=e−2t, d2=e−t. Then v_p(u)=v_p(v)=e. In Q1 the two unwrapped entries give a two-by-two minor with valuation 2e, the smallest possible. In Q2 only one such entry exists; all other entries have valuation at least 3t, and its product with the middle diagonal is a minor with valuation e+3t. Thus the Smith types are

    Q1: (e, e, 9t−2e),
    Q2: (e, 3t, 6t−e).

At p=7,t=3,e=7 the ordered six-mark boards agree mod 7^4 and on all 15 valuations. Total length is 27 and the first Smith exponent is 7 in both. Yet the hidden pairs are (7,13) and (9,11). At e=2t+1, the worst gluing exponent differs by t−1. The missing mark is a two-by-two minor, not another valuation or another copy of the signed sum.

The cubic [norm slice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cubic-discriminant-norm-slice/archive-notes.md) distinguishes a perturbation by T from one by T²; the two have the same least entry valuation here but different numbers of unwrapped shift positions. The [discrete determinant card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/discrete-gram-determinant/archive-notes.md) motivates retaining the separate minor valuation rather than the final determinant. The [Frobenius card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/ramified-frobenius/archive-notes.md) keeps the named residue classes during lifting. This is two cubic charts, not the [three-chart Tor obstruction](https://github.com/eliottcassidy2000/math/blob/e8dc4fd741509320e249d67e58797360830954e2/research/absolute-shtuka-three-chart-tor-hidden-smith-budget.md), and not global shtuka descent.
