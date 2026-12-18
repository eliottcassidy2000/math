# A sharp hidden Smith band in the four-mark dyadic gluing test

The [four-mark gluing alias](https://github.com/eliottcassidy2000/math/blob/69408cadf822e413f1efbef0939299dcc872edd2/research/absolute-shtuka-marked-polynomial-gluing-smith-seam.md) hides a one-bit difference at its original scale. In the same marked interpolation model the hidden difference can be arbitrarily large, and its exact interaction with read precision is computable.

Fix t>=2, write A=2^t, and use the left chart (0,A) and the right chart (2A,VA), with V≡3 mod 4. Take V positive if the four real labels are also to stay in their displayed increasing order. The six pairwise valuations are fixed: the two internal valuations are t, and the four cross valuations are (t+1,t,t,t+1). In R=Z_2 set P=T(T−A) and Q=(T−2A)(T−VA). On basis (1,T) of R[T]/P, multiplication by Q is

    [[2VA², 0], [−A(V+1), A²(V−1)]].

Both diagonal valuations are 2t+1. If d=v₂(V+1), the two Smith exponents are therefore

    (min(t+d,2t+1), 4t+2 − min(t+d,2t+1)).

The first exponent is the minimum entry valuation and the sum is the resultant valuation. The signed coefficient of T carries precisely the missing bit depth.

## Exact ambiguity remaining at precision N

Suppose N>=t+2, and read the ordered labels modulo 2^N alongside all six edge valuations. If the read exposes a nonzero digit in V+1 with d<N−t, that digit fixes the Smith pair already. Otherwise the remaining first exponents run through every integer from min(N,2t+1) to 2t+1: choose V=2^d−1 for the distinct unsaturated choices and take d>=t+1 for the saturated pair. They all agree on the entire read. Thus the maximal remaining variation in the worst gluing exponent is exactly

    max(0, 2t+1−N).

The universal precision for the Smith pair in this family is 2t+1, and even precision 2t leaves an ambiguity. At the initial precision N=t+2 the hidden variation is t−1, although the local special-fiber jet algebra, the complete valuation board, and the total length 4t+2 all agree. At t=2, choosing V=3,7 reproduces the original (4,6)/(5,5) example. At t=10, V=3 and V=2047 agree to twelve address bits but give (12,30) and (21,21), a nine-bit difference in worst gluing cost. An exhaustive finite check at any fixed t is unnecessary: the chosen V exposes the first nonzero digit at exactly the displayed depth.

The [torsion fork card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/torsion-quotient-forks/archive-notes.md) separates equal order from equal group structure; the [pair-of-pants gluing card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/pants-boundary-gluing/archive-notes.md) asks for one composable seam instead of separately lifted boundary observations; the [Frobenius card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/ramified-frobenius/archive-notes.md) distinguishes a transported marked polynomial from a pointwise residue picture. The valuation-only loss here is a theorem for an auxiliary integral overlap, not a new property of the released Lean definition or a construction of a global absolute shtuka.
