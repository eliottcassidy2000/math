# Exact quartic edit bands: stars, matchings, and the first overlap scale

This extends [Euler's first two shells and edit stability](https://github.com/eliottcassidy2000/math/commit/fff751e1102415aa82fbe95088f77a90bbc9b291). It addresses the full four-cycle sign bank; [Gauss's optimal rooted sparse bank](https://github.com/eliottcassidy2000/math/commit/e0aed462816c25132a6679b21765f5a0ff3c69ae) is a distinct, complementary question.

For a ratio of two tournament signings, choose a representative and let G be its graph of flipped arcs, with t edges. Let A be the number of pairs of edges meeting at one vertex, P the number of non-induced unoriented three-edge simple paths, and C the number of four-cycles in G. Write Q=(n−2)(n−3). The exact four-cycle sign distance is

    D(G) = tQ − 4 binom(t,2) − 2(n−5)A + 4(P−2C).

Indeed, if c edges of a given cycle are flipped, its parity is c−2 binom(c,2)+4 binom(c,3)−8 binom(c,4). One edge is in Q ambient cycles; an adjacent pair is in n−3 and a disjoint pair in two. A triple contributing to the third term is exactly a three-edge path and determines the ambient cycle uniquely. The fourth term counts the flipped four-cycles.

## Sharp t-edge envelopes

For n≥6,
    
    D(G) ≥ L_t := t(n−3)(n−1−t).

When a t-edge star fits, this is attained by it. For t≥2 equality forces every edge pair to meet, because n−5>0 and P≥4C: each flipped four-cycle contains four different paths, and each path completes to at most one such cycle. A pairwise-intersecting set of edges is a star or the three edges of a triangle; both attain equality. So the triangle tie at three flips persists at arbitrarily large order, as an equality of profiles, quite apart from the six-vertex accident in the second shell.

For n>t+3 and t≥2,

    D(G) ≤ U_t := tQ − 4 binom(t,2),

with equality exactly for a matching if one fits. In fact 2P≤(t−2)A: every path uses two adjacent edge pairs, and a given adjacent pair can extend to such a path using at most t−2 third edges. Consequently D(G)≤U_t−2(n−t−3)A, proving the claim.

If 2t<n−1 and n≥5, every t-edge representative is minimal and unique in its labeled class: any nonidentity switch/reversal mask is a nonzero cut or the complement of a cut, of weight at least n−1. Thus when 2t<n−1 and n>t+3 the endpoints above are exact extrema of the **minimal** t-edit band. They require no search over representatives.

## Where successive edit bands stop separating

When t and t+1 both meet the preceding size conditions, the gap between the bottom of the next band and the top of the previous band is exactly

    L_(t+1) − U_t = (n−3)(n−2−t(t+1)) + 2t(t−1).

A positive gap means every (t+1)-edit distance is greater than every t-edit distance; a negative gap exhibits an actual inversion, from a (t+1)-edge star and a t-edge matching. A zero gap gives a tie. No assertion is made that each integer between the endpoints is realized. In particular the order where distance stops organizing integer edit counts is governed by t of size √n, not by a linear fraction of n. For t≥3 and n≥2t+4 (so both sizes are in range), the exact transition is n=t(t+1)+1. At n=t(t+1) the gap is 6−4t<0, and at n=t(t+1)+1 it is (t−1)(t−2)>0 and increases thereafter. At the lower endpoint n=2t+4 the gap is −(2t+1)(t−2)(t+1)+2t(t−1)<0; convexity in n excludes another positive segment between the two negative endpoints. Thus in this range there is no integer tie, and the inversion persists for every n below the transition. For fixed t and sufficiently large n, all distances inside the band are ordered by decreasing A and then increasing P−2C. These two small graph statistics, together with t, are a complete exact distance index; only the last one is sensitive to the shape of a length-three path once pair contacts are fixed. For instance a three-edge star plus a disjoint edge and a four-edge path both have t=4 and A=3, but the path has P=2 and the other graph P=0, changing the quartic distance by 8 at every order where both graphs are minimal.

For example, n≥8 guarantees the first three positive weights are Q, 2(n−3)², and 2Q−4; the third consists exactly of disjoint pairs. Here is a verification of the cutoff. Use Euler's stronger spectral bound t(1−t/N)≤4D/[n(n−1)] with N=binom(n−1,2), and t≤N/2. At D≤2Q−4 and n=8,9,10,11,12 this bounds t by 5 (substitute t=6). For n≥13 it bounds t by 9: N≥66 and 10(1−10/N)>8, while the right side is less than 8. On [3,5] when 9≤n≤12, and on [3,9] when n≥13, concavity in t shows both endpoints of L_t exceed 2Q−4. For n=8 only t=5 remains. The exact formula there gives D≥110−6A, so D≤56 requires A≥9. Five edges cannot have exactly one disjoint pair: for disjoint ab and cd, all three other edges would need to be cross edges between {a,b} and {c,d}, and any three such cross edges contain a second disjoint pair. Thus A=10 and the five edges are a star, not minimal since switching its center replaces five edges by two.

## Archive bridges

- [Cubic aliquot bracket](https://github.com/eliottcassidy2000/math/commit/ae467a7c9f32d846c1b4e75f6660c26479924cc6): two-level stationary shapes make a two-sided inequality exact. Here concentrating contacts in a star and separating them in a matching are the two endpoint shapes.
- [The four-cycle overlap in a seventh trace](https://github.com/eliottcassidy2000/math/commit/bc2b71cbfb014a7b3bdb7b7c297b418d5693a620): the higher overlap term carries information not present in the separate densities. Here the pair term omits the entire P−2C correction.
- [Niemeier/Leech deep-hole traces](https://github.com/eliottcassidy2000/math/commit/3213e32330252f94b2065f2f660569a7b1451279): agreement of most graded data does not identify the exceptional grade. Here the same edit count and pair-contact count can still leave a different final contribution.
