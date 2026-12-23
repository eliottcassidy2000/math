# A two-periodic exact structure at five, and the all-order Kneser comparison

Rotation 64/223, 038. Abstract inspiration only: group, lattice and code are distinct realizations. No cipher/key recovery or public-key construction. This is finite graph cohomology.

Let Q_n=F2^{E(K_n)}/Cut(K_n) and P_n=F2^{E(KG(n,2))}/Cut(KG(n,2)), n≥5; c=binom(n−1,2)=dim Q_n. Define F from tournament orientation *differences* to signed Kneser seams by the four cross comparisons on disjoint duads; define G by sending a seam to the four edges of its K2,2 in K_n. Both descend: F maps every vertex cut to zero already on edge coordinates; G sends the incident star of a duad D to (n−3) times the K_n cut of D. They are S_n-equivariant.

## The exceptional size-five complex
At n=5, Q and P both have 64 elements. F rank1 by the previous session: each single edge gives the all-negative seam class. G rank5 by the general calculation below. GF=0 since all 15 seams give each K5 edge six times. FG=0 since every seam has four comparisons (even weight). Thus
    ... → Q --F→ P --G→ Q --F→ P --G→ Q → ...
is exact at every term: ranks sum to six, consecutive compositions vanish. It is an exact periodic cohomology comparison, not an identification of the two 64-address carriers.

More strongly every S5-equivariant **linear** Q→P is either zero or F; every S5-equivariant linear P→Q is zero or G. Restricting to A5 doubles each Hom dimension to two, but all three nonzero forward maps still have rank1 and all three reverse maps rank5. Even arbitrary equivariant bijections are impossible: orbit size multisets differ.
| action | Q orbit sizes | P orbit sizes |
|---|---|---|
| S5 | 1,1,10,10,12,15,15 | 1,1,2,15,15,30 |
| A5 | 1,1,6,6,10,10,15,15 | 1,1,1,1,15,15,15,15 |

Finite exact replay for equivariance: use lexicographic edges, canonical minimum integer representative modulo cut masks. Greedily select independent quotient basis masks in ascending unit-edge order. Q basis [1,2,4,16,32,128]; P basis [1,2,8,16,64,128]. Four adjacent transpositions act by binary-coordinate column masks:
Q: [1,8,16,2,4,32]; [2,1,4,8,32,16]; [1,4,2,16,8,32]; [1,2,7,8,25,42].
P: [1,2,16,31,4,54]; [4,8,1,2,16,48]; [1,3,16,32,4,8]; [2,1,8,4,31,54].
Solve 36-variable homogeneous linear equations X A_i=B_i X over F2. S5 ranks of systems are 35 in either direction; A5 uses products of first-second and third-fourth transpositions, rank34. Physical maps have columns F=[21,21,21,21,21,21], G=[30,20,45,36,51,34]. A5 forward nonzero columns constant 21,46,59 respectively; the additional reverse matrices have columns [18,15,12,43,33,23] and [12,27,33,15,18,53], both rank5. Orbits obtained by closure under the above generators. These statements use linear relabeling on orientation differences, not the affine action on actual orientations.

## All n≥6: the exception disappears in one direction
Claim: ker F is exactly the one-dimensional constant-edge class. If F(x) is a cut, its sum on the triangle of any three pairwise disjoint duads vanishes. For a fixed six-set this says the three internal matching edge labels sum to the total label on the six-set. Comparing matchings sharing one pair gives zero sum on every 4-cycle, since any four vertices admit two spare ones. Zero on all 4-cycles forces x_uv=a_u+a_v+d: choose a root r and use x_ij+x_ir+x_jr constant for all pairs i,j outside r (compare pairs sharing one index by a 4-cycle). Conversely this form clearly has zero cross comparison. Thus rank F=c−1. The all-ones class is nonzero (a triangle cannot be all cut edges).

G image before quotient is span of 4-cycles, exactly the even-weight cycle space of K_n. Indeed triangles span the cycle space; differences of triangles sharing an edge are 4-cycles, and the triangle adjacency graph is connected, so all even sums of triangles lie in the span. Dimension c−1. For odd n the cut and cycle spaces intersect trivially (the complete graph Laplacian over F2 is I+J). For even n the intersection is cuts of even-sized shores, dimension n−2, all with even edge weight. Hence rank G=c−1 for odd n, and c−n+1 for even n.

GF=0 on the quotient for every n≥5. On raw K_n edges, G F has off-diagonal coefficient n−3 for adjacent edges and two for disjoint edges, diagonal (n−2)(n−3). For odd n it vanishes; for even n it is line-graph adjacency equal over F2 to vertex-incidence transpose times incidence, whose image is cuts.

For n≥6, rank(FG)=rank G−1 if n≡1 or 2 mod4, otherwise rank G. Because the sole kernel generator of F is all-ones, for odd n this lies in image G iff its total edge weight is even (n≡1 mod4). For even n, a cut must be added to make it a cycle, and precisely odd shore size does it; the resulting weight parity is n/2+1, even iff n≡2 mod4.

| n | dim Q | dim P | rank F | rank G | rank GF | rank FG |
|---:|---:|---:|---:|---:|---:|---:|
|5|6|6|1|5|0|0|
|6|10|31|9|5|0|4|
|7|15|85|14|14|0|14|
|8|21|183|20|14|0|14|
|9|28|343|27|27|0|26|
|10|36|586|35|27|0|26|
|11|45|936|44|44|0|44|
Independent direct binary incidence rank checks through order 11. The exceptional exact period two exists at the dual 64 counts and breaks at the next order, although one composite always stays zero.

## Archive and peer links
- [Elementwise versus joint equivariant section](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/equivariant-fibers-elementwise-section-versus-joint-linear.md): ours fails even at the equivariant set level by orbit sizes.
- [Exterior simplex decoder conductor](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/atlas/equivariant-decoder-conductor-tournament-exterior.md): full rank alone is no guarantee of symmetry-compatible section.
- [Equivariant recursion carrier orbits](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/equivariant-recursion-carrier-orbits.md), Hardy's [geodesic carrier proof](https://github.com/eliottcassidy2000/math/blob/03d8b050836ace0e17e8cb44967d2aaeec2bfab2/research/hardy-tournament-hypergraph-geodesic-equivariant-recursion.md): averaging a smaller group need not repair the rank defect, as our A5 result shows explicitly.
- [Previous 64 signed-cover census](euclid-crypto037-petersen-signed-cover-determinants.md): same natural maps explain why surface geometry needs extra marks.

This does not identify tournament counts with absolute shtukas or settle Chan–Pak. It gives a literal odd/even, dual-size and two-periodic module distinction with a proven finite cutoff.
