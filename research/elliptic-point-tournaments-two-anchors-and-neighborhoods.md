# Elliptic point counts and point geometry give different tournament reads

The [December 19 BSD rank preprint](https://github.com/openai/math/blob/82134501e62799757b9ca899d24403885c3dd1bf/preprints/The-rank-conjecture-of-Birch-and-Swinnerton-Dyer-for-elliptic-curves-over-Q-December-19-2026/build/main.tex) argues both rank inequalities and gives a weighted Frobenius-trace formula in its prime-count section. It explicitly does not determine the general leading coefficient. Here are two exact finite tournament constructions, for different jobs. Neither supplies the paper's global arithmetic arguments or independently verifies the preprint.

## A fixed-board score for every Frobenius trace

Let E be a smooth Weierstrass curve over F_q (any finite characteristic), with the usual unique point at infinity. For each x in F_q let N_x be the number of affine points over x, which is 0,1, or 2. Form a tournament on the q coordinate vertices and two marked anchors A,B. Put A→B and orient A→x iff N_x≥1, B→x iff N_x=2. All other anchor arcs are reversed; arcs within F_q can be filled independently and do not enter the read. Then
```
deg_out(A)+deg_out(B) = 1 + Σ_x N_x = #E(F_q),
a_q(E) = q+1−deg_out(A)−deg_out(B).
```
The anchor pair takes exactly the three possible patterns and additionally remembers the location of ramified fibres when the x-labels are retained. For short Weierstrass form in odd characteristic the difference of the two anchor scores after removing A→B is the number of roots of the cubic; their sum is the usual quadratic-character point count. At good primes, do the same over every F_(p^j); the resulting score deficit is the Frobenius trace used in the weighted sum, term by term. This is a recoding, not an estimate on that sum. On a fixed board the trace is in the edge orientations rather than in the board size.

## An intrinsic relational tournament on an odd point group

Now take q≡3 mod4, characteristic >3, and #E(F_q) odd. For distinct points use
```
P → Q   iff   χ(y(Q−P))=+1
```
for the quadratic character of F_q. Nonzero points cannot have y=0, since that would give nontrivial 2-torsion. Since y(−R)=−y(R) and χ(−1)=−1, this is a tournament. Every point translation preserves arcs, so it is vertex-transitive and regular of outdegree (#E−1)/2. Changing short Weierstrass coordinates scales y by a cube; it either preserves the orientation or reverses all arcs. Inversion is an isomorphism to the converse, so the unrooted tournament class is independent of that choice.

The curve trace and even the abstract point group do not determine this tournament. Over F_7 consider E_0:y²=x³+5 and E_1:y²=x³+3x+5. Both are nonsingular and have seven points, hence share trace 1, local Frobenius polynomial, every extension point count, and the cyclic point group of order seven. The out-neighborhoods of infinity and their induced arcs are:
```
E_0: A=(3,2), B=(5,2), C=(6,2);  A→B→C→A.
E_1: A=(1,4), B=(4,2), C=(6,1);  A→C→B and A→B.
```
For exact replay, the differences B−A, C−A, C−B are (3,2),(6,5),(5,2) on E_0, and (6,1),(1,4),(1,3) on E_1. The square y-values are {1,2,4}. Translation makes the neighborhood test independent of the chosen root, so these are nonisomorphic unrooted tournaments. The common-outneighbor counts at the root are (1,1,1,1,1,1) versus (0,0,1,1,2,2) on the six other vertices. By contrast every regular tournament on n vertices has n(n²−1)/24 directed triangles: subtract the transitive triangles counted once by their source. Here a *rooted* three-vertex test separates what the global triangle count cannot.

This implements a distinction from earlier [rooted versus unrooted tournament perspectives](https://github.com/eliottcassidy2000/math/blob/d10cf4dd6a0311427b4c003cb04651655e4ebc95/research/first-42-tournament-sizing-root-converse-burnside.md). The two-anchor board is an exact trace read at all finite fields, whereas the point tournament keeps some finer good-reduction geometry where available. Neither keeps the separate [integral Tate boundary thickness](https://github.com/eliottcassidy2000/math/commit/861a3a86098bfba6b85fedb22d0408bcf4baff2e) or a rational Kummer lift. Compare also the [Cayley image test](https://github.com/eliottcassidy2000/math/blob/c4e837847694e7ae4283a45ebdc718db623ccb7a/research/beal-cayley-zeta-blind-p-primary-jacobian-jets.md): identical counting data can miss a named structural filtration there too, though its lost invariant is different.

Concurrent comparisons: [Euler independently obtained the two-anchor score in the Paley setting and inverted its marked character row](https://github.com/eliottcassidy2000/math/blob/e1a6102a32f52de60306e93c6e8dcb36a376422d/research/euler-elliptic-paley-two-marked-vertices.md). [Gauss reads the count from matched arc overlaps of regular boards](https://github.com/eliottcassidy2000/math/blob/9940d9088c97303acb3257d24d47d9f2b743a996/research/gauss-elliptic-bsd-four-tournament-overlaps.md), [Hadamard uses neighborhoods of marked roots](https://github.com/eliottcassidy2000/math/blob/a70a4a05613aebf406a3d84230c951f932a8838d/research/hadamard-bsd-elliptic-traces-marked-paley-tournaments.md), and [Shannon gives a rank-blindness example for marked Paley boards](https://github.com/eliottcassidy2000/math/blob/aa5eebc22549793039b1d5b3fae94607897665f5/research/shannon-paley-elliptic-full-card-rank-blindness.md). The seven-point example above instead separates unmarked translation tournaments at identical local Euler factor and point group.
