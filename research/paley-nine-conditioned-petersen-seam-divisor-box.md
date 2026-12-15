# The divisor complement changes exactly four Petersen edges

The [exponent-box chart](https://github.com/eliottcassidy2000/math/blob/514285354e3a1799a0263b5833a766f01ebb2930/05-knowledge/results/trijection_reset_20261020/arithmetic.md) distinguishes two partitions of the ten nontrivial proper divisors of p²qr. The [nine-clock seam](https://github.com/eliottcassidy2000/math/blob/514285354e3a1799a0263b5833a766f01ebb2930/research/paley-nine-petersen-seam-and-vertex-degree-laws.md) and the [joint conditional seam law](https://github.com/eliottcassidy2000/math/blob/55987ddead55aff5058df26d0203ce1f302a3f11/research/paley-nine-conditional-five-seam-polynomial.md) give a new common carrier: the six-duad matching left after a second deletion, and its four seam sites.

Use the Petersen disjointness graph on the duads of {0,P,Q,R,b}. Map the three primes p,q,r to 0P,0Q,0R and their rank-three divisor complements to QR,PR,PQ respectively. Map the rank-two divisors p²,qr,pq,pr to b0,bP,bQ,bR respectively. Then q↔r is exactly the vertex permutation Q↔R on names. The rank-three and nonsquarefree classifications differ by one exchange, pqr↔p², i.e. QR↔b0. This realizes the count F=U+S as a named seam exchange; it does not identify the divisor partial order with graph adjacency. As in the earlier archive, the literal U term is a tagged copy since primes are already squarefree.

The arithmetic involution d↦N/d acts by complementary duads on the six-duad core and acts on seam labels by π=(0 P)(Q R). In the original graph the site bj sees the three core duads avoiding j; after transporting by the involution it sees the three duads containing π(j). These two triple neighborhoods overlap in exactly two because all four sites move. Thus exactly four old edges are removed and four new edges added, with all three matching edges unchanged. This is the minimum possible number of old edges to remove among extensions of core complementation by permutations of the four seam sites: a moved site loses one and a fixed site loses three.

## Named repair polynomial

Form the union of the two Petersen graphs. Give common edges weight 1 and the eight edges belonging to exactly one chart weight x. The spanning-tree polynomial is
```
576 x + 3264 x² + 6784 x³ + 6144 x⁴ + 2048 x⁵.
```
Thus the equal-size partitions can never share a repair tree using only edges common to both charts. A minimum reconciliation uses one single-chart edge, with exactly 576 choices of tree. Total count is 18,816 at x=1.

Replay with the alphabet 0,1,2,3,4 representing 0,P,Q,R,b. List all ten duads in lexicographic order, then the involution acts on their zero-based indices by [7,5,4,6,2,1,3,0,9,8]. For each unordered index pair i,j set a=1 if their duads are disjoint, b=1 if the image duads are disjoint. Use edge weight ab+x(a+b−2ab); sum incident weights to get each diagonal, and negate the weights off diagonal. Drop the last row and column. Its determinant has degree at most nine and the exact evaluations at x=0,1,...,9 are
```
0,18816,232320,1209600,4158720,11172480,25474176,51663360,95961600,166458240.
```
These values certify the coefficients by interpolation. Also, the 11 common edges leave 2 components, so the need for a chart-specific edge is visible geometrically. The second-moment message is literal: keeping only one marginal or the split 3+4+3 cannot tell which graph supplies a particular edge.

The same conditioned seam has univariate law X_b=7+Bin(3,2/5)+Bin(4,1/2). Given the first minimum seam, its five attachments supply 1+Bin(4,1/2). For the internal uniform Petersen tree, eliminating the four independent b-sites in the weighted Laplacian gives nonconstant eigenvalues 2+4x/3 (three complement-odd directions on the six-duad core) and 2x (two complement-even directions); the four outside factors supply x⁴. Normalizing gives 6+Bin(3,2/5). This agrees with the joint law cited above; the new distinction is the arithmetic transport and exact cost of its named defect.

## Same edge count, different gluing: involution versus four-cycle

For arbitrary seam permutation π the number of lost old edges is 4+2·#Fix(π), so a double transposition and a four-cycle both retain eleven old edges. Nevertheless their common graphs are different. For the double transposition (01)(23) the two duads 01 and 23 form a separate component. For π=(0123), the common edges form two five-cycles
```
02—34—01—23—14—02
13—04—12—03—24—13
```
joined by the bridge 02—13. Here 4 denotes b. This follows by intersecting the old rule “e avoids j” with the transported rule “e contains π(j)” and retaining the core matching. Thus this chart shares 25 spanning trees with the original, without changing the number of shared edges. Among seam permutations, connectivity therefore forces a four-cycle: fixed sites give isolated vertices, and a double transposition leaves the isolated matching edge. In particular an exact arithmetic involution in this carrier cannot share a whole tree; changing its return from order two to order four can. This gives a concrete Klein-four-versus-cyclic-four distinction at equal scalar overlap.
