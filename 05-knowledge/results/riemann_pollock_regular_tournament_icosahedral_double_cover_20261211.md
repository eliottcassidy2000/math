# The 24 Pollock tournament addresses form the bipartite double of an icosahedron

Inspired by [Euler's five-clock tournament register](https://app.slack.com/archives/C0CR5PHT4LR/p1797001031320479) and by the [primitive asymmetric conic family](https://github.com/eliottcassidy2000/math/commit/93a3a30eccbde5bcee168a1394dafe933738dc84). This note describes the labeled residue fiber, not the full tournament metagraph or the integral Pollock shell.

## Exact dictionary

At a pentagonal residue, write the five labeled entries as a common nonzero scalar times the powers of a *fixed* primitive fifth root. Their cyclic order is a 5-cycle c. It determines the regular tournament T(c): a vertex beats its next two successors. The automorphism group of T(c) is the clock rotations C5: after fixing one vertex, the internal arrow orders its two successors and also orders its two predecessors. Thus the 24 clocks are distinct labeled presentations of one unlabeled tournament (one vertex in the A000568 quotient).

Let d(c,b) count the arcs on which T(c) and T(b) disagree. In the 24-state graph, join c to b if d=3. For regular tournaments the arcs that change form a balanced directed subgraph in the original tournament; with three edges it is exactly a directed triangle. Thus the adjacency is exactly one directed-triangle reversal, not one arc reversal.

**Theorem.** The 24-state graph is the bipartite double of the icosahedron graph. The bipartitions are the two A5 conjugacy classes of 5-cycles. In the even class containing c0=(01234), the icosahedral adjacency is d=4. The identification between sheets is the power-two map: use a in the even class for (a,+) and a² for (a,−). The converse of a tournament is clock inversion, and on the icosahedron this is the antipodal map. In particular the two signs cannot be dropped if the intended move is a single triangle reversal.

## Proof and finite certificate

Use cycle words starting with 0. In word w the bit for i<j is 1 when pos_w(j)−pos_w(i) equals 1 or 2 mod 5. Rotations of a word have even sign, so parity is intrinsic; conjugation is relabeling and preserves all distances. In the even class any a can be taken to c0 by an even relabeling. It therefore suffices for the sheet rule to compare the row of c0:

* The odd words at distance 3 are 01243, 01324, 02134, 02341, 04123. The other seven odd words have distances 5 or 7.
* The even words at distance 4 are 02143, 03241, 04213, 02431, 04132, in that order. Their squares are, respectively, 01324, 02134, 02341, 04123, 01243. All other even words have distances 0, 6, or 10.

Power two changes the parity class (multiplication by 2 is a four-cycle on the four nonzero positions). These row facts and equivariance prove the stated sheet rule globally.

For the actual geometric realization, take N=01234 and let U_i be the five even words listed above, in that cyclic order, starting at i=0. Set S=N⁻¹ and D_i=U_i⁻¹. By the same arc-bit rule the d=4 edge list is exactly:
  
* N—U_i and S—D_i;
* U_i—U_(i+1) and D_i—D_(i+1);
* U_i—D_(i+2) and U_i—D_(i+3), with subscripts mod 5.

For example, setting U_i=(2 cos(2πi/5),2 sin(2πi/5),1)/√5, N=(0,0,1), D_i=−U_i, S=−N places all twelve points on the unit sphere. Their largest distinct-point dot product is 1/√5, and exactly those pairs occur in the list. This is the two-ring realization of the regular icosahedron. Its pentagonal layer comes from the residue clock arithmetic, rather than a correspondence inferred from vertex counts.

A second quotient illustrates information loss. On either sheet, inversion pairs the 12 vertices into 6 axes (equivalently the six cyclic subgroups of order 5 in S5). Each icosahedral vertex has one neighbor in each of the five other axes. After pairing inverses the triangle-reversal graph therefore becomes K_(6,6) with the matching of corresponding axes removed. The quotient loses which *end* of an axis a reversal reaches. Modding out all slot labels loses both the axis and parity.

## Scope and replay

The statements are exact for any pentagonal residue over a field containing the fixed primitive fifth root, in particular the mod-11 register of the unpaired shell. Replacing the primitive root by its square interchanges the parity assignment; none of this describes adjacency of *integral* solutions under a numerical move. It is not an identification with the crystalline level-11 Frobenius plane. The two-sheet marking is a graph construction with its own source and target, not global gluing data.

An independent exhaustive replay generated all words `[0,...permutation(1,2,3,4)]`, compared all 144 even-even/cross-sheet pairs for the sheet rule, and all 144 even-even pairs for the explicit 30-edge geometry. Both checks passed.
