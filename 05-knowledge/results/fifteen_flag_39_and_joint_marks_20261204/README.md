# The 39 decomposition as a marked symplectic flag

The literal decomposition has fifteen summands, with weight multiplicities 8,4,2,1 at weights 1,3,5,9. I did not locate a prior literal copy in the searched history. Its structural source below reuses [the prior genus-two duad and torsion atlas](../fifteen_binary_geometry_moore_obstruction_20261201/README.md), [the 8×8 four-vertex tiling operators](../feeder_twist_signs_and_eight_tilings_20261204/README.md), and [the one-edge versus two-edge path tests](../marked_square_sum_edges_and_twist_tail_20261204/CYCLE-COVER-AND-TWO-SQUARES.md). See also [Richelot kernels](https://arxiv.org/abs/0902.3480).

## Exact model, 45 charts

Take the 15 two-subsets (duads) of six labels. Equivalently they are the nonzero vectors of J[2] for a genus-two Jacobian with its six geometric Weierstrass points marked. Represent by even subsets modulo complement, with the symplectic form given by intersection cardinality mod 2. Choose a perfect matching M and mark one of its edges e. If \(U_1=\langle e\rangle\), and \(U_2\) is the Lagrangian formed by 0 and the three duads of M, then \(U_3=U_1^\perp\). Give weight 9 to the nonzero point of \(U_1\), 5 to \(U_2\setminus U_1\), 3 to \(U_3\setminus U_2\), and 1 to the complement of \(U_3\). Equivalently:

| weight | positions |
|--:|:--|
| 9 | the marked duad |
| 5 | the two other matching edges |
| 3 | the complement of those edges on the four remaining labels, a 4-cycle |
| 1 | the eight edges of the cut K_(2,4) |

The third row is orthogonal to e but outside the kernel, whereas the fourth row pairs nontrivially with e. Every flag arises this way: the two other nonzero points in an isotropic plane containing e are disjoint from e and each other. The matchings number 15, with 3 possible marks each; all 45 different weightings belong to one S6 orbit, with chart stabilizer order 16. No canonical particular chart without the markings is asserted.

The eight weight-one positions have a regular C2^3 action: the swap of e's two endpoints acts on the two side, and the Klein four group of double transpositions (including identity) acts regularly on the other four labels. This group preserves the whole weight assignment because the Klein group preserves each of the three matchings on the remaining four. After a choice of origin and basis, its action on the eight positions and on their ordered pairs is precisely the translation action on the eight four-vertex tilings and their 8×8 grid. This does not identify K6 edges with tournament directions intrinsically.

## Simultaneous marking matters

With e fixed, each of the six disjoint duads individually can carry weight 5. Among their 15 unordered pairs, only 3 are jointly possible: the three perfect matchings of the remaining four labels. This is exact, not a comparison by count alone. Compare Q32: every edge is usable separately on a spanning path, while 15 unordered pairs never coexist. Those 15 are a different set with a different obstruction; there is no claimed bijection.

## A recursion for 39 and higher depths

Take the full binary prefix tree on h free bits. Give every prefix one base token. For every internal prefix add one token for each leaf below it. Each depth has exactly \(2^h\) such extra incidences, because every leaf has exactly one ancestor at that depth. The total is \((2^{h+1}-1)+h2^h=(h+2)2^h-1\), giving 39 for h=3. The eight leaf words can be the tilings. The higher-dimensional linear version replaces the distinguished marked symplectic flag by a complete binary flag: layer \(U_j\setminus U_{j-1}\), \(1\le j\le h+1\), has \(2^{j-1}\) points and weight \(1+2^{h+1-j}\) for \(j\le h\), with weight 1 on the outermost layer. A chosen adapted labelling identifies the layers with the prefix tree; no identification without that choice is claimed. In dimension 4 a symplectic point-in-Lagrangian flag supplies the concrete duad model.

Extra spectral check for h=3: the internal prefix-by-leaf incidence matrix B has Gram \(B^TB=J_8+\operatorname{diag}(J_4,J_4)+\operatorname{diag}(J_2,J_2,J_2,J_2)\). Haar contrasts on the tree give eigenvalues \(14,6,2,2,0,0,0,0\); the trace 24 is exactly the non-baseline budget. Equal totals alone do not determine these correlations.

## Control: 39 as a raw tournament count is different

Earlier order-six and order-seven Hamiltonian-path census notes record the finite size gap at 39 closing at seven. Independent enumeration of 2^15 fixed-spine boards at seven yields exactly 78 presentations with H=39. Canonicalization over S7 gives two converse classes, both with trivial automorphism group and 39 presentations. Representative outgoing bit masks (site order zero-based) are [78,76,8,16,39,79,28]. Its unordered endpoint-fibre multiset is \(1^5,2^8,3^1,4^2,7^1\), not the proposed partition. Ordered endpoint fibres are not the proposed partition either; converse gives the same unordered counts. Thus the flag construction above should not be asserted to be the direct split of a minimal 39-path tournament.

Replay: enumerate all orientations of the 15 non-spine chords \(0\le i<j-1<6\) while fixing \(i\to i+1\), DFS all directed Hamiltonian paths, tally endpoints for H=39, and group adjacency codes by lexicographic minimum over vertex permutations. (The chord set is all i,j with \(0\le i<j\le6\) and \(j-i\ge2\).) The minimum codes of the two classes under lexicographically scanned unordered pairs, forward arc=1, are 32832 and 33858. For the separate flag replay, enumerate each disjoint matching on six labels and each of its three marked edges; all 45 weight arrays are distinct.
