# The 36th rail, hexagonal restrictions, and a growing guarded +2 switch

This extends the [mixed simplex and 36/57 shelf](MIXED-SIMPLEX-BASES.md), the [fifteen-prime \(23\to25\) matching](../tournament_fifteen_boundary_20261205/README.md), and the earlier [hexagonal slicing theorem](../hexagonal_moore_cycle_axes_20261201/README.md). [Replay](hexagonal-matching-replay.mjs): the default runs the matching certificate; use the full flag for the 100-million and hexagonal prefix scans.

## 1. Where rank 36 actually does work

Let \(S_d(j)=\binom{j+d-1}{d}\) with \(S_d(0)=0\). The five-term basis uses one value each from \(d=2,3,6,18,36\). In the unrestricted triangular version, the \(2,3,6,18\) basis already covers \(0\le N\le100\,000\,000\) in the expanded scan, so a positive use of rank 36 needs a sharper test.

* Retain only the first four rank-18 offsets \(0,1,19,190\). There are 14 uncovered targets through 100 million without rank 36; **all 14 are repaired** with the rank-36 rail. For example, at \(13\,777\,560\) the exact tuple is \(13\,517\,400+260\,130+28+1+1\), with the final two units supplied independently by ranks 18 and 36. Thus this first repair can be explained as extra unit capacity, not as an intrinsically large 36-dimensional summand.
* Replace the triangular rail by its odd-index subsequence, the **hexagonal numbers** \(H_j=T_{2j-1}=j(2j-1)\), retaining zero. With full ranks \(3,6,18\) there are **exactly two holes** through 20 million, \(9280\) and \(65223\). Rank 36 repairs **both**. Each can use the nonunit \(S_{36}(2)=37\), with the rank-18 term zero:
\[
9280=9180+56+7+0+37,\qquad
65223=20301+32509+12376+0+37.
\]
The first terms are \(H_{68},H_{101}\), respectively. The augmented hexagonal basis has no holes in this tested prefix. This is finite coverage, not an assertion about all integers.

The missing interleaved triangular entries \(T_{2j}\) sit \(2j\) above \(H_j\) and \(2j+1\) below \(H_{j+1}\). In the simplex direction these are adjacent tetrahedral increments: \(S_3(k)-S_3(k-1)=T_k\). Pairing the skipped and retained increments gives
\[
T_{2j-1}+T_{2j}=4j^2,\qquad S_3(2n)=4\sum_{j=1}^n j^2.
\]
Thus one hexagonal rail loses some exact heights, but the two interlaced rails together form a square staircase. The hexagonal rail itself permutes the residues modulo \(2^a\): \(H_x-H_y=(x-y)(2x+2y-1)\). At odd moduli, restricting a triangular index to be odd does not lose any residue attained by the full triangular row (choose the index parity independently). Hence one hexagonal plus one tetrahedral number still hits **every residue mod every modulus**, using the earlier triangular+tetrahedral argument for odd factors. These actual two-term sums still have density zero. The first difference between the two rails here concerns exact height coverage, not congruence coverage.

## 2. An infinite protected matching family, with exact starting height

Use the earlier six-vertex pair \(A,B\) with backward-edge masks 270 and 1374 in lexicographic edge order. It shares \(0\to1\to2\to3\to4\to5\), has 23 and 25 Hamiltonian paths, and reverses the perfect matching \(05,13,24\). The original square-divisor-sum data on the marked six vertices remain exactly those in the old note.

Append \(m=2k\) vertices, \(k\ge1\), as a single homogeneous module \(M\). Every module vertex beats \(X=\{0,1,3,4\}\) and loses to core vertices 2 and 5. In the first tournament the order inside \(M\) is the increasing order with every adjacent pair swapped; in the second it is increasing. Both internal tournaments are transitive. The change reverses the old perfect matching and all \(k\) new pairs, hence is a perfect matching on the full \(6+2k\) vertices.

**Both guards remain visible.** In the reference order with the new vertices appended, the first board has all odd backward degrees and the second has all even backward degrees. At an old vertex the new contribution is either 0 or \(2k\); on a new vertex the contribution from the core is four, and the internal backward degree is one before and zero after. A common Hamiltonian path avoiding the matching is
\[
6,8,\ldots,2k+4,\ 0,1,2,\ 7,9,\ldots,2k+5,\ 3,4,5.
\]
The number of flips is minimal for a parity-changing move on that many vertices, since every vertex must be incident to a flipped arc. The marked core still has its actual old fifteen-prime square-\(\sigma\) guard; the *enlarged* board retains constant parity, not an asserted extension of the same divisor-sum labels to all its new edges. If an integer squareclass certificate for all new edges is desired, take \(n-1\) independent prime tags \(q_i\) and set the last tag to their product. Label edge \(ij\) by \(q_iq_j\). The product of the backward-edge tags is a square iff the entire parity vector is constant. This is a distinct arithmetic readout, not an enlarged square-\(\sigma\) theorem.

**Exact start, not just exact gain.** For either six-vertex core, take a permutation of the six vertices and choose the internal or end gaps in which the module is visited. An internal gap between \(i,j\) is allowed exactly when \(i\) beats the module and the module beats \(j\); in a gap-free position the core arc \(i\to j\) must exist. Check end gaps by the one contact they require. The allowed patterns of \(r\) nonempty gaps have counts:
\[
\begin{array}{c|rrrr}
 &r=0&r=1&r=2&r=3\\\hline
 A&23&89&91&24\\
 B&25&91&91&24 .
\end{array}
\]
There are no larger patterns; the replay checks all \(6!\cdot2^7\) candidates by the stated rule. For \(m>0\), an allowed \(r\)-gap pattern permits exactly \(r!\left\{\begin{smallmatrix}m\\r\end{smallmatrix}\right\}\) assignments of the module's vertices to the gaps (each nonempty), because the order within a gap is uniquely transitive. This is independent of which of the two internal orders is used. In particular **only the one-gap channel changes**. Substituting the two- and three-gap counts \(2^m-2,\ 3^m-3\cdot2^m+3\) shows
\[
H_k=24\cdot9^k+19\cdot4^k-21
\quad\longmapsto\quad H_k+2 .
\]
The first heights are \(271,2227,18691\), growing without bound. The competing scales are 9 and 4, exactly the ratio \(9/4\), but these are packet counts, not a proof about either Collatz or matrix multiplication. Applying the formula at \(k=0\) would give the wrong start: the base case has no module and uses the separate zero-gap column \(23\to25\).

The family is extremely sparse (only logarithmically many heights up to a bound), so it gives exact starting-height control **on its explicit rail**, not a selector for arbitrary prescribed heights or a Chan–Pak proof. In particular \(H_k\equiv1\bmod3\) and \(H_k+2\equiv0\bmod3\), so this particular rail will not hit arbitrary prime pairs.

A stronger 21-specific consequence: \(21\mid H_k+2\) exactly when \(k\equiv1\bmod3\). On this progression set \(k=1+3t\); then \(v_3(H_k+2)=1\), and \(H_k+2\equiv7(4-t)\pmod{49}\) by expanding \(9^3\equiv1-7,\ 4^3\equiv1+14\pmod{49}\). Thus except for \(t\equiv4\bmod7\) its 7-adic valuation is one as well. The first such hit is \(273=21\cdot13\). The exact 21 in the height formula is the constant of the gap conversion \(89-2\cdot91+3\cdot24=-21\), not a numerical deduction from the square-sum forest.

## 3. What the unused 21-edge forest can and cannot do

At square-sum size 36, fixing any Hamilton cycle leaves the proved forest with 21 edges and 15 components. Over \(\mathbb F_2\), its edge-to-endpoint boundary map has rank **21** and no kernel. For a requested parity change on vertices there is a unique toggle set supported on that forest iff the requested changes have even total in each component. This follows by peeling a leaf and forcing its incident edge, or by the tree incidence rank. In particular there is **no nonempty closed even-degree toggle** among just the unused edges, and the all-odd toggle is impossible as well, because the original degree-two vertices are isolated in the leftover forest. Thus the 21 here counts independent boundary responses, not 21 interchangeable internal moves. This is distinct from the absent Hamiltonian count 21 in Chan–Pak.

At size 40 a Hamilton cycle can first leave an unused cycle, so an even-degree toggle supported on unused edges becomes available. It would be a mistake to turn that into a tournament path-count correction without a separate readout proof. What does transfer is the design rule: if the protected edges leave only a forest, an invisible parity repair cannot come from toggling old unused edges. Build new paired vertices and extend the intended boundary instead. The growing matching above does exactly that, and its one-gap certificate is the separate reason the Hamiltonian gain remains two.
