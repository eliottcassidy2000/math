# Same-core ternary bypass obstruction and two exact overlap branches

**Status (2026-12-01):** proved seam obstruction, compatible-path gluing bound, and explicit unbounded overlap families for both shifted ternary digits. These are not a coverage theorem. Chan–Pak remains open.

The proposed induction by \(3h,3h+2,3h+4\) has a valid unshifted step: the ordered join of \(C_3\) and a tournament of count \(h\) has count \(3h\). The hard part is reaching either offset with the same \(h\). The obstruction below is for **arbitrary cross-arc choices**, not just one flip or a single-cycle homogeneous reader. The positive construction uses a different geometry: the triangle and the input overlap at a specific vertex.

## 1. Gluing more than a single shared pivot

Let \(T\) be a tournament on \(U\cup V\), and put \(I=U\cap V\). For each order \(\pi\) on \(I\), write \(p_U(\pi)\) and \(p_V(\pi)\) for the numbers of directed Hamiltonian paths of the two induced boards that visit \(I\) in order \(\pi\). Then
\[
 H(T) \ \ge\ \sum_\pi p_U(\pi)p_V(\pi).
\]

To construct the injection, split two compatible paths into the gaps before, between, and after their common vertices. In each gap merge the two disjoint directed lists while preserving their respective orders. For two paths in a tournament this is always possible: insert the first vertex of the second list at the first vertex of the first list it beats (or at the end), then insert each successive vertex into the suffix after the previously inserted vertex, using their directed consecutive edge to start the insertion. A gap can be empty. Each nonempty merged gap starts at one of its original starts and ends at one of its original ends, so both arcs to the bounding common vertices, if present, remain valid. When both gaps are empty the common vertices were already consecutive. Restricting the output back to \(U\) and \(V\) recovers both inputs, even when their order \(\pi\) itself is not a directed path.

This is an arbitrary-overlap version of [Busch's disjoint-path merge and one-pivot argument](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v13i1n3/pdf), not a claim that the unrestricted product is a lower bound for arbitrary overlap. At two shared sites, keep both orders and take their dot product; summing away the order before multiplying counts incompatible histories.

## 2. The disjoint triangle dichotomy: a multiple of three or at least \(5h\)

Let \(T\) retain \(C=C_3\) and \(B\) as disjoint induced boards, \(H(B)=h\). The arrows between \(B\) and \(C\) are completely free.

* If each \(b\in B\) sends either all or none of its arcs into \(C\), rotating \(C\) gives an order-three automorphism. It acts freely on Hamiltonian paths (an ordered list fixed coordinatewise would fix every vertex), so \(3\mid H(T)\).
* Otherwise let \(b\) have both an in-neighbor and an out-neighbor in \(C\). Then \(C\cup\{b\}\) is strong, hence is the unique four-vertex strong tournament, with five Hamiltonian paths. Alternatively it has precisely two directed triangles and no other possible directed odd cycles, so the odd-cycle collection identity gives \(1+2\cdot2=5\). Apply the shared-pivot bound with \(U=C\cup\{b\}\), \(V=B\) to get \(H(T)\ge5h\).

Both branches are sharp: the ordered join achieves \(3h\); take \(B=D\to b\) with \(H(D)=h\), orient \(D\to C\), and let \(b\) see \(C\) nonuniformly. The result is \(D\to (C\cup\{b\})\), of count \(5h\).

Consequently **no cross-arc-only edit of the disjoint triangle join can give \(3h+2\) or \(3h+4\) for any odd \(h>1\)**. This covers changing many arcs at once, with no restriction on how they are selected. A related necessary condition is useful in reverse: if \(3\nmid H(T)=N\), deleting the three vertices of *every* induced directed triangle leaves a count at most \(\lfloor N/5\rfloor\), with the empty board assigned count one. This is a descent certificate for an existing witness, not an inverse construction. In particular, using a separate, unchanged triangle but attaching it to a smaller board \(B'\) instead of \(B\) would require \(H(B')\le (3h+4)/5\) to reach either offset.

More generally, for a disjoint strong board \(A\), the same argument gives
\[
 |\operatorname{Aut}(A)|\mid H(T)
 \quad\text{or}\quad H(T)\ge (H(A)+2)H(B).
\]
Indeed a uniform interface lets every automorphism of \(A\) extend by the identity on \(B\). A mixed contact \(b\) creates a directed triangle through \(b\): in \(A\) there is an arc from an out-neighbor of \(b\) to an in-neighbor of \(b\), since otherwise those two parts separate \(A\). The [Grinberg–Stanley odd-cycle collection identity](https://arxiv.org/abs/2307.05569) preserves every old contribution and adds at least the weight-two singleton packing of that triangle. Gluing at \(b\) now proves the second bound. Neither statement rules out changing an internal arc of the factor, changing the input board, or sharing vertices.

## 3. A shared triangle gives exact \(3h+2\) and \(3h+4\) on infinite families

For a marked vertex \(x\) of \(B\), let \(R_x\) count ordered two-path covers of \(B\) in which the second path starts at \(x\), with the first allowed to be empty. Cutting each Hamiltonian path just before \(x\) identifies exactly \(h\) of these covers: the first path is empty or its last vertex beats \(x\). If \(x\) has sole out-neighbor \(y\), all other covers have the first path ending at \(y\) and second path just \(x\). Thus
\[
 R_x-h=e_y(B-x),
\]
where the right side counts Hamiltonian paths ending at \(y\).

Append \(a,b\) as sinks in order \(a\to b\), except reverse \(x\to b\) to \(b\to x\). The triangle \(x\to a\to b\to x\) now **shares** \(x\) with \(B\). Every new odd cycle contains \(b\to x\). For each directed path \(P\) starting at \(x\), if its vertex count is odd close it through \(a,b\); if even close it through \(b\) alone. These are all the new odd cycles, and each leftover odd-cycle pack contributes the weight-sum \(H(B-P)\) (any leftover \(a\) is a sink). No two new odd cycles coexist in a pack since they share \(b\). The resulting count is exactly
\[
 h+2R_x=3h+2e_y(B-x)
\]
in the sole-exit case. This is the repo's [root-response/sole-exit tower](https://github.com/eliottcassidy2000/math/commit/7002daf0f2b97257df431a3805715791b9283807), with the digit obstruction already identified in its [near-join work](https://github.com/eliottcassidy2000/math/commit/88516f8b3534b62e5deee21572295d05544ac2b2). Here is a direct two-parameter board with a prescribed power-of-two digit, no search or residue approximation.

Given \(j\ge1,\ k\ge0\), take the ascending forward order \(0,1,\ldots,j+k+2\) and reverse just \(0\to z\) and \(j\to x\), where \(z=j+k+1,\ x=j+k+2\). Call the result \(B_{j,k}\) and let \(y=j\), so \(x\) has sole exit \(x\to y\). In \(B_{j,k}-x\), a path ending at \(j\) must use \(z\to0\). The suffix after \(0\) contains \(j\) and any subset of \(1,\ldots,j-1\). All other vertices are forced into the increasing prefix. Thus \(e_j=2^{j-1}\).

For completeness count the input by which of the two reversed arcs the path uses:

| Reversed arcs used | Count |
| --- | ---: |
| Neither | \(1\) |
| Only \(z\to0\) | \(2^{j+k}-2^{j-1}\) |
| Only \(x\to j\) | \(2^{k+1}-[j=1]\) |
| Both | \(2^j3^k\) |

For only \(z\to0\), split the old middle vertices on either side of that arc and append \(x\); exclude the \(2^{j-1}\) paths previously ending at \(j\), which cannot reach \(x\). For only \(x\to j\), vertices below \(j\) are forced before \(x\), and the \(k+1\) old vertices above \(j\) independently choose prefix or suffix. The missing forward arc \(0\to z\) invalidates just the placement in which \(0,z\) are consecutive, possible only at \(j=1\) with \(z\) the sole optional vertex in the prefix. For both arcs, in either of their two orders, the \(j-1\) vertices strictly between \(0\) and \(j\) choose two increasing runs each, and the \(k\) strictly between \(j\) and \(z\) choose any of three increasing runs. Every assignment works, since the two prescribed backward adjacencies separate the runs and both missing forward arcs have been used in the backward direction.

So
\[
 h_{j,k}=2^j3^k+(2^j+2)2^k+1-2^{j-1}-[j=1],
 \qquad h'_{j,k}=3h_{j,k}+2^j.
\]
In particular \(j=1\) yields \(h=5,13,33,85,\ldots\) with digit \(+2\), and \(j=2\) yields \(h=9,23,59,155,\ldots\) with digit \(+4\). Together with an ordered join, each listed input gives its exact midpoint and the chosen shifted child (two or four above it); this does not claim a single flip between those two witnesses. Their common mechanism is that the contact \(x\) sees a sole exit and its destination admits exactly the prescribed number of terminal paths upon deletion of \(x\). The two digits are infinite but sparse; in particular the output does not automatically regenerate the required marked state.

## 4. What survives of the proposed induction

The finite boundary can be made exact independently. [Busch's minimum theorem](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v13i1n3/pdf) gives strong-tournament minima \(3,5,9,15,25,45,\ldots\) beginning at order three; the order-seven value is **25**, not 27. A fixed-path tiling sweep through order six gives precisely \(1,3,5,9,11,13,15,17,19\) below 23. Strong components multiply, so 7 or 21 would need a strong component with count 7 or 21. Both are excluded, at all orders. Below are reproducible six-vertex seeds (the \(i\)-th integer encodes the out-neighbors by bits \(0,\ldots,5\)):

| \(H\) | Rows |
| ---: | --- |
| 23 | 10, 4, 9, 18, 39, 15 |
| 25 | 22, 12, 8, 17, 38, 15 |
| 27 | 10, 12, 9, 16, 39, 15 |
| 29 | 18, 4, 9, 19, 38, 15 |

For every odd \(N\ge31\) there is precisely one \(N=3h+r,\ r\in\{0,2,4\}\) with \(h\) odd. It has \(h\ge9\) and \(h<N\), but \(h\) can still equal the forbidden count 21, giving \(63,65,67\). Those require separate witnesses (already present in the [chronological core changes](https://github.com/eliottcassidy2000/math/commit/14ef8f27e2d21e09b471cd088429dda215cf622e): \(63\) on the first arm, \(67\) on the lower arm, and \(65=5\cdot13\) by ordered join). For other inputs, the shifted clauses require an exact state such as a compatible sole-exit port with \(e_y=1\) or \(2\), or another construction. One cannot conclude it from modular coverage. The leading proof target is a height-reducing inverse that guarantees one of these exact compatible states or changes the core, not an improved search for cross flips of a conserved disjoint triangle.

Run `node replay.js` for the finite seed and cutoff sweep, 33,864 cross interfaces over fixed-path cores of order up to four, and 35 direct checks of the two-parameter overlap formula. These are checks of the calculations, not evidence used in the all-order arguments.
