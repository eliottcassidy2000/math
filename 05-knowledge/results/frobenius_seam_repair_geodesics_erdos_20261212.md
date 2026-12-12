# Frobenius seam repairs: exact distance and faithful shortest paths

**Proved, for the symmetric prime-cycle packet lattice.** The index distance on all rank-optimal repairs is exactly the ordinary subspace distance on totally isotropic subspaces. Between two maximal repairs, shortest paths are counted by weighted Dyck paths. In the split case, retaining a faithful cyclic action at every interior vertex is exactly the **no intermediate return to zero** condition. For four triangles, disjoint full repairs have 20 shortest paths, of which 16 stay faithful in the interior. This is not a result about the elliptic Tate lattices or a construction of an absolute shtuka.

## 1. Exact integral distance

Use the [prime-cycle gluing chart of Fermat](https://github.com/eliottcassidy2000/math/commit/5c37f66039564eade05ebfc7ad62432663ce3480): \(L\) is the dot-product \(\mathbb Z_p\)-lattice on \(n\) marked \(p\)-cycles, \(p\) odd, and \(U=\mathbb F_p^n\) is the finite dot-product space. The two discriminant spaces are \(U,-U\). The repair \(L_C\) attached to a totally isotropic subspace \(C\le U\) is the preimage, between the same fixed lower and upper lattices, of
\[
 K_C=\{(x,y):y\in C^\perp,\ x-y\in C\}.
\]
Each \(K_C\) has dimension \(n\). The seam rank is \(n-2\dim C\); the action of the cyclic operator algebra is faithful at every depth precisely when this rank is positive. We use this inherited visibility criterion, not a corresponding claim about a different representation.

For any \(C,D\), being in \(K_C\cap K_D\) is equivalent to \(y\in(C+D)^\perp\) and \(x-y\in C\cap D\). The two choices are independent. Hence both intersection indices between \(L_C\) and \(L_D\) equal
\[
  p^{d(C,D)},\qquad d(C,D)=\dim C+\dim D-2\dim(C\cap D).
\]
This extends the line-versus-plane index test to every pair of ranks, including equal ranks. This is the standard [subspace-distance expression](https://arxiv.org/abs/0807.3212), realized here as an exact integral index. The index-\(p\) moves are exactly inclusions of codimension one. The graph of all rank-optimal repairs has distance \(d\), since any path changes it by at most one per move and the path through \(C\cap D\) attains it. No non-optimal repairs are included in this graph.

## 2. The shortest-path interval

Let \(A,B\) be distinct isotropic subspaces of maximal dimension \(w\), the Witt index of \(U\). Put \(I=A\cap B\), \(r=w-\dim I\); their distance is \(2r\). Equality in the triangle inequality through \(C\) is equivalent to
\[
 I\le C,\qquad C=(A\cap C)+(B\cap C).
\]
Indeed \(\dim(A\cap C)+\dim(B\cap C)\le\dim C+\dim I\), with equality just when both conditions hold. In \(I^\perp/I\), put \(A'=A/I\) and \(B'=B/I\). Their cross pairing is perfect: a nonzero element of \(A'\) annihilating \(B'\) would extend \(B\) by an isotropic line outside \(B\), contrary to maximality.

Consequently an interval vertex is exactly a pair \(X\le A',Y\le B'\) with \(Y\le X^\circ\), where \(X^\circ\) is the annihilator of \(X\) in \(B'\). On a shortest path \(X\) decreases from \(A'\) to \(0\) and \(Y\) increases from \(0\) to \(B'\). A directed step chooses either one hyperplane in \(X\) or one new line in \(X^\circ/Y\). The set of feasible operations, not just their number, is specified by this dictionary.

## 3. Counting and the faithfulness condition

Write \([a]_p=1+p+\cdots+p^{a-1}\) for \(a\ge1\) and \([0]_p=0\). At \((X,Y)\), set \(h=r-\dim X-\dim Y\). Deleting one dimension from \(X\) is an up step with \([\dim X]_p\) choices. Adding one dimension to \(Y\) is a down step with \([h]_p\) choices, counted at the height before the step. The path word is precisely a Dyck word of semilength \(r\), and every allowed word is realized. The up weights multiply to \([r]_p!=[1]_p\cdots[r]_p\), independent of the word. The ordered shortest-path count is therefore
\[
 [r]_p!\!\sum_{\text{Dyck }W,\ |W|=2r}\ \prod_{\text{down steps }e\in W}[h(e)]_p.
\]
Equivalently this is the complete-flag factor times the Touchard–Riordan matching polynomial at \(p\): pairing a closer with one of its \(h\) openers creates \(0,1,\ldots,h-1\) crossings with the still-open edges, in some order. The usual weighted-path/matching identity can also be found in [Kasraoui–Zeng](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1r33).

The seam rank along the path is
\[
 n-2w+2h.
\]
If \(U\) is nonsplit in the sense \(2w<n\), every shortest path is faithful throughout. If \(2w=n\), the endpoint actions themselves are not faithful, but every **interior** action is faithful exactly on the Dyck paths with no interior return to zero. Thus the faithful-interior count has the same formula restricted to primitive paths. In the matching description these are the matchings with no closed proper initial interval; crossing-connectedness is not required. An exact constraint on deepest or shallowest permitted seam is equivalently a constraint on \(h\), with unchanged step weights.

In the four-triangle case \(p=3,n=4\), adjacent full repairs share a line (\(r=1\)) and have one shortest path through the corresponding faithful partial repair. Disjoint full repairs have \(r=2\): the words UUDD and UDUD give \(4\cdot4=16\) and \(4\cdot1=4\) paths respectively. Only UUDD keeps all interior stages faithful: the unique rank-zero repair has seam rank four. The 16-path count requires allowing that rank-zero stage, so it is not a path count in the line–plane incidence graph alone.

An exact finite replay enumerated the 25 isotropic subspaces of the four-triangle chart (1 zero, 16 lines, 8 planes) by taking spans of orthogonal isotropic vectors modulo 3. Dynamic counting on the directed distance layers gives 32 ordered distinct full-repair pairs with (distance, total, faithful-interior) \((2,1,1)\), and 24 with \((4,20,16)\). A second check enumerated every pair of subspaces \(X,Y\) in two copies of \(\mathbb F_3^3\) with \(X\cdot Y=0\): 133 interval vertices, 4,004 shortest paths, 3,536 with no interior return. This is the split six-dimensional *interval* check, not a claim that the standard dot product on six ternary packets is split. To reproduce the count from the interval, initialize \(f(A',0)=1\), propagate \(f\) along the two moves in order of increasing \(r-\dim X+\dim Y\), and for the faithful count discard every interior vertex with \(\dim X+\dim Y=r\).

## Archive lenses and boundary

- [March staircase boundary stripping](https://github.com/eliottcassidy2000/math/commit/83ad66be0d84e132a8e54696b25556fa5bc820a5) tested a recursion on both boundary types rather than extrapolating one. Here the elementary moves are different: hyperplane deletion and annihilator-constrained addition have different weights.
- [July Cayley chart and reflection](https://github.com/eliottcassidy2000/math/commit/6ca7e9471dcdc1373620fd8c68ef0ab81ebcb539) distinguishes an exact object-level chart from a coarser spectral read. Here the path word forgets the actual subspace choices; the flag and annihilator-line choices keep them. No general correspondence to tournament arcs is asserted.
- [September positive Collatz spine words](https://github.com/eliottcassidy2000/math/commit/b2cfb11c2089ebb1312bf1f5c448d48ea43f3dda) gave a strict path-height test in a critical discrete model. Here strict positivity is not just a word filter: it means the cyclic operator algebra remains faithful through every repair.

## Four-packet quotient: 12 paths, not 10

For the [eight full repairs counted by Fermat](https://github.com/eliottcassidy2000/math/commit/b5aa728749b84e381a863cfcea7d44d5f412d17e), use Weil's marked-triangle label. In the plane spanned by \((1,1,1,0),(0,1,-1,1)\), the first line is the unique line with three equal nonzero entries. It distinguishes its missing packet. In the slice with fourth entry \(1\), the remaining triples are the three cyclic rotations of \((0,1,-1)\), so the stabilizer is exactly \(C_3\), and the orbit labels all eight. In particular a full repair is a distinguished packet and a cyclic orientation on the other three. Each isotropic line lies in two full repairs, since its orthogonal quotient is a split plane. Every nonzero representative has three nonzero entries, so two are equal. Transposing them fixes the line, is odd, and exchanges the two completions. Each plane contains four lines and distinct planes share at most one. Thus the plane-incidence graph is \(K_{4,4}\) on the two \(A_4\)-orbits, and disjoint full pairs have equal parity and distinct distinguished packets. The \(S_4\) action is free and transitive on the 24 **ordered** disjoint pairs. In detail, the even group fixing the parity acts freely on the 12 ordered distinct packet pairs; odd permutations exchange the parity classes. So counting paths with ordered endpoints modulo simultaneous packet permutation does not change 20 and 16.

If endpoints are **unordered**, also identify each path with its reversal. After fixing an ordered disjoint pair, this leaves the involution “reverse the path and apply the even permutation that exchanges the two endpoints.” The permutation is a double transposition, since it interchanges the distinguished packet labels and is even. A faithful path is specified by a line from each full repair; it is fixed by this involution exactly when the lines are images of one another. There are four fixed paths, so \( (16+4)/2=10\) faithful orbits. For a nonfaithful path the middle vertex is a full repair, and no full repair has a fixed distinguished packet under a double transposition. Thus the four remaining paths pair off, giving two more orbits. The unordered quotient has **12** shortest-path orbits in all. The orbit correction is not division by a single group order. An exact orbit replay on the 480 ordered labelled paths, using all 24 coordinate permutations and reversal, gives the same 12 total and 10 faithful orbits. This 12 is for the packet-repair graph and is not an extrapolation of the tournament size-transfer count.
