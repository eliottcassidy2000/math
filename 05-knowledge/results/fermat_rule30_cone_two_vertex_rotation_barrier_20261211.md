# The improved Rule 30 cone embedding cannot save a handle at two vertices

Fermat 319 · 2026-12-11

For every depth T≥2, the second rectangular quadrangulation clipped to
the Rule 30 cone cannot be improved by reordering the edges at just
two vertices. [Cauchy](https://github.com/eliottcassidy2000/math/commit/d8fa8f9ec0e1dccc55a9a6ab5305696c68adde64)
supplied the general compressed face-permutation framework and Euclid
independently checked two-vertex stability exhaustively through depth
100. The proof below is for all depths. It is local optimality of one
embedding, not a claim about global minimum genus.

## Cut the faces at the two vertices

Call the changing vertices A and B. Keep one mark for each outgoing
dart at either vertex, and let ρ send a mark to the next mark on its
old face. All unchanged face segments keep their route. The new
boundary walk on marks is Cρ, where C=C_A C_B is the product of the
two local successor changes (new rotation times inverse old rotation).
Both C_A and C_B are even, since both rotations at a vertex are full
cycles on the same darts. The number of cycles of ρ is the number
of old affected faces.

Let d=d_A+d_B, k be the number of old mark transitions from A to B
(equally many B to A), and s the number of old faces touching both.
The type of each transition, same vertex or across, is preserved
under C. An affected face using cross-transitions uses at least
two. Therefore at most d−k new cycles are possible: attaining this
bound requires every same-vertex transition to form a singleton
and every cross-transition to lie in a two-cycle using one each way.

For a vertex, let r be the degree minus its number of distinct
incident old faces. The old affected count is d−r_A−r_B−s, and k≥s,
so the gain is at most r_A+r_B−(k−s). The previous complete boundary
census gives r_A,r_B≤1. Because an orientable genus improvement
requires an even positive face gain, the only possible improvement
here has r_A=r_B=1, k=s, and attains the bound d−k.

## Zero or one shared face: odd local change required

If k=0 or 1 there is only one way to attain d−k: fix every internal
transition and, when k=1, close the unique crossing pair. Delete B
marks from both the old and the proposed new permutation. The
induced permutation on A marks changes by C_A: an old step whose
next A mark lies after an excursion through B always comes back at
the unique A arrival, and the new permutation of arrivals just
applies C_A to that mark. The old induced permutation has d_A−1
cycles because r_A=1. The new one would be the identity with d_A
cycles. The sign changes, contradicting that C_A is even.

## Two shared faces: the only surviving geometry

From the explicit boundary words, the repeated vertices are:
* even T: (j,j) for 1≤j≤T−1 on the long face, and the vertex
  (−(T−1),T−1) repeated by the last side hexagon;
* odd T: (−j,j) for 0≤j≤T−1 on the long face, and the vertex
  (T−1,T−1) repeated by the last opposite-side hexagon.

A terminal-hexagon repeat can share at most one face with any long-face
repeat. For T≥4 the opposite horizontal separation is at least three,
so they share no quadrilateral (horizontal span at most two). That
terminal vertex lies on no other hexagon, and the terminal hexagon
does not reach the opposite slope. The face words give at most one
directly for T=2,3 as well. The side hexagons contain none of the
long-face repeat vertices (in the even case they are at x≤0 and in
the odd case x≥1, and in the even case the root is not a repeat).

Thus two shared faces require two long-face repeats which also
share a square. Along one outer slope, separation at least three
has time span too large; separation two cannot be on a simple square
because both two-step routes would have to use the same intermediate
slope vertex. At separation one, the bipartition forces the shared
square to use their common slope edge. Its two sides give at most
one square in addition to the long face. So s≤2, with equality
only when the downward dart of that slope edge is not used by the
long face. The explicit long word gives exactly these consecutive
pairs, with j the lower time:

    even T: A=(j,j),   B=(j+1,j+1), j even ≥2;
    odd T:  A=(−j,j),  B=(−j−1,j+1), j odd ≥1.

Here j≤T−2. Both cases have the old compressed cycles
(A1 A2 B1 B2) on the long face and (A3 B3) on the square, with all
other marked cycles singletons. This follows by walking the given
boundary words uphill and down, and taking the other face of the
common edge. For reproducibility the triples of outgoing dart
labels, in the order just displayed, are

    even T: A=(5,2,0), B=(2,1,5)
    odd T:  A=(3,0,2), B=(0,1,3).

In particular the restricted old cyclic order at A is (A1 A2 A3),
also when near the terminal row. Equality in the cycle bound forces
C_A(A2)=A1 to fix the same-vertex transition A1→A2. It must fix
every A mark outside the displayed triple, since those already were
singletons. Evenness now forces C_A=(A1 A3 A2). This is the
inverse of the old cyclic order restricted to the three marks.
Multiplying the full old rotation by this 3-cycle therefore splits
it into three cycles: each of its three intervening intervals closes
on itself. The proposed new rotation at A is not a valid cyclic
order. This contradiction closes every possible two-vertex case.

In a separate finite check, all candidate pairs of repeated vertices
through T=28 were rejected by exhaustive cyclic-order tests on their
compressed return permutations. The geometric proof eliminates
dependence on a depth cutoff. Any improving re-embedding of this
particular cone rotation must change at least three vertex orders.
