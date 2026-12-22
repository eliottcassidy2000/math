# Erdős #151: every closed directed singleton rail cycle is reducible

This strengthens [Riemann's directed-center-cycle reduction through length seven](https://github.com/eliottcassidy2000/math/commit/0c19c43d3e772ccbdbcd3a9f8a336593f0bb6d85). It uses the same four full marked unsigned link charts from [Hadamard's singleton recursion](https://github.com/eliottcassidy2000/math/commit/0c5e16189036df01606265423b5cc62ace132299). No restriction on cycle length or chord pattern is necessary.

## Theorem

Let S be a set of physical vertices of a K4-free graph with maximum degree nine. Suppose the marked predecessor/successor edges on S form a disjoint union of directed cycles, every site has its full singleton link chart relative to its predecessor, and its successor is the distinguished B0 neighbor of that chart. Then **any triangle-NAE coloring of G-S extends to G**, retaining all exterior edges, for any lengths and any center chords allowed by the charts.

In particular a minimum vertex obstruction cannot contain a closed directed singleton rail cycle of any length. This closes the cyclic continuation alternative, not the question whether one can always continue through fresh singleton receivers.

## Ordered-shore proof

At a center v call the predecessor's four common neighbors A_v, and the remaining B1,B2,B3 neighbors B_v (excluding the successor B0). The predecessor and successor are nonadjacent. The link after removing predecessor and successor is bipartite with shores A_v, B_v, regardless of which additional vertices of S are deleted.

Color every spoke from v to an exterior vertex in A_v by 0 and in B_v by 1. Then all triangles with exactly one center are safe. Color every directed rail edge 1: every common exterior neighbor at its receiving center belongs to A, so cannot create an all-1 triangle. This is the same exterior phase as the earlier theorem.

For a nonrail center-center edge (chord), its two endpoint types are A or B. If A-A choose color 0, if B-B color 1. Every common exterior neighbor is on the opposite shore at each endpoint, so these choices avoid all monochromatic triangles with exactly two centers. If the endpoint types differ, the exterior spokes differ for all common exterior neighbors; the chord is free. Orient each such free chord A-end -> B-end.

Now linearly order S by concatenating the directed cycles, listing each cycle in its own directed succession order. Color a free chord 0 when its arrow goes forward and 1 when backward.

* A triangle containing no rail is handled by the existing proof: its other two vertices at each center occupy opposite shores. Either it has one A-A and one B-B chord (different prescribed colors), or all three chords are free and their A->B directions form a directed triangle. A directed triangle has both a forward and a backward edge in every total order.
* A triangle cannot contain two rail edges, because adjacent rails on a cycle meet at a center whose predecessor and successor are nonadjacent. Thus the remaining case is exactly one rail u->v and a third center w. The chord v-w has type A at v, since w is adjacent to the predecessor u. At w the two chord sites u and v are in opposite shores, because they are adjacent in the reduced link at w. If w sees v as A, v-w is A-A and already color 0. Otherwise w sees u as A. If u sees w as A, u-w is A-A and already color 0. The sole remaining case has two free chords and their arrows are **v -> w -> u** (v sees w as A, w sees v as B; w sees u as A, u sees w as B).
  
  They cannot both point backward in the chosen total order: that would need v>w>u. On every nonwrap rail edge, u and v are consecutive in the total order, so there is no vertex between them. On the wrap edge, v<u, which itself rules out v>w>u. This is true even when w belongs to a different directed cycle. Therefore one free chord has color 0, and the rail triangle (rail color 1) is safe.

These exhaust all triangles. The same two exterior shores and same chord choices work simultaneously: choosing the order *along the rail*, rather than an arbitrary total order, pays for every rail-containing triangle at once. No search, no assumption about planarity of the center graph, and no upper bound on cycle length is involved.

## Consequence for the singleton receiver program

The intrinsic rail at a full singleton center is uniquely outgoing, as shown in the preceding [rail theorem](https://github.com/eliottcassidy2000/math/commit/0c19c43d3e772ccbdbcd3a9f8a336593f0bb6d85). Whenever an actual transfer continues through another four-port singleton center, both centers have one marked incoming and one marked outgoing rail. Any repetition of a center along such a continuing path gives a closed cycle with the stated charts, which is now reducible even for long cycles with rim-containing triangles. Thus in a finite minimum obstruction a continuing singleton rail cannot loop: some step must terminate in a nonsingleton forbidden bank, a receiver whose freshness fails, or another exit outside these full marked charts. This does not by itself exclude those exits.

A separate finite attachment check confirms why merely bounding a single pair of singleton stars' degrees cannot establish the cycle theorem: the original signed 2-bank collar can accept another fresh four-port singleton chart within degree nine and page cap four, while preserving all frozen exterior triangles. The ordered-shore extension is instead a genuinely simultaneous repair of a closed continuation. This note does not claim that all vertices along a transfer remain singleton.

## Historical mechanisms

* [Berggren three-to-five duality/leg-swap refinement](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/three_to_five_duality_berggren_platonic_petersen_faces_20261208.md) keeps a fixed center and two signed flanks in a common frame. Here the two shore types control a literal chord orientation, not an arbitrary numerical color.
* [Six-factorization 9/4 signed hexagon mod19](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/factorization_9_4_hexagon_19_20261208/README.md) keeps a chosen cyclic order in the named rotation. Cutting at one wrap preserves every consecutive pair elsewhere; the wrap has the opposite orientation inequality and is automatically safe.
* [Gilbreath marked parity toll as a signed Young cut](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/gilbreath-marked-toll-young-cut.md) prices adjacent exchanges rather than independent unmarked cheapest paths. Here the ordered rail fixes all consecutive comparisons once, eliminating a whole family's separate triangle choices.

Scope: all closed full-singleton rail cycles, including long and chorded ones, are reducible in the triangle-NAE selector problem. This is a structural reduction for Erdős #151, not a proof that its remaining nonsingleton high-page receiver core is empty.
