# One deficient line completes a switching plane: degree at most 342 below 400

Conditional on Moore-57 and a maximum coclique C. Use its 2-(400,8,1) point design, the [switch/projective-plane correspondence](https://github.com/eliottcassidy2000/math/blob/f32b9c7b0128ad686396bc13884578a14e0c8e0a/research/hadamard-moore-coclique-perfect-code-plane.md), and the [exact line intersection law](https://github.com/eliottcassidy2000/math/blob/bc8cb094674ffbaeb7fbe3a7b32164da98f36efa/research/cauchy-moore-coclique-plane-intersections-295.md): any two distinct switching planes meet in one design line. This strengthens the [unit point-deficiency argument](littlewood-moore-one-deficient-point-completes-plane.md).

## Line completion

A design line lies in at most eight switching planes: their 49-point complements to that line are disjoint within the other 392 points. Suppose a line L lies in exactly seven. Choose any point p∈L. In the graph on the 57 lines through p, mark a pair iff no switching plane through p contains both. No pair of lines lies together in two planes, by the intersection law. Therefore at the label L the marked degree is 56−7·7=7. Let the seven marked neighbors be L₁,…,L₇, and take Z to be the union of these eight spokes through p, a 57-set.

For q∈L−{p} and r∈L₁−{p}, their design line N does not contain p and is not in any switching plane through p. Otherwise it would put L and L₁ together. Any design line not through p projects from p to eight distinct spoke labels. If a pair of these labels occurred together in a switching plane through p, that plane would contain the two points of N on those spokes and hence the whole line N. So all the eight labels of N are pairwise marked. One label is L, which has exactly the seven neighbors L₁,…,L₇. Hence N lies entirely in Z, with one point on each spoke other than p.

The 7·7 initial choices of q,r yield 49 distinct design lines (each meets a spoke at most once). They also exhaust the 49 cross-pairs between *any* two spokes away from p, since each of the 49 lines supplies one such pair and a pair defines only one design line. Thus every design line joining two points of Z remains in Z. The induced 2-(57,8,1) design is a projective plane of order seven, giving another switching plane containing L. It was not previously present because L,L₁ was marked. This contradiction excludes line deficiency one.

## Second moment on lines, not points

Let m be the comparison degree, d=400−m, and for every design line ℓ write k_ℓ for the number of switching planes containing it and b_ℓ=8−k_ℓ. There are 2850 lines, each of the m planes contains 57 of them, and each pair of planes meets in exactly one of them. Hence
    Σ k_ℓ = 57m,     Σ k_ℓ² = 57m + m(m−1).
Equivalently,
    Σ b_ℓ = 57d,     Σ b_ℓ² = 56d+d².
Each b_ℓ is zero or at least two by the completion lemma, so d²+56d≥114d. Either d=0 or d≥58. Accordingly the comparison degree is 400 or at most **342**. Every non-star component has maximum degree 342 by the [degree-400 star theorem](https://github.com/eliottcassidy2000/math/blob/b06bb75fd43ec81757fc05b8e702c98d78cbd7a1/research/hardy-moore-projective-coclique-component-star.md).

At the new endpoint m=342 equality forces all b_ℓ∈{0,2}; exactly 1653 lines then lie in six switching planes and 1197 in eight. This is necessary only. Neither the endpoint nor a degree-57 Moore graph is asserted to exist.
