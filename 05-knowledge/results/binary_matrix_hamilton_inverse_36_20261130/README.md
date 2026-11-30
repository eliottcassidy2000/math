# Binary square matrices at the boundary of Chan–Pak

November 30, 2026. A direct inverse for ordinary Hamilton-path counts in the binary-matrix relaxation; an exact and sometimes large obstruction to completing the constructed matrices to tournaments. The [return-to-23 theorem](../return23_sharp_ceiling51_monotone35_20261130/README.md) is about existing tournament witnesses, not their existence for every odd target.

## 1. The 36 cells, and what each observer reads

An N×N Boolean matrix A describes a directed graph with optional loops. On each off-diagonal pair a tournament is the constraint A_ij+A_ji=1, and its diagonal is zero. At N=6, all 36 bits therefore separate into **six loop positions and fifteen two-bit off-diagonal slots**. With zero loops, a tournament chooses fifteen orientation bits. During completion, 00 is a missing pair and 11 a reciprocal pair. Neither representation identifies counts with the dimensions of the data.

Loops do not alter Hamilton paths (which visit distinct vertices), but they do alter the ordinary zeta, which counts repeated walks. To distinguish these exactly, let X be diagonal with entries x_i in the commutative ring in which x_i²=0, and let J be the all-ones matrix. If H(A[S]) denotes the ordinary paths on S, including 1 on the empty set, then

    Σ_(S) H(A[S]) x_S = det(I+X(J−A)) / det(I−XA).

Indeed, the rank-one determinant lemma rewrites the ratio as 1+1ᵀ(I−XA)^(-1)X1. Expand the inverse: an individual path is a walk with one factor x per visited vertex, and repeated vertices vanish. This is the elementary resolvent form of the [Rédei–Berge complement viewpoint](https://arxiv.org/abs/2307.05569).

For loopless A put E=A+Aᵀ−(J−I); E records the missing (−1) and double (+1) pairs. In the same ring the formula factors into

    ∏_i(1+x_i) · det(I+XA)/det(I−XA)
              · det(I−(I+XAᵀ)^(-1) XE).

For a tournament E=0. Modulo 2 the first determinant ratio is 1 for *any* A, so the last factor is precisely the correction to automatic oddness. If the exceptional pairs all meet one vertex, E is the sum of two rank-one matrices and the last determinant compresses to a 2×2 determinant over the squarefree ring. This is a small interaction matrix, not a small scalar correction; its entries still contain path data of all subset sizes.

## 2. A literal inverse for every positive integer, with only one defective row

Use labels 0,1,…,m,t with t=m+1, m≥1. The vertices 1,…,t are transitive. Give 0 outgoing arcs exactly to a chosen subset Q⊆{1,…,m}; the pairs 0–j outside Q are missing. Give t→0, not 0→t. These are all the arcs. There are no loops and no digons. All deviations from a tournament meet vertex 0.

Let K=Σ_(j∈Q)2^(m−j), the ordinary binary word. The exact ordinary count is

    H = 1 + K + 1_(1∈Q).

A path not using t→0 must be increasing, and exists iff 1∈Q. One using t→0 puts a subset of the middle vertices after 0, and the rest before t; each part is forced to be increasing. The empty trailing part gives one path. Otherwise its minimum j must lie in Q, and the larger middle vertices may be chosen freely, giving the stated K. Hence for h≥2, take m=1+bitlength(h−1) and make K=h−1, so 1∉Q. In particular every odd target has a binary-matrix witness on O(log h) vertices, **without even needing bidirectionality or loops**. This includes 7 and 21, showing exactly why merely passing through the larger matrix class cannot establish Chan–Pak.

### Completion is an exact directed cut, and the defect can cost a square root

The allowed completion may only orient missing pairs, never changing existing arcs. Write O⊇Q for those j beaten by 0 after completion, with t never in O. A directed odd cycle must use 0. For first site i∈O and last site j∉O, i<j, the remaining sites are an even subset of the interval interior, since the rest of the path is increasing. Every such cycle contributes exactly 2 to H, as all cycles meet 0. Thus

    H_completion = 1 + Σ_(i<j, i∈O, j∉O) w(j−i),
    w(1)=2,   w(d)=2^(d−1) for d≥2.

This is a minimum directed cut problem on {1,…,t}, with Q forced to lie on the source side and t on the sink side. Put capacity w(j−i) on the arc i→j for i<j. It computes the best completion exactly, not a rounding or sampling argument.

**No count-preserving completion for any proper nonempty Q.** If a missing arc is filled forward 0→j, the new path with all other middle vertices increasing before t→0, then j last, was impossible before. So all missing arcs would have to be filled backwards. If a missing j is above any permitted k, then put k and all sites >j after j→0 (followed by t), with all other sites before j: this gives a new path starting on the transitive body. Otherwise Q is a final interval and the missing site just before it can use j→0 followed by the whole permitted interval and t, again adding a path. This leaves Q empty (transitive completion at height 1) or Q full (already a tournament at 2^m+1). This no-go is for this particular inverse and immutable prescribed arcs; it is not a claim about alternative constructions with the same target height.

There is an exact family locating the scale of the obstruction. With Q={1,m}, m≥3, the relaxed count is the odd h=2^(m−1)+3. In every completion the contributions from i=1,m to the cut at terminal t give h−1. For a middle site 2≤j≤m−1, either j∈O and pays w(t−j) into t, or j∉O and pays w(j−1) from 1. Therefore

    min H_completion = h + Σ_(j=2)^(m−1) min(w(j−1),w(m+1−j)).

Equality is attainable: put j in O iff its cost to t is at most its cost from 1. The chosen middle sites are a suffix, since the former cost decreases and the latter increases. No extra cut charges then occur. The gap is Θ(2^(m/2))=Θ(√h). Even a single defective vertex can therefore demand an unbounded additive repair. This is not the Gauss circle error bound; it is a separate exact exponential balance within a graph cut.

For illustration the generic relaxed boards with heights 7, 21, 23, 24, 25, 26 and 36 have best completions at 9, 27, 27, 27, 33, 33 and 45, respectively. These are minima with the stated prescribed arcs, not global path-count minima.

## 3. Loops make the six-site interaction visible

Take the [six-site 13/17 pair](../six_site_zeta_farey_joint_marks_20261130/README.md) with reverse masks 73 and 8233 (lexicographic unordered pairs). Both unmarked denominators are D(u)=1−4u³−3u⁴−2u⁵. The determinant cancels a disjoint pair of triangles against a single hexagon, while the ordinary path count weights the pair by 4. Even the two ordinary denominators for A and J−A cannot resolve it: in a tournament J−A=I+Aᵀ, so one unmarked characteristic polynomial determines the other.

Write D_(A,L) for the determinant after actually adding a loop at each marked vertex in L. Multiaffinity gives

    D_(A,L)(u) = Σ_(S⊆L) (−u)^|S| det(I−u A[V\S]).

A loop at 0 alone or 2 alone does not distinguish these two boards. Adding **both** loops makes D_(17,L)−D_(13,L)=−u^5, since the only remaining difference is the two-vertex deletion factor −u³. The counts stay 13 and 17. The two extra entries are addresses for joint information rather than extra ordinary routes. On a general named matrix, querying all such loop patterns would determine the whole principal minor deck by Boolean inversion; we make no claim this many queries are necessary.

**A spectral obstruction to naive binary moves.** A single Boolean arc insertion preserves the unmarked zeta iff it creates no directed cycle; a deletion preserves it iff the arc belongs to no directed cycle. If the inserted arc is in a cycle it strictly increases some trace tr(A^k), since old closed walks all remain and the new cycle supplies extra ones. Deletion is the reverse. This includes loops and reciprocal pairs. Hence a path of one-entry, zeta-preserving moves can never change any old cyclic arc or its orientation. In particular it cannot join these two boards: their actual triangles differ, even though their aggregate primitive closed-walk data coincide. Groups of coordinated edits or a spectral detour are needed, as with the earlier return barriers.

## 4. What carries over from 36 to the tournament inverse

The [36 divisor–class incidence fold](../divisor36_collatz_cubic_lift_20261129/README.md) changed 36 to 34 on forgetting the two nine-collisions; a further reflection gave 25 versus 24. Here the lost joint term is restored by two marked diagonal cells rather than by grouping equal heights. The [first-36 square-sum board](../square36_signed_collatz_20261123/README.md) likewise separated a local phase test from a compatible physical lift. Neither is the same set of 36 objects as a full six-row matrix. The older 24/25/26 divisor or sporadic-group readings are distinct statistics, not alternative numbers of matrix entries.

The resulting concrete Chan–Pak task is **an exact projection back to tournaments allowing other moves**, not a broader existence proof in binary matrices and not monotone completion of this inverse. Any successful projection at an odd h>23 would immediately give the return certificate with height ceiling max(h,51). The presentation above isolates the obstruction a local projection would have to overcome (prescribed contacts plus a potentially square-root loss), without assuming globally that every h is realized.

Run node replay.js for the ordinary count inverse, exact cut checks, the sharp repair family and the two-loop spectral response.
