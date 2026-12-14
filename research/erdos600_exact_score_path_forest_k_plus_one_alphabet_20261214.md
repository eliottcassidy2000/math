# Exact lift-score hardness on paths with k+1 physical sizes

**Result.** Exact balanced unit score is W[1]-hard in the number of distinct fiber sizes even when the movable graph is a disjoint union of paths and isolated vertices and the original cap-one base has maximum degree four. Multicolored k-Clique needs at most **k+1** sizes, and for each fixed h, at most **ceil(k/h)+1** with explicit length f(k,h) N^O(h). The reduction is parsimonious.

This composes [the signed clique registers](https://github.com/eliottcassidy2000/math/blob/17db613265c075264f14d3337a654562c1166496/research/erdos600_exact_score_fiber_alphabet_w1_hard_linear_clique_reduction_20261214.md), [one carry-free bundle per color](https://github.com/eliottcassidy2000/math/blob/c680a864f15a73c479705b9ddebb78a2d426115a/research/erdos600_exact_score_alphabet_one_register_per_color_20261214.md), and [isolated balancing sites](https://github.com/eliottcassidy2000/math/blob/94aa0b9291f0b477ffc3f0dea2913f5da723815a/research/ramanujan_erdos600_star_forest_exact_score_k_plus_two_alphabet_20261214.md). The new compiler replaces high-degree stars by a path whose quadratic score enforces one common sign, and makes the last *existing* register pay for both endpoints.

## 1. Positivity and the sign sum in the last existing register

Write the packed equations as Σ_j a_ij s_j=T_i, i=1,...,d, with nonnegative integer coefficients and s_j∈{−1,+1}. The clique proofs use signs in {−1,0,+1}; the actual clique certificates use only ±1. To apply their equations to these signs, substitute the old signs (s_j+1)/2, so that the deficit is 0 or 1, and clear denominators in the signed equations. Every solution chooses precisely k+binom(k,2) candidates with negative sign. Thus q=Σ_j s_j is known.

Take C>Σ_j a_dj+|T_d|. Add C to every coefficient of the last row and Cq to its target. Denote the resulting system by A and K. Over sign assignments the last equality first forces its original discrepancy to be zero mod C, hence to be zero as an integer, and then forces the sign sum q. In particular all coefficients in row d are now ≥1; the number of rows is unchanged.

## 2. One path per variable, with no extra padding size

For variable j, take a path with two endpoints tagged d and A_ij−[i=d] internal vertices tagged i. It has ℓ_j=1+Σ_i A_ij vertices. Give a tag-i vertex size B^i−1 for a sufficiently large B. Complete each path edge with its own private page of size one. This is an actual cap-one base with no triangles other than these pages, and maximum degree four. Pages are ineligible for unit resizing, as in the parent construction: the admissible moves must keep every fiber positive under either sign. All nonpage path vertices are eligible.

The sum of weighted degrees over the path equals 2Σ_i A_ij B^i: the page contributes +1 at each incidence, canceling the −1 in the opposite fiber. Each internal tag counts twice, and the two endpoints contribute one tag between them in this formula. This is why no separate padding size is needed.

Add |Q| isolated movable vertices of tag d, where Q=q+Σ_i K_i. They never affect the score. Prescribe
$$
G=E_0+2\sum_i K_i B^i,
\qquad E_0=\sum_j(\ell_j-1).
$$

## 3. Exact extraction

For movable unit changes x_v∈{−1,0,+1}, the edge gain is its linear weighted-degree sum plus Σ_{uv}x_u x_v over movable path edges. All isolated vertices have weighted degree zero. The linear term is divisible by B. Choose B larger than 2E_0 and the maximum absolute discrepancy of any single positional coefficient from its target (e.g. 4P+2Σ_i|K_i|+10 with P the total path order).

The low residue of the target forces the quadratic term to equal E_0. It cannot do so unless *every* product x_u x_v on *every* path edge is +1. Each path has at least one edge. Thus no zero sign survives, and each variable path is unanimously ±1. Now the higher digits impose exactly the equations A s=K. After that, the sum of all path changes is
$$
 \sum_j\ell_j s_j=q+\sum_i K_i=Q.
$$
The |Q| isolated changes have exactly one way to cancel it, all at the opposing endpoint of their interval. Conversely any clique gives one such assignment. The extra coefficient C, path lengths, and isolates grow only polynomially in the explicit packed coefficients. All sizes are powers of B minus one plus the single unit page size. Using h fixed colors per bundle preserves the claimed construction bound. All positive lifted edge pages remain within the next cap under these unit changes. The theorem concerns exact score on compact lifts, not the unrestricted extremal gap of Erdős #600.

## Mechanism

The [guarded-computation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/README.md) suggests marking the legal local update rather than retaining the full word. Here the low digit is the physical guard: exact saturation copies a sign along the whole path. The high digits then see all register occurrences and no explicit equality gadget is needed. The two endpoints, each read once rather than twice, form one register occurrence exactly.
