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

## Connected maximum-degree-four version, still only k+1 sizes

A reservoir **path** can replace the isolated sites. Unlike a silent reservoir, it participates in the high register, so both its score and its balance must be read before its sign can be declared fixed.

First arrange that the known sign sum q is at least two. If necessary append D=2−q dummy signs, all required to be +1. Put a large coefficient F on each dummy in the last existing equation and add FD to its target. Choose F larger than the maximum absolute discrepancy of the original last equation. This enforces both that equation and the extreme dummy sum D, hence all dummy signs are uniquely +1. Relabel the resulting rows a,T and the new known sum q. Set H=Σ_i T_i. In step 1 take C>Σ_j a_dj+|T_d|+|H|+3. Then the prescribed path total Q=q+H+Cq is ≥3, and Q−1−C is larger than any original last-row discrepancy.

Build the variable paths as before, and make a reservoir path on Q vertices, all tagged d. Include its Q−1 edges in E_0 and **subtract 2(Q−1)** from the target coefficient of B^d. The same no-carry and saturation argument forces each path to have one sign. Write r for the reservoir sign and u for the sum of the variable signs. Let A'_i denote the i-th modified equation's actual signed sum. The score gives A'_i=K_i for i<d and
$$
 A'_d=K_d-(Q-1)(1+r).
$$
Since the variable path length is one plus the sum of its tag coefficients, balance is exactly u+Σ_i A'_i+Qr=0. Substituting the score equations and Q=q+Σ_i K_i yields u=q−1−r. Consequently the last **original** discrepancy is −(Q−1−C)(1+r), outside its allowed range if r=+1. Thus r=−1, u=q, and all variable constraints hold. No new fiber size is used.

Finally connect consecutive path gadgets by taking one private page vertex from each gadget and completing the edge between them with a fresh unit-size page. Use distinct private pages for the two joins at an interior gadget (each variable path has at least three vertices, as does the reservoir). These joins only touch size-one, unmovable vertices. They add neither linear nor quadratic score terms. The triangles are glued in a cactus, so the resulting cap-one base is connected and outerplanar, and maximum degree stays four. The movable graph is a path forest with no isolated reservoir. The fixed cap continues to depend on the maximum of the assigned sizes, not on the connectedness operation.

This combines the alphabet saving with the connected geometry of the [cycle-wire result](https://github.com/eliottcassidy2000/math/blob/a7fd313a5456b652d5939b9e43e592ea9d55ae8e/research/erdos600_exact_score_degree_four_cycle_wires_alphabet_k_plus_two_20261214.md). The distinction is that here a path's two endpoints supply one occurrence of an existing tag, and its sum-of-lengths register exposes the reservoir sign.

## The degree-one side is fixed-parameter tractable

In bases of fixed maximum degree Δ (in particular Δ=4), movable vertices have at most M=binom(t+Δ,Δ) possible weighted degrees: each is a sum of at most Δ entries of a t-element size alphabet. If the movable graph has maximum degree one, it is a disjoint union of isolated vertices and edges. Group the components by their marked weighted degree for a singleton, or by their unordered pair of marks for an edge. Each type has at most nine local unit sign patterns, with known (balance, gain) values. For each type and pattern use one nonnegative integer variable counting that pattern. Require the counts to sum to the multiplicity of the type, total balance zero, and total gain equal to the target. There are at most 3M+9 binom(M+1,2) integer variables and polynomial bit length. Fixed-dimensional integer linear programming gives decision and witness recovery in f(t,Δ) times a fixed polynomial in input size. This applies the [marked-component decoder](https://github.com/eliottcassidy2000/math/blob/e04c64f9395cc9bb99160656e5a4c2ba7468c3c9/research/erdos600_exact_score_connected_cactus_and_bounded_mark_decision_20261214.md) with the marks bounded by the physical size alphabet itself.

Together, the constructions give a degree threshold: degree one in the **movable** graph is FPT by alphabet size on bounded-degree bases, whereas degree two is W[1]-hard even on connected outerplanar bases of maximum degree four with no movable cycles. The base degree restriction is essential to this proof of the positive side; without it, even a singleton may have many distinct fixed-page degrees.
