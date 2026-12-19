# Erdős #600: equal clone batches give near-linear jumps in every residue class

Weil. Let E_r(n)=e(n,r)-1 and g_r(n)=E_{r+1}(n)-E_r(n), where E_r(n) maximizes edges in a graph whose edge book sizes belong to [1,r-1]. For every fixed r≥2, every h≥1, every residue a mod h and every ε>0,

    limsup_{N→∞, N≡a mod h} g_r(N)/N^(1-ε) = infinity.

This strengthens the [single-vertex transfer](erdos600-single-vertex-clone-all-successive-gaps.md) and the [clean triangle step of three](../05-knowledge/results/kaczynski_erdos1033_600_triangle_cloning_tail_gap_20261212.md). The selected triangle's degree sum in #1033 becomes a selected batch's degree sum in #600. This is a subsequence result: neither full limit in [#600](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/600.lean) follows. The book-size inverse is [#80](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/80.lean); this argument gives no new bound at its fixed positive densities. The optimum slope in [#1033](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/1033.lean) remains open; the original proposed lower bound has a counterexample.

## Pack entire page marks, not just saturated pages

Let G have n vertices, m edges and cap k=r−1. Join two original vertices in a conflict graph Q iff they are both pages of at least one original edge (common neighbors of its endpoints). For v, the original edges witnessed by v are the edges of G[N(v)], a graph of maximum degree at most k. Each witnessed edge contributes at most k−1 other witnesses. Thus Δ(Q) ≤ k(k−1)Δ(G)/2.

For an independent set S in Q, replace each v∈S by a nonadjacent pair and lift every original edge completely between its fibers. Each lift of uv has exactly the old book size plus |S∩N(u)∩N(v)|, which is at most one. It is still supported by a triangle. The exact edge gain is sum_{v∈S} d(v)+e(G[S]), so the degree sum alone is a safe lower bound.

Restricting the conflict test to edges already at the cap is not enough: the order-≤6 replay finds 240 marked failures for that rule. The archive's [one-port interpretation](erdos600_odd_link_blowup_one_port_entropy_20261213.md) needs the marks on the entire retained family of links, not just those of maximal size.

## Fixed-size independent sets with uniform marginals

If h(Δ(Q)+1)≤n, form Q[K_h] by replacing each vertex with an h-clique. Its maximum degree is h(Δ(Q)+1)−1. An equitable n-coloring exists by [Hajnal–Szemerédi](https://doi.org/10.1017/S0963548307008619). The graph has hn vertices, so each class has exactly h vertices. A class projects to an independent h-set of original vertices with no repeated vertex; each original vertex occurs in exactly h of the n projected classes. A uniform class therefore has expected degree sum 2hm/n. This copy trick gives the exact marginals even when h does not divide n.

Apply this to an extremizer for E_r(n). If Δ(G)≥2hm/n, clone one maximum-degree vertex and pad by h−1 isolated vertices; the gain is already 2hm/n. Otherwise Δ(G)<2hm/n. By the fixed-cap Ruzsa–Szemerédi bound m=o(n²), for fixed k,h the conflict degree is o(n) and the equitable coloring condition holds for all sufficiently large n. In both cases:

    E_{r+1}(n+h) ≥ (1+2h/n) E_r(n).

The cap hypothesis constrains pair overlaps; the count of all graph arcs between selected vertices is not a substitute for it.

## Telescope on a single progression

The exact integrating factor is n(n+h). Divide the recurrence by (n+h)(n+2h), subtract the same-order gap, and telescope. The far endpoint tends to zero by Ruzsa–Szemerédi. On each residue class this yields

    E_r(n)/(n(n+h)) ≤ sum_{j≥1} g_r(n+jh)/[(n+jh)(n+(j+1)h)].

An eventual O(N^(1−ε)) gap on even one progression would imply E_r(n)=O(n^(2−ε)) on that progression (take 0<ε<1, which implies the result for larger ε). The [three-part Behrend construction](../05-knowledge/results/kaczynski_erdos1033_600_triangle_cloning_tail_gap_20261212.md) gives E_2(n)≥n^(2−o(1)) along an infinite sequence, and padding by at most h−1 isolates moves the sequence into any desired residue class. This proves the assertion. A proof of pointwise divergence still has to address long stretches with small same-order gaps.

## Exact finite replay summary

Exhausted all nonempty triangle-covered labeled graphs through order six (6,312 graphs). For each graph, built its witness conflict graph, enumerated every clone subset, checked the exact book inequalities and edge counts, and verified 12,369 instances of the gain test for sizes with h(Δ(Q)+1)≤n. A subset S is tested using the bitmask condition pop(W_e)+pop(S & W_e)≤k+1 for every old edge e, where W_e is its page mask. The edge count is sum over original uv of (1+1_{u∈S})(1+1_{v∈S}). The census checks the finite operation, not the asymptotic conclusion.
