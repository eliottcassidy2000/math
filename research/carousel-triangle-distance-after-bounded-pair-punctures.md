# Pair-punctured circular-order boards: an exact distance theorem

[Euler's seven-name fault bank](https://github.com/eliottcassidy2000/abstract-structures/blob/63ba58decc97f87c146fb0dc8b26fe93ffa01f14/research/carousel-seven-names-exact-one-wrong-triangle-budget.md) and [Shannon's full seven-name frontier](https://github.com/eliottcassidy2000/abstract-structures/blob/7e3d86ba28fabe1ff96effe9926231345b983fe6/research/carousel-seven-names-exact-error-erasure-frontier.md) attain the elementary pair-incidence bounds at the dense end. The Fano deletion extends to all sizes, and arbitrary dense punctures have the same exact pair-degree test.

**Theorem.** On n named points, start with all physical triangle reads of circular order. Delete an arbitrary triple set whose largest pair incidence is λ. If n≥3λ+3, the resulting minimum distance is exactly n−2−λ. The lower bound holds for every nonzero binary coboundary of an edge set, not only those arising from two circular orders.

In particular deleting a Steiner triple system gives optimal fixed banks of size n(n−1)(n−3)/6 at distance n−3. This includes the Fano deletion at n=7 and explicit infinite instances: take the triples {a,b,a+b} on nonzero vectors of F₂^r, or the three-point affine lines on F₃^r. More generally deleting any simple pair-uniform triple design of multiplicity λ attains the pair-incidence minimum at distance n−2−λ in the stated range. No assumption that the cycles of an arbitrary regular tournament form a pair-uniform design is needed.

## Two levels of accounting

Let S denote the nonempty difference set of triangles in a binary coboundary (the difference of two circular orders is of this type, by cutting both orders and taking their pair inversion parity). Every four-set meets S evenly. Let w=|S| and r be its retained weight.

For each omitted triangle abc in S, and each outside d, at least one of abd, acd, bcd lies in S by the four-set relation. Among all these neighbors at most 3(λ−1) are omitted: each of the three pairs of abc is already used once by abc itself. Thus each omitted differing triangle has at least n−3λ retained differing neighbors sharing a pair. Each retained triangle has at most 3λ omitted neighbors of this kind. Double count to obtain

    (w−r)(n−3λ) ≤ 3λ r,       w ≤ n r/(n−3λ).

Next choose a vertex v meeting the fewest differing triples, and set an edge ij away from v precisely when vij∈S. This graph has k≤3w/n edges. The four-set relation gives the original S as its coboundary, including the triples through v. A triangle with j marked edges contributes j−2 binom(j,2)+4 binom(j,3) to its binary parity, so

    w ≥ k(n−2) − 2 binom(k,2) = k(n−k−1).

Each omitted differing triangle contains a marked edge, so at most kλ differing triangles are omitted. Therefore r≥k(n−k−1−λ).

## Finish and attainment

Suppose r≤n−3−λ. Then 1≤k≤3(n−3−λ)/(n−3λ). For λ≥1 and n=3λ+c, c≥3, the last bound shows k≤n−λ−2: it is 3+(6λ−9)/c, which is at most 2λ+c−2 (for λ=1 this is immediate). For λ=0 and n≥4 we have k<3, and k≤n−2; n=3 is direct. Hence

    k(n−k−1−λ) − (n−2−λ) = (k−1)(n−λ−k−2) ≥ 0,

contradicting the assumed r. To attain the bound pick a pair with exactly λ deleted incidents. Make it adjacent in a circular order, then swap it. Exactly the triangles on that pair flip. The same observation gives the lower bound on the size of any fixed bank of distance d via 3|bank|≥d binom(n,2), so the pair-uniform examples above are optimal in cardinality as well.

## Archive transfers

- [Four-vertex marked trijection](https://github.com/eliottcassidy2000/math/blob/15f2e1e635ba2f4da489c7916ddf85f8cb1d99ea/05-knowledge/results/trijection_four_nodes_three_edges_20261020.md): the named tetrahedral orientation check supplies the local parity forcing used here, not an assertion about Hamiltonian-path counts.
- [Two Steiner obstructions to the top block-MDS rung](https://github.com/eliottcassidy2000/math/blob/15f2e1e635ba2f4da489c7916ddf85f8cb1d99ea/05-knowledge/results/euclid_block_mds_two_steiner_obstructions_20261211.md): the same pair-incidence object plays the opposite role; here it supplies an exact optimal puncture. This is not an MDS construction.
- [Thirteen-adic anchored minor](https://github.com/eliottcassidy2000/math/blob/15f2e1e635ba2f4da489c7916ddf85f8cb1d99ea/01-canon/theorems/THM-2282-thirteen-adic-saturation-and-unit-anchored-minor.md): exploiting a well-chosen anchor reduces the complexity of the witness. Here the anchor is a vertex with minimum coboundary degree, and the bound is entirely binary.

Scope: fixed physical queries at the dense end, with distance d handling 2e+r<d when e answers are wrong and r erased. This does not give the clean sparse optimum or infer any prime-data distribution.
