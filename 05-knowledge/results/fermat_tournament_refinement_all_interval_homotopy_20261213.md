# Every proper interval of the tournament refinement lattice is a sphere or contractible

This upgrades [Riemann's Euler characteristic law](https://github.com/eliottcassidy2000/math/blob/68baf42879eecbba3f4b697c71e45d87ca1a34fc/05-knowledge/results/tournament-refinement-mobius-three-cycle.md) to homotopy type, and applies to arbitrary comparable intermediate levels, not just the whole lattice or an interval to the finest topology.

Fix a marked Hamilton spine on n vertices. Write C for the cuts covered by backward chords, so the strong-component partitions are precisely the C with no singleton run of covered cuts. Order them by inclusion of C (increasing coarseness, or equivalently reverse inclusion of open sets). For the reachability topology the suffix-open chain is the finest endpoint; the component topology has a discrete finest endpoint. They have the same marked refinement lattice. We study the order complex of the proper interval (A,B), with A and B distinct legal masks. The convention is S^(−1) for the empty complex.

## Explicit arbitrary-interval rule

Split B\A into maximal consecutive runs. In each run, peel each end cut that touches A (remember a one-cut run can be peeled only once). Let s be the total number peeled and m₁,…,m_t the positive lengths of the remaining runs. Then:

- If any m_i is 1 modulo 3, the proper-interval complex is contractible.
- Otherwise it is a sphere of dimension
      s − 2 + Σ_i floor(2m_i/3).

For the whole lattice A=∅ and B is the full set of n−1 cuts. Consequently for n=3q the complex is S^(2q−3); for n=3q+1 it is S^(2q−2); and for n=3q+2 it is contractible (n≥3). Thus the period three does not mean the topology repeats: the sphere dimension rises by two every three board sizes. This studies the space of *all intermediate refinement chains*, not the finite topology on the tournament vertices and not Euler characteristic of the physical blue/black graph.

## Crosscut reduction

In a run of B\A a cut touching A can be added by itself and is an interval atom. The other atoms add a consecutive pair of unpeeled cuts. There are no others: any legal addition is either adjacent to the fixed set A or contains a new consecutive pair. Union is join. Regard the order complex as the union of the subcomplexes consisting of chains above a specified atom. Each nonempty intersection is contractible, with the join of the chosen atoms as a least vertex, and the intersection is empty exactly when those atoms cover all of B\A. The nerve lemma now gives the atom complex of subsets that *fail* to cover all new cuts.

If an unpeeled run has length one, its single site has no atom, so this nerve is a full simplex and is contractible. Otherwise independent atom groups are the singleton peeled atoms and the ordinary adjacent edges on each unpeeled path of m≥2 sites. A group of one forced singleton atom has not-cover complex S^(−1).

If groups have not-cover complexes K₁ and K₂ on disjoint atom sets E₁,E₂, the combined not-cover complex is
    (K₁ * Δ(E₂)) ∪ (Δ(E₁) * K₂),
whose intersection is K₁*K₂. Both pieces are contractible, so the result is homotopy equivalent to Σ(K₁*K₂), since inclusions of subcomplexes are cofibrations. This includes the usual abstract-complex convention for S^(−1); if the intersection consists only of the empty face, the two contractible pieces are disjoint and give S⁰. Thus dimensions of spherical groups add with +2 per join step, and any contractible group makes the result contractible.

## The not-cover complex of a path

On a path of m sites, atoms are its m−1 ordinary edges, and a selected atom set covers the sites exactly when it is an edge cover. For m=2,3,4,5 the not-cover complex is respectively S^(−1), S⁰, contractible, S¹: at m=4 the two end edges are necessary and sufficient so the middle edge is a cone vertex; at m=5 no cover omits either end edge and a cover must select at least one of the two inside edges, so the not-cover complex is two triangles sharing an edge together with the extra edge joining their two other vertices.

For m≥6 put M=m−1 and p=m−3. The [combinatorial Alexander dual](https://arxiv.org/abs/0710.1172) of the not-cover complex consists of omissions whose complements are edge covers. The two end edges are forbidden omissions (ghost vertices in a ground set of M). Among the p remaining edges, omissions are exactly independent subsets of a path: adjoining omitted edges would leave their common site uncovered. Write K=Ind(P_p) with its natural p-element ground set, and K* for its dual there. The independence complex satisfies K_p ≃ Σ K_(p−3) by decomposing at the penultimate vertex: deleting it leaves an isolated endpoint (a cone), and its link is K_(p−3). The base cases p=0,1,2 give S^(−1), contractible, S⁰. In particular K_p is contractible for p≡1 mod 3, and is S^(k−1) for p=3k−1 or 3k.

Integral Alexander duality on M atoms gives the not-cover complex zero reduced homology if m≡1 mod 3, and precisely one copy of Z in degree floor(2m/3)−2 otherwise. To see this actually determines its homotopy type, split by the two end edges E. The not-cover complex is
    (∂Δ(E) * Δ(interior)) ∪ (Δ(E) * K*).
Both pieces are cones up to contractibility, and their intersection is S⁰*K*. Since p≥3 the interior dual K* has a vertex, so the union is homotopy equivalent to the double suspension of K* and is simply connected. Hurewicz and Whitehead now imply contractibility or the indicated single sphere, respectively. This proves the path factor and hence the arbitrary-interval rule.

## Verification and a loss test

Exact finite check: independently enumerate legal masks and compute the Möbius function, not the factor formula, on all 6,490 proper intervals through ten cuts. The signs agree throughout. Separately row-reduce the path crosscut boundary matrices over F₂ through n=14: the only nonzero reduced Betti groups in these sizes occur at (n,degree)=(3,−1),(4,0),(6,1),(7,2),(9,3),(10,4),(12,5),(13,6), each rank one. These computations supplement the integral homotopy proof. At n=6 and n=9 the Möbius number is −1 in both cases, but the chain complexes are respectively a circle and a three-sphere: the Euler count alone erases the degree.
