# The shared support budget is NP-complete even for two prime path forests at height five

2026-12-22. An exact finite arithmetic extension of the covering-versus-decoder distinction in Poveda's [Ultimate-L manuscript](https://alejandropovedaruzafa.com/wp-content/uploads/2026/12/Arxiv.pdf), Lemmas 2.12/2.17. It complements the single-prime nested precision decoder and the [strict-majority width-five theorem](https://github.com/eliottcassidy2000/math/commit/eaeee2ef5102eacecb2841791aca86685938bcbd). **Proved.** These are specific finite complexity results, not a theorem about global absolute shtukas or P versus NP.

## 1. Two prime components and a single objective

Let V be named sites, G_2 and G_3 two graphs on these sites, with marked oriented differences
    x_v − x_u = a_(uv,p) mod p,   p∈{2,3}
on the corresponding edges. Assume each graph is a disjoint union of paths. If a pair of endpoints is an edge in both graphs, combine its marks by CRT into one congruence modulo 6. The combined transport graph is simple, has maximum degree at most four, and edge moduli belong to {2,3,6}.

The transport constraints are always solvable: integrate each path separately and glue pointwise by CRT. Each integral coordinate can be chosen in {0,1,2,3,4,5}. All denominators are trivial. However, optimizing the **one global support** #{v:x_v≠0 mod6} is NP-hard; deciding whether it is at most a supplied B is NP-complete, even on these always-solvable bounded-degree instances.

To see the exact decoder, prescribe independent potential charts b_(v,2) and b_(v,3); orient all path differences accordingly. For each component U of G_2 choose translation α_U∈Z/2, for each component W of G_3 choose β_W∈Z/3. Then x_v is zero mod6 precisely when
    α_(U(v)) = −b_(v,2) mod2  and  β_(W(v)) = −b_(v,3) mod3.
Thus the bipartite incidence multigraph of the two partitions, each original site an edge with a marked pair of required labels, is the exact two-shore constraint problem. Each local forest has a trivial decoder; there is no joint choice of translations dictated by local solvability.

### Reduction from MaxCut

Given a simple graph X of n vertices, m edges, orient every edge arbitrarily. Put M_v=indeg(v)+1. Introduce one component A_v at prime 2 and one B_v at prime 3 for every original vertex v. The physical sites are fresh and distinct, as follows:

* For every v, M_v copies of site (A_v,B_v;0,0) and M_v copies of site (A_v,B_v;1,1).
* For every edge u→v, one site (A_u,B_v;0,1) and one (A_u,B_v;1,0).

A tuple specifies both component identities and the desired translation residues; choose negative desired residues as the chart potentials. For each A-component, put all its sites in any order and connect consecutive ones by edges mod2 carrying the difference of their potentials; do likewise mod3 within every B-component. Each component is a path, and each site belongs to exactly one of each. If an edge is present in both graphs, its two requested marks can be simultaneously written modulo6. Thus every created instance has a transport solution of height at most five.

For α∈{0,1}^n and β∈{0,1,2}^n the number of zero sites is
    Z(α,β)=Σ_v M_v [α_v=β_v] + Σ_(u→v) [α_u≠β_v and β_v∈{0,1}].
If β_v=2, replace it by α_v: no old incident interaction contributed a zero, while the consistency copies now give M_v. If β_v∈{0,1} and differs from α_v, replace it by α_v: consistency gains M_v, losing at most indeg(v) other zeros. Thus each change strictly improves Z, independently of all the other β values. Every optimum has β=α. The second sum is then the ordinary cut size.

Since Σ M_v=m+n, the exact optimal count is
    max Z = m+n+MaxCut(X),
    |V| = 4m+2n,
    min support = 3m+n−MaxCut(X).
This is a linear-size reduction. A residue assignment mod6 is a polynomially checkable certificate. MaxCut is NP-complete even for cubic graphs (indeed APX-complete, [Alimonti–Kann, TCS 237 (2000), DOI](https://doi.org/10.1016/S0304-3975(98)00158-3)). For a cubic source, each A_v component has 2(M_v+outdeg(v))=8 sites, and each B_v component has 2(M_v+indeg(v))≤14. So even uniformly bounded prime-component sizes do not remove the problem. The underlying combined graph still has max degree four.

For cubic sources the same identity also gives an L-reduction from MaxCut to support minimization: the optimal support is at most (19/3) times the optimal cut (use n=2m/3, optimal cut>=m/2), and correcting β to α never loses zeros. Hence the cut-value deficit after normalization is at most the original support excess. The resulting optimization problem is APX-hard, even though each local equation system is a union of bounded paths.

### Strict-majority global cap and small-instance replay

For a nonzero desired cut K, the support threshold is B=3m+n−K. If desired, append 2m sites in disjoint zero-difference mod6 pairs. They are always jointly zeroable and cannot change the optimum support. The full instance now has 6m+2n sites, so B<|V|/2: even a **single strict-majority global support cap** can encode MaxCut. The maximum degree and bounded local component sizes persist, as does the height cap5.

The formula was independently enumerated on all 1,098 labeled source graphs of orders 2 through 5, examining 8,047,368 pairs of prime translation assignments (the second variable really ranges over all three residues). Every optimum matched the cut formula. The proof is all-order, independent of replay.

Two useful positive cases for the same decoder: if either prime layer is connected, enumerate its two or three translations and optimize the opposite components separately. If the bipartite component-incidence graph is a forest, group parallel marked sites into a score matrix on each edge and use tree maximum-sum message passing on the two- and three-element state sets. This is polynomial for fixed primes. The hard instances are the crossed component choices, not difficult transport edges.

## 2. Sharp single-prime majority width with DISJOINT uniform windows

There is a separate sharp result at one prime and one precision. Let the transport graph be disjoint paths modulo 2. Let the marked cuts partition all physical sites, and every cut have size at most four with strict-majority support cap (fewer than half its sites may be nonzero). Integrate the paths. A site-zero test is a Boolean literal in its component translation. Every cut permits either zero or one nonzero, so its cap is a conjunction of unary requirements or pairwise clauses saying at least one of any two sites is zero. The entire decision problem is 2-SAT.

At width five it is NP-complete, already when **all cuts are pairwise disjoint, exactly five sites, partition all sites, cap two**, all measurements at precision one, and all transports are paths.

Given a 3-CNF instance, use one distinct physical site per occurrence; put each variable's occurrences in one path component, with marks so the site vanishes iff that occurrence is true. Make a distinguished anchor path with five initial sites, then two separate anchor sites for EVERY clause; all anchor path differences zero. The five initial sites form a cut of cap two, so the shared anchor bit must be zero. For each clause use its three occurrence sites and its two private copies of the anchor to form a five-site cut of cap two (at least three sites must be zero). This is exactly the clause. All cuts are disjoint, and none reuses a physical anchor: only the common transport component is reused. The marked sites cover the whole graph. Variable assignments reconstruct the actual lift and vice versa. This is a polynomial reduction from 3-SAT ([Karp 1972, primary paper](https://www2.seas.gwu.edu/~simhaweb/champalg/tsp/papers/KarpOriginal.pdf)); NP membership is immediate.

One can also keep the graph a single path with mod2/mod4 transports, in the sense of the previously proved width-five theorem: encode all above potentials as even residues mod4, make each variable and anchor component a fine-path block, and join blocks by mod2 edges with mark zero. The five-site anchor cut forces the common coarse bit to zero as well. Thus the disjoint, equal-size, genuinely partitioning cap bank is NP-hard even in that connected version.

## 3. Archive bridges and scope

- [June S674 signed Lonely Runner unit-threshold tournaments](https://github.com/eliottcassidy2000/math/blob/82513abb4ab87ecfb9d46b0f2256dc63972c09e7/05-knowledge/hypotheses/HYP-2249-signed-lrc-unit-threshold-tournaments.md) proposed Ising/MaxCut for choosing sign gauges while preserving an observer orbit. Here the MaxCut objective is not merely analogical: the exact two-storey CRT zero-support formula realizes it.
- [June S546 p-adic tree cover trienerments](https://github.com/eliottcassidy2000/math/blob/82513abb4ab87ecfb9d46b0f2256dc63972c09e7/07-reflections/lrc-padic-tree-cover-trienerment-s546.md) distinguishes prime-power zero branches from product-modulus zeros. Here two easily decoded prime branches compose into a hard joint zero-set problem.
- [Two-prime Witt rails perfect at first digit](https://github.com/eliottcassidy2000/math/blob/82513abb4ab87ecfb9d46b0f2256dc63972c09e7/research/rh-witt-two-prime-perfect-at-first-digit-sharp-pentagon.md) has a polynomial first-digit coloring law due to its specific threshold geometry. The present hardness even at first digits does NOT contradict it: arbitrary overlapping component partitions and prescribed zero targets replace that geometric conflict graph.
- [Poveda Lemma 2.17](https://alejandropovedaruzafa.com/wp-content/uploads/2026/12/Arxiv.pdf) is a genuine coverage/surjective-decoder theorem under its large-cardinal hypotheses. Our exact graph integration provides existence and a coordinate-bounded decoder, but support remains an independent joint obligation. The two-prime setting also supplies a typed complexity-theoretic bridge to PH and arithmetic tensor geometry without claiming a complexity lower bound for the actual released absolute-shtuka proof.

Next: identify whether arithmetic origin (e.g. laminar ideal charts, restricted local overlaps, a typed tournament partition) forces low treewidth of this component incidence graph. That could turn the arbitrary-chart barrier into a tractable arithmetic section theorem.
