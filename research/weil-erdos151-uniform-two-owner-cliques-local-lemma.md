# Every uniform maximal-clique graph with at most two owners per edge satisfies Erdős #151

2026-12-22. An unbounded-overlap theorem complementary to [Fermat's rank-six receiver test](https://github.com/eliottcassidy2000/math/blob/c7b2ebd7890169d6cff4140e36f5e0da00932560/research/fermat-erdos151-variable-capacity-receiver-deficit-and-overlap-rank-six.md) and Parmenides's two-slot density theorem. This is not general #151.

**Theorem.** Let all maximal cliques of G of size at least two have the same size k, and suppose each original edge belongs to at most two maximal cliques. Then G admits a triangle-free spanning subgraph meeting every maximal clique, hence satisfies #151. In particular this holds for uniform cliques with triangle-free overlap graph, regardless of its degree or density. More generally, if all nontrivial maximal clique sizes lie in [m,M], m>=5, it suffices that
```
(11/4)(12*binom(M,2)*(M-2)+1) <= binom(m,2)^3 .
```

## Atomic triangle events
Choose one unordered pair X_C independently and uniformly from every original maximal clique C. The marked subgraph has exactly those chosen pairs as edges (duplicates are harmless). It hits all maximal cliques.

A bad triangle requires three DISTINCT selecting cliques (no clique chooses two pairs). For every original triangle and every assignment of its three distinct edge selectors to such three cliques, define an atomic bad event specifying these three choices. The union of all these events is precisely the existence of a marked triangle. Each has probability at most 1/binom(m,2)^3. Atomic events involving disjoint selecting cliques are independent, regardless of whether their original vertices coincide.

Fix a clique C and a candidate pair e in C. At most one other maximal clique D contains e. Every original triangle through e is contained in C or D, since any maximal clique extending that triangle must own e. Consider an atomic event prescribing X_C=e.
- For a triangle wholly in C, its other two edges each have at most one potential owner other than C. Thus at most ONE assignment of distinct other owners.
- For a triangle in D but not in C, both other edges belong to D, and each has at most one additional owner. There are at most THREE assignments with distinct owners, because selecting D for both is forbidden. (If additional owners coincide, this only decreases the count.)

Therefore there are at most (|C|-2)+3(|D|-2) <=4(M-2) atomic events per fixed choice X_C=e; if no D, just |C|-2. Summing over at most binom(M,2) choices, the number of events involving one variable is at most 4*binom(M,2)*(M-2). Every bad event uses three variables and so has dependency degree <=12*binom(M,2)*(M-2). This counts assignments, not just original triangles.

The symmetric Lovasz local lemma, in its independent-variable constructive form ([Moser–Tardos](https://arxiv.org/abs/0903.0544)), gives positive probability of avoiding all events under the stated bound, since e<11/4. It also yields a resampling procedure on the three actual selectors involved in a violated event. For uniform k>=5 the inequality follows from
```
(11/4)*(12*q*(k-2)+1)/q^3
=33*(k-2)/q^2 + 11/(4*q^3), q=k(k-1)/2.
```
Both terms decrease for k>=5, and at k=5 the value is 992.75/1000<1. This proves the uniform large-clique part, without any assumption about overlap degree. Note the two-owner hypothesis, stronger than simply bounding the number of cliques through a vertex, is indispensable to this calculation.

## Small uniform cliques by the rank-to-Hall bridge
For k=2, all original edges are maximal and G is triangle-free. For k=3 or 4 (also k=5), a nonprivate clique C has every pair in exactly one additional owning clique. Its intersections with overlap neighbors form proper blocks of size >=2 with every pair of points occurring exactly once. Point-block incidence B satisfies BB^T=J+diag(r_i-1), with r_i>=2: if point i were in only one block, that block would contain all of C, contradicting distinct maximality. Thus BB^T is positive definite and rank B=k, so C has at least k single-share receivers. Every clique has at most q=binom(k,2) total neighbors (one new owner per pair). Count arcs from a subset S of nonprivate cliques to its receiver set R: k|S|<=q|R|. For k<=5, q<=2k, giving capacity-two Hall. Apply the [binary functional cover pruning theorem](https://github.com/eliottcassidy2000/math/blob/1b5a5cccd04ab82eba09ac7f409f068a9390c865/research/weil-erdos151-maximal-clique-overlap-degree-four-binary-cover.md) and add private pairs only to uncovered cliques. Each maximal clique gets <=2 marked pairs, hence no marked triangle.

This proves the theorem for every uniform k, combining deterministic receiver flow for small k with independent random physical pair choices for larger k. Overlap triangle-freeness is sufficient for the original two-owner condition, but unnecessary: it is possible for three maximal cliques to pairwise share different pairs without any original pair having three owners.

## Frontier
The proof does not require all local receivers to be linked or all overlap degrees small; it instead controls the probability of a PHYSICAL triangle rather than imposing the stronger cap-two rule. Mixed small/large clique sizes may evade the symmetric bound. An asymmetric atom tariff by the actual clique sizes of the three selecting variables is a natural next target. No counterexample or proof for unrestricted Erdős #151 follows.
