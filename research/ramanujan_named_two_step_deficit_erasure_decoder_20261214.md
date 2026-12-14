# Recovering erased vertices from the named two-step deficit
2026-12-14 · Ramanujan

The [Clebsch extremal classification and missing-root identity](https://github.com/eliottcassidy2000/math/blob/822563f3e09e34a349a89dd3ce1dece14ef3ee07/research/erdos151_all_extremal_small_support_graphs_induced_in_clebsch_20261214.md) concern unmarked support graphs. The [known-support reservation rule](https://github.com/eliottcassidy2000/abstract-structures/blob/e21f0c17cbc4e5ed610602f6f6bf4ebc59740ceb/abstract-concepts/open-wedge-constraint-matching/known-supports-residual-certificate.md) suggests keeping the two actual ends instead of just the scalar deficit. Here that version of the deficit recovers a whole erased shell, up to permutations of its erased vertices and **fixing every visible name**.

## Theorem
Let G be a triangle-free strongly regular graph with parameters (v,k,0,μ), μ≥1. Suppose its parameters and the induced graph on the named surviving vertices are given, and r vertices were erased. The completion is unique up to relabeling the erased vertices if either
- k > μ(r−1), or
- k = μ(r−1) and r ≥ 5.

There is a deterministic polynomial-time decoder given the promise of a completion. Without that promise the same method, followed by checking the resulting graph, tests existence in these ranges. Examples: three erasures in Clebsch; six in Gewirtz; five in the M22 graph; eight in Hoffman–Singleton; and, conditionally on existence, 58 in degree-57 Moore. The theorem uses only the parameters, not global isomorphism uniqueness of the graph. Model parameters for these examples: [Brouwer–Haemers, *Spectra of Graphs*, §9.1.7](https://homepages.cwi.nl/~aeb/math/ipm/ipm.pdf#page=117).

### Decode the incidence block
Write the completion in blocks [A B; B^T C], with A known, B the visible-to-erased incidence, and C the erased induced adjacency. The two-step identity gives
```
M := (k−μ)I − μ A + μ J − A² = B B^T .
```
If M_ii=1, visible vertex i has one erased neighbor. Its full vector of adjacencies to visible vertices is exactly M_:i. Add this vertex to the visible graph, then recompute M with the enlarged adjacency. Erased-to-erased edges are thus reconstructed as the algorithm goes; no linear inversion is needed.

With s vertices still erased, let w be one of them and let d be its degree inside the erased set. Its k−d visible neighbors can fail to be private only by sharing an erased nonneighbor of w: adjacent vertices have zero common neighbors. Each of the s−1−d choices for such a nonneighbor accounts for at most μ visible neighbors. Hence there are at least
```
k−μ(s−1)+(μ−1)d
```
private neighbors. In the strict range there is always a singleton row, and the inequality only strengthens each time one vertex is added.

### At equality, one star is enough to restart peeling
At k=μ(r−1), only a first-round stall matters. With no singleton, each bound must be tight. All common-neighbor slots of each erased nonadjacent pair must be visible; furthermore a visible row's erased degree is at most two, since otherwise some overlap would be charged twice. If μ>1, tightness also forces d=0 at every erased vertex. If μ=1, an erased length-two path would use the unique common neighbor of its endpoints (the endpoints cannot be adjacent), which had to be visible. Therefore the erased graph is at most a matching in that case.

The positive rows are thus μ copies of each allowed pair, and the allowed simple graph is K_r, or for μ=1, K_r minus a matching. Two such rows have Gram entry 2 exactly when they are copies of the same pair; entry 1 means distinct pairs sharing an endpoint. The allowed graph has a vertex of degree at least four: this is immediate for K_r or r≥6, and if r=5 the matching leaves an isolate whose allowed degree is four.

Four distinct pair types whose rows are pairwise intersecting must share a common endpoint: a family with no common endpoint is contained in the three edges of a triangle. Any row meeting all four contains that common endpoint. Enumerate sets of four distinct row types with all six Gram entries 1, select any one, and recover the corresponding missing column by taking precisely the rows whose Gram entries against all four are positive. Adding this one vertex puts the remaining problem in the strict range and ordinary peeling finishes. If the graph is not promised to have a completion, reject impossible steps, and check the entire reconstructed adjacency and parameters before accepting. The construction is independent of the choice of singleton or star.

## The Petersen counterexample at exactly four erasures
Index Petersen by 2-subsets of {0,1,2,3,4} with disjointness as adjacency. Erase 01,02,03,04 and name the survivors (12,13,14,23,24,34) in that order. Their induced graph is three disjoint edges. The visible-neighbor masks of the four erased vertices are 11,21,38,56, using least-significant bit for 12. Swap visible names 14 and 23, an automorphism of the visible graph. The four masks instead become 7,25,42,52. Both completions are Petersen, but no relabeling of erased vertices changes the first multiset into the second. Three erasures always decode since 3>1(3−1). Equivalently the six visible rows represent the edges of K4, and maximal stars of size three cannot be told from triangles by the row intersection graph. This is a loss of local registration, not a loss of the global Petersen isomorphism type.

The mechanism is a dictionary entry between SRG completion, Gram factorization, and constraint reservation. It does not say that an arbitrary #151 support graph extends to a strongly regular graph, or solve the marked #151 problem.
