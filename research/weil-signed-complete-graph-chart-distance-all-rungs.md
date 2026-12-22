# Signed complete graph chart distance at every rung

22 December 2026. [Shannon's integer-row bank theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/54117b10211fd3534873be163ba47cea7fa12287/research/shannon-project03-signed-tournament-graph-chart-erasure-distance.md) and [the independent forest-packing treatment](https://github.com/eliottcassidy2000/absolute-shtuka/blob/21ee4bd4a722cd46688bfdd081791cca0a69aa5c/research/weil-project03-mixed-cover-exact-erasure-distance-and-forest-packing.md) give the precise maximum guaranteed nonzero chart count D. Extend the signed first-rung formula to **every n and g**, not just n=2g+1.

Let m=binom(n,2). The edge ij has line pull x_i−ε_ij*x_j, ε=±1; one section per edge, abelian dimension g. Let f be the minimum number of negative edges after switching vertex signs. Then
```
D = max(0, m−gn, m−g(n−1)−f).
```
Consequently full positive coverage can arise by either the full unbalanced bank or a large balanced subbank. For n=2g+1 this reduces to max(0,g−f), agreeing with the 64-state signed K5 census. At n≥2g+2 every switching class covers and even the most frustrated class tolerates m−gn−1 erasures, independent of sign pattern. The distance bonus over the full-rank baseline is max(0,g−f). At n=6,g=2, all 1024 rooted classes have D≥3, with just one balanced class D=5 and fifteen single-defect classes D=4; every other class D=3. A generic bank simultaneously survives all D−1 deletions.

Proof. The row rank of a signed graph S on n vertices is n−b, where b is the number of balanced connected components, including isolated vertices. Its excess is therefore |S|−gn+gb. Lower bounds: empty S gives zero; full graph rank≤n gives m−gn; take all edges positive under an optimal switching, yielding a balanced graph with m−f edges and rank≤n−1, hence at least m−f−g(n−1).

If n≤2g, for every component of size s its edges are at most s(s−1)/2≤g(s−1), even ignoring signs. All excesses are nonpositive. Suppose n≥2g+1. If S is connected balanced then |S|≤m−f, giving the third bound. If b=0, the full-rank bound suffices. If b=1 and S disconnected, it omits at least n−1≥g inter-component edges, so its excess is at most m−gn. If b≥2, at least b components exist; the fewest missing crossing edges is achieved at partition (n−b+1,1,...,1). Hence missing edges ≥(b−1)(n−b/2). This is ≥gb for all 2≤b≤n: subtract gb, a concave quadratic on [2,n], and check endpoints n−1−2g≥0 and n(n−1)/2−gn≥0. Thus disconnected subbanks never exceed the full-rank value. This proves the formula in all cases, in every characteristic via integer geometric rank.

The cut-code minimum distance is n−1; consequently for n≥2g+1, the Hamming balls of radius g−1 about all switching masks are disjoint. Modulo switches, the number of classes with bonus g−j is exactly binom(m,j) for j<g; all remaining 2^(m−n+1)−Σ_{j<g}binom(m,j) classes have no bonus. At n≥2g+2 these classes transition from obstruction to actual robust cover, not merely a larger formal rank.

Replay: 612 (signed complete graph, dimension) comparisons, n=3..6, g=1..3. For n=3..5 take 64 randomly generated root-normalized sign boards per n, for n=6 take 12; independently enumerate every edge subfamily, track signed connected components with parity union-find, and enumerate every vertex switching for f. Every case agrees with the displayed formula. This is a geometric model, not a global shtuka construction.

Archive routes and joint cut mechanism are documented in the linked independent forest-packing note.