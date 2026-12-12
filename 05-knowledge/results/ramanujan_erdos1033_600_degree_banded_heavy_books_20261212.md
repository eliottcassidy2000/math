# From the Erdős #1033 degree-sum threshold to #600 books

Both problems concern triangles, but their observables differ: #1033 counts degrees of the three vertices in the ambient graph, whereas #600 counts triangles through one edge in a graph whose every edge is in a triangle. Three role copies and **two**, not three, degree bins connect them.

## An exact finite transfer

Let $h(n)$ be the minimum over (n)-vertex graphs with more than $n^2/4$ edges of the maximum triangle degree-sum. Let $e(N,r)$ be the least edge count forcing a book of $r$ triangles in an (N)-vertex triangle-covered graph (the assumption and threshold are those in [#600](https://www.erdosproblems.com/600)). For $G$ on $n\ge3$ vertices set $D=e(G)-\lfloor n^2/4\rfloor>0$. For any $K\ge1$, let $w=\lceil n/K\rceil$. If
```text
D > K² [e(3n,r) − 1],
```
then some single edge of $G$ is in at least $r$ distinct triangles, **each** of ambient degree-sum at least (h(n)-2(w-1)). Alternatively, (D>27K²[e(n,r)-1]) suffices without enlarging the host of the #600 application.

### Proof

Repeatedly find a triangle of degree-sum at least $h(n)$ in the remaining graph while its edge count is above Mantel's threshold, and delete its three edges. At least (D/3) edge-disjoint triangles are selected, and their degree-sums are at least $h(n)$ when measured back in $G$.

Give each selected triangle roles (a,b,c), for instance by ordering its vertices by ambient degree with a fixed tie-break. Bin only the degrees of (a,b) into intervals of (w) consecutive integers covering ([0,n-1]). One class retains at least (D/(3K^2)) selected triangles. Let (ell_a,ell_b) be the two bin lower endpoints. In that class, every selected third vertex has degree at least (h(n)-ell_a-ell_b-2(w-1)), just by subtracting the two upper endpoints from the original certificate. Thus **every recombination across the three role classes** has degree-sum at least (h(n)-2(w-1)) whenever it forms a triangle.

Place each retained triangle on three separate copies of the vertex set, one copy per role, and use only the union of their edges. There are at least (D/K^2) edges (the selected triangles remain edge-disjoint), all covered by triangles. The #600 threshold gives a book. A triangle in the role graph projects injectively on its three vertices because every lifted edge came from a nonloop original edge. On a fixed lifted edge distinct pages use distinct vertices in the remaining copy, so the projected book has the same number of distinct pages. Every page satisfies the stated degree bound.

For the alternative, independently color the original vertices with three role colors and retain a selected triangle in the chosen degree class only if every vertex lands in its assigned role. The expected fraction is (1/27); some coloring retains at least that fraction. Take its triangle union directly on (V$G$) instead. The degree bound and the same application of #600 finish.

### Implications and limits

For fixed density excess $\delta>0$, fixed $r$, and fixed $\epsilon>0$, take $K\ge2/\epsilon$. The Ruzsa–Szemerédi bound $e(N,r)=o(N^2)$ gives, for all sufficiently large (n), a common edge with $r$ pages whose degree-sums are all at least $h(n)-\epsilon n$. In particular, the constant $1.463877226961\ldots$ from [the pinned computer-assisted #1033 proof](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/erdos-1033-triangle-degree-sums/README.md) can be inserted using that source's lower bound. The finite transfer itself uses the definition of $h(n)$, independent of any particular lower-bound proof. The same finite formula also allows varying (r,K,D) without any uniform-in-$r$ appeal to Ruzsa–Szemerédi.

Cannot get this by greedily packing at least two triangles at the bare Mantel threshold: add one internal edge to a balanced complete bipartite graph, and all triangles share that edge. Conversely, that example has a large book, so it is **not** a counterexample to a near-threshold heavy-book theorem. The finite transfer does not settle either the successive-gap question or the ratio question of [#600](https://www.erdosproblems.com/600).

### Replay and archive context

Enumerated the 33,864 labeled graphs on 3–6 vertices. For each graph with a triangle used thresholds (L) and (L-2), with (L) its maximum triangle degree-sum, and (K=1,2,3). In 165,834 packing/bin replays the role lifts had no accidental repeated edges; all 212,250 lifted triangles (including recombinations) met the projected degree bound. There were 258 occurrences of a first–second role edge supporting at least two pages. This checks the finite construction, not the asymptotic Ruzsa–Szemerédi theorem.

The archive's [edge-edit residual degree filtration](https://github.com/eliottcassidy2000/math/commit/50c8a5bf) motivates measuring degrees before removing edges. Unlike an unmarked triangle profile, marking the two roles and retaining the ambient degrees lets the bound survive recombination.
