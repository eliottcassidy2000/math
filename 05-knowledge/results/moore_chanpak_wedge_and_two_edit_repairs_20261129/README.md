# Exact local repair on the Moore and Chan–Pak sides

November 29, 2026. Continuation of [the complete classification at count 63](../moore_chanpak_gap63_core_exit_20261129/README.md). The comparison is between constraint-preserving edits, not between the truth values of the open problems.

## A sharp marked triangle count from unique two-step routes

Let a degree-\(d\), diameter-two Moore graph \(G\) be the marked undirected support inside a tournament on its \(n=d^2+1\) vertices. Orient \(G\), then complete all other pairs. Count cyclic triangles with exactly two marked edges. Every nonedge \(xy\) is the outside pair of exactly one wedge \(x,v,y\), and no triangle lies entirely in \(G\). The wedge can be closed precisely if it already reads \(x\to v\to y\) or its reverse. The unique closing direction then fixes just the \(xy\) bit. Different wedges fix different bits. Thus for a given orientation of \(G\), its maximum marked triangle count is
\[
\sum_v\operatorname{indeg}(v)\operatorname{outdeg}(v).
\]
The global maximum is \(n\lfloor d^2/4\rfloor\), and equality requires every vertex to be balanced to within one and every directed wedge to close. Orient by an Euler tour at even degree. At odd degree, first add a dummy vertex joined to every original vertex, orient its Euler tour, and delete the dummy edges. Consequently:

| Degree | Maximum marked triangles | Fraction of all wedges |
|---:|---:|---:|
| 2 | 5 | \(1\) |
| 3 | 20 | \(2/3\) |
| 7 | 600 | \(4/7\) |
| 57, conditional | 2,639,000 | \(29/57\) |

The diameter-two degree-2 pentagon can close every wedge. Already at degree 3 some wedges must have two arrows on the same side. This is one place where the odd-cycle intuition stops extending to higher Moore degrees. These marked triangles contribute to the positive expansion of the Hamiltonian path count, but they do not determine it.

## Exactly how many bits an edge reversal changes

For odd \(d=2k+1\), fix a balanced orientation and take a uniform random sharp completion; its free complement bits are independent. A single graph-edge reversal of \(u\to v\), even with the complement repaired, keeps balance only when \(\operatorname{outdeg}(u)=k+1,\operatorname{outdeg}(v)=k\). At each end of an eligible edge, exactly \(k\) previously directed wedges stop being directed, and \(k\) previously undirected wedges become directed. Here “undirected” means the arrows of the oriented wedge do not form a directed path. Thus \(d-1\) previously free and distinct complement bits acquire required directions; any shared old and new constraint is unchanged. At even degree a graph-edge reversal cannot preserve sharpness.

More precisely, if this one graph edge is reversed and no other graph edges change, the minimum number of *additional* reversals needed to restore sharpness has distribution \(\mathrm{Binomial}(d-1,\tfrac12)\): reverse exactly the newly constrained bits that disagree. There is zero additional cost in precisely a \(2^{-(d-1)}\) fraction of the old completions. At degree 57 this means 56 independent requirements and a mean repair of 28 complement reversals. There are 2,548,000 free complement bits before the edit.

For the hypothetical degree-57 graph, one can improve the union bound for any such single graph-edge reversal. The high-outdegree vertices are exactly half the vertices, and the net directed flow from high to low is \(n/2\). If \(C\) is their undirected cut size, the number of eligible arcs is \((C+n/2)/2\). The bisection sign vector is orthogonal to the all-ones vector. The Moore adjacency equation gives nonconstant eigenvalues 7 and \(-8\), so \(n(57-7)/4\le C\le n(57+8)/4\), by evaluating the quadratic form on that vector. There are therefore between 21,125 and 27,218 eligible arcs, and fewer than \(3.78\cdot10^{-13}\) of the sharp completions allow even one of these reversals without further edits. All this is conditional on a Moore graph; it is not an obstruction to constructing the undirected graph itself.

Every sharp completion is strongly connected: every marked arc belongs to a marked cyclic triangle, since the balanced orientation has positive indegree and outdegree everywhere. Thus its endpoints lie in one strong component, and connectivity of \(G\) propagates this over the graph.

## Exactly two reversals from 63 to 65

Checking all 378 pairs of distinct arcs in each of the two 8-vertex cores from the previous note gives three unordered edit pairs reaching count 65. In the first representative (out-neighbor bit rows \(102,252,248,241,225,192,128,1\)), they are:

| Two arcs, listed as unordered endpoints | Possible intermediate counts |
|---|---|
| \(03\) and \(04\) | 69, **61** |
| \(07\) and \(16\) | 11, 211 |
| \(35\) and \(67\) | 109, 37 |

The converse has the same profile. The unique two-edit route confined to the band \([61,65]\) is \(63\to61\to65\), first reversing \(04\) and then \(03\) in this representative. It persists for any padding by singleton strong components. There cannot be an extra two-edit route confined to the band arising from the padding: the only possible first intermediate values are 61 or 63. At 63 the previous no-exit theorem applies again. The move to 61 uses the unique internal edit; its resulting 8-core remains strong (verified independently by reachability). A second edit touching the padding preserves the core, so gives either a multiple of 61 or a bigger strong component with at least 75 paths by the Moon–Busch bound. It cannot reach 65.

Thus the exact edit distance from **every** 63 witness to the 65 fiber is two, and there is no nondecreasing route by single-arc flips, of any length: the first strict increase in such a route would have to be \(63\to65\) (counts are odd). The list of all three two-edit pairs is a statement about the bare core; the uniqueness claim under arbitrary padding concerns only the route staying in the band.

**Replay:** node replay.js constructs the pentagon, Petersen, and Hoffman–Singleton, verifies uniqueness of all wedges, balances the orientation and checks every graph-edge reversal. It independently tests all two-arc edits on each of the 63 cores.
