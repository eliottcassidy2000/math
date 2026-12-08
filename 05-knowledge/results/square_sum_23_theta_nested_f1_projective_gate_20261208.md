# Square-sum 23 is a physical nested gate

This extends the [square-sum onset study](collatz_mod6_20260922_w6_summand_closure_square_filter.md), the [four-probe tetrahedron](four_probe_tetrahedron_absorption_radix_carry_20261208.md), the [nested ternary Moore cover](nested_bucket_ternary_moore_cover_berggren_20261208.md), and the [harmonic sphere corner](harmonic_sphere_corner_tetrahedron_20261207/README.md). Write \(Q_n\) for the graph on \(1,\dots,n\) whose distinct vertices are adjacent when their sum is a square.

## The 15–17 run keeps a route; 23 has three genuinely different routes

At 14 the graph is a tree with leaves 8, 9, 10. At 15 the two new contacts are 1 and 10 (sums 16 and 25), making exactly the one cycle
\[
1-3-6-10-15-1.
\]
This is a literal \(C_5\), a degree-two Moore cycle on its own, inside the larger graph. The spanning path uses all but one edge. Both degree-three vertices 1 and 3 must lose an edge, so the sole possible deletion is \(1-3\). The path has endpoints 8 and 9. Vertex 16 attaches only at 9 and vertex 17 only at 8, each with sum 25. The endpoints change \(8,9\to8,16\to17,16\), but the repaired interior is unchanged. Vertex 18 attaches to 7 and makes three leaves, so that extension fails. This distinguishes endpoint handoff from new internal choices.

At 23 the new vertex has contacts 2 and 13 (sums 25 and 36). There are exactly three undirected Hamiltonian paths with endpoint pairs \(\{18,2\},\{18,9\},\{18,22\}\). Vertex 18 is the unique leaf, so orient all paths from it. Twenty edges are common to the three paths. Their components, retaining their ports, are
\[
\begin{split}
L&=(2,23,13,12,4,21,15,10,6,19,17,8,1,3,22),\\
R&=(9,16,20,5,11,14),\\
P&=(18,7).
\end{split}
\]
The spanning-path support (union, not all of \(Q_{23}\)) adds precisely four optional edges: \(7-2,\ 7-9,\ 14-22,\ 14-2\). The unused edges of \(Q_{23}\) are \(1-15,\ 3-6,\ 3-13,\ 4-5\).

The exact replay is deliberately small: set the first vertex to 18, then recursively extend the current path by every unvisited neighbor. With no pruning, this visits 326 recursive states at order 22, 677 at order 23, and 1242 at order 24, counting the root. The same initial vertex is forced by degree one at all three orders. Only at 23 does it reach a spanning state (three times). Taking the intersection of their edge sets gives the chains above. Pseudocode:
    visit(v, used, path):
        if len(path)==n: output(path)
        for w in 1..n:
            if w not in used and v+w is a square:
                visit(w, used+{w}, path+[w])
    visit(18, {18}, [18])

## A literal forbidden 01, with square labels attached

Starting down \(P\), let the eligibility bit \(e=1\) mean that at 7 the path enters \(R\) via \(7-9\) instead of entering \(L\) via \(7-2\). Let \(c=1\) mean that the bridge between \(L,R\) is \(2-14\) instead of \(22-14\). Then:

| \((e,c)\) | The chosen joins | Square labels | Terminal vertex |
|---|---|---|---:|
| 00 | \(7-2,\ 22-14\) | \(9,36\) | 9 |
| 10 | \(7-9,\ 14-22\) | \(16,36\) | 2 |
| 11 | \(7-9,\ 14-2\) | \(16,16\) | 22 |
| 01 | \(7-2,\ 2-14\) | \(9,16\) | impossible |

The fourth setting is not a bad numerical label or a missing edge. Both edges exist, but they compete for **the very same port 2**, which already uses the compulsory edge \(2-23\). Adding both gives degree three at 2. The two readings of square 16 in the legal crossed case are carried at distinct ports. Changing the crossed flag exchanges terminal vertices 2 and 22 only after eligibility; that exchange is not a graph automorphism (their degrees already differ).

The support at 23 is a theta graph between ports 2 and 14, with three internally disjoint routes of lengths **1, 7, 15**, plus the leaf 18 attached to the first interior vertex of the length-seven route (vertex 7). The possible cycle lengths of the theta are 8, 16, 22: all are even. This gives an unexpectedly sharp contrast with the odd \(C_5\) repair at 15. The 23 routes form a ternary **port choice**, but the support is bipartite; a cover of this support stays bipartite by pulling back its coloring. It is not an odd degree-two Moore cover. In general the same three-outcome gate works on a theta with route lengths \(1,r,s\), \(r\ge3,s\ge2\), if the distinguished leaf is attached to the first interior vertex of route \(r\), and only the respective path ports are used: starting at that leaf, one can go toward the first junction and then through the other long route, or go away toward the other junction and choose the long route or the single-edge bridge. Restoring the prospective fourth choice would use the same port twice.

## A field-with-one-element model, and the genuine projective indeterminacy

In the sense of [Deitmar-style monoid schemes](https://arxiv.org/abs/1005.0287), use the pointed commutative monoid on \(e,c\) with relation \(ec=c\). This is a model for the gate, not an ordinary one-element field. Its monoid prime ideals are \((0)\), \((c)\), \((e,c)\): if a prime contains \(e\), its ideal property and \(ec=c\) force it to contain \(c\). Recording vanishing-membership in order \((c,e)\) gives exactly the chain 00,10,11. Equivalently over \(\mathbb F_2\) the actual binary value pairs \((e,c)\) satisfy the same gate polynomial \(c(e-1)=0\). These are two readings of the model, not a claim that monoid prime ideals are numeric points.

The integral base extension is the union of the affine lines \(c=0\) and \(e=1\), meeting in \((1,0)\). Over \(\mathbb F_q\) it has \(2q-1\) affine points. Compactifying in the projective plane gives the two projective lines \(C(E-Z)=0\), still with one shared finite point; the two arms gain one different point at infinity apiece. Thus at \(q=2\) there is a literal **\(1+1+1\to1+2+2\), or \(3\to5\)**: the common point stays single while the arms gain boundary marks. The added points do not restore the forbidden affine corner. In particular this is not identifying \(\mathbb P^1_{\mathbb F_1}\) with the three Boolean values.

To see the difference between “not eligible” and “against the rule,” read \((e,c)\mapsto[c:e]\) on the Riemann sphere. The two eligible records \(10,11\) give 0 and 1. The outside record \(00\) is \(0/0\), no scalar direction before resolution. The forbidden record \(01\) would give the perfectly defined direction infinity, but it is **not on the admissible chart**. Even if one resolves \(00\) by continuing along the local admissible branch \(c=0\), which selects direction 0, that value does not make the original record eligible. This is the exact value-versus-domain distinction. The ambient rational map allows all directions in a blowup; the strict transform of the admissible chart near the origin is not the entire exceptional line. See also the [separate harmonic two-scale study](harmonic_sphere_corner_tetrahedron_20261207/README.md).

## The three-sheet width is not the same as the three routes

The parent of a Moore cover records one vertex with three preimages, and all three are legal. A square-sum repair records one forced support with three legal routes and one *incompatible* potential route. Both are naturally a parent with three children, and both have an exact outside/marked distinction, but one obtains branching by insisting on connectedness and odd length (\(C_m\to C_{3m}\)); the other obtains it by preventing reuse of a port. The minimal bridge is the **ternary address**, not an identification of the two host graphs or a field structure on path counts.
