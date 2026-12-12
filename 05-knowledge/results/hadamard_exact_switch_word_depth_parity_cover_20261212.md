# Exact switch-word depth is controlled by the bipartite double cover

Let G be a connected simple bank of permitted tournament arc switches on at least three ports. Each switch contributes S_ij=E_ij-E_ji (the sign depends on which way the original arc pointed, and is irrelevant to the integral span). Let W_l be the integer span of products of exactly l switches, with repetitions allowed and without identities inserted.

**Exact-depth theorem.** For every l>=3, W_l is precisely the coordinate sublattice spanned by E_ab for which G has a length-l walk from a to b. Equivalently, a coordinate is present iff its distance in the bipartite double cover from (a,0) to (b,l mod 2) is at most l. The lattice at these depths is saturated. This concerns synchronized composition at exactly l operations, not the sum of the first l word spaces.

## Proof

An entry in a product can only come from a walk following the given sequence of undirected switch edges. If all edges are the same, there are exactly two walks, one from each endpoint. Otherwise look at the first change of edge. The two distinct edges must share a vertex for any walk to survive. At the shared vertex there is only one legal continuation, so exactly one of the two possible initial walks can survive. Thereafter each edge forces the next step. The product is then either zero or a single signed matrix unit, with coefficient a unit over Z.

It follows that any walk using two or more distinct edges realizes its endpoint unit directly. A walk using just one edge can be replaced without changing its length or endpoints. If l is odd, the endpoints are adjacent and l>=3: insert a two-step detour at whichever endpoint has another neighbor. For even l>=4 the walk is a return: the start either has two neighbors, allowing two different two-step detours, or can reach a second edge by first moving to its unique neighbor, taking that edge and returning. Extend to the desired length by adding two-step backtracks. This uses connectedness and at least three vertices.

Finally in the cover, each edge flips parity, and any shortest reachable walk can be lengthened by two-step backtracks. This gives the stated distance condition and proves saturation by the single-unit realizations.

## Low depths and consequences

* At depth 1 each edge carries an antisymmetric pair, not separate entries. At depth 2 the distinct-edge walks give individual off-diagonal entries; the squares add the diagonal vectors E_ii+E_jj. On a connected bipartite bank those diagonal vectors have equal side sums and span all such integral diagonals. On a connected nonbipartite bank they span the even-total diagonal lattice. Along a path alternating sums give the appropriate signed difference of endpoints; in a nonbipartite component an odd cycle first supplies twice one endpoint, which gives the stated exact lattices.
* For a bipartite bank, even depths never leave the two diagonal blocks and odd depths never enter them. Matrices may be generated after mixing depths without ever being available at a single synchronized depth.
* For a nonbipartite bank, at depths >=3 the least sufficient depth of either parity is the largest distance from sheet 0 to that sheet in the cover, raised to at least 3 with the required parity. For C_(2r+1) with r>=2 the cover is C_(4r+2), so the first full even and odd depths are exactly 2r and 2r+1. As a contrast, after allowing all lengths up through a bound, the whole matrix algebra has already appeared at max(r,4) for these cycles: ordinary paths supply off-diagonals of distance >=2, three-step detours separate adjacent entries, and the four-step returns supply every diagonal. For r>=2 there are no triangles, so an odd-total diagonal is unavailable by depth three.
* Exact multiplication enumerated up to depth eight gave individual signed-unit counts 0,2,4,5,4,5,4,5 on the three-port path; 0,6,9,9,9,9,9,9 on the triangle; and 0,10,20,25,25,25,25,25 on the pentagon. Each count agrees with the walk and short-depth formulas.

Thus there are two different memory budgets: cumulative algebra generation and synchronized transport. A comparison can have every unit in its generated algebra but lose the entire diagonal at an odd gluing time. The double cover records exactly this surviving phase, without retaining the full paths.
