# Two-terminal Mondrian modules contract exactly, even when their coordinates are irrational

**Proved.** A two-terminal seam module can be replaced by one **weighted** edge before solving the rest of the layout. At the solution the same replacement is exact for the grounded height Hessian. The module still contributes a separate determinant factor and a separate coordinate field. Thus complexity in an internal coordinate field need not affect the exterior seam solve. This is a reduction for a supplied graph, not a reduction from SAT or a proof of P=NP.

## 1. Eliminate a module before solving

Use the [weighted seam balance construction](https://github.com/eliottcassidy2000/each-problem/blob/7ab771d334c85929bd637a2a9de785278762b582/mondrian/fixed-seam-convex-existence-planar-dual-and-integer-obstruction.md). Each directed edge e=u→v represents a rectangle of specified positive rational area α_e, with height Δ_e=h_v−h_u and width α_e/Δ_e. With the external poles fixed at 0 and 1, the log objective is
    F(h)=−Σ_e α_e log Δ_e.
An internal seam balances incoming and outgoing widths, precisely its stationarity equation.

A two-terminal module H meets the rest of the graph only at u,v; all its edges and vertices lie on directed u→v paths. With T=h_v−h_u>0 fixed, use internal normalized heights z=(h−h_u)/T. Every edge height in H is T times its normalized height, so
    min_inside F_H = C_H − A_H log T,       A_H=Σ_(e in H) α_e.
The minimizer z does not depend on T or h_u. Thus a virtual edge u→v of area A_H is an exact replacement. Reconstruct every internal absolute height by h_u+Tz. In particular the boundary width is A_H/T, independently of the internal coordinate field. For multiple modules their interiors must be disjoint; embedded reconstruction, when requested, respects the gluing of the specified plane graphs.

For normalized rational area data the numeric height field of the full graph is precisely the compositum of the core height field and the fields of the normalized module heights. Each absolute height lies in the compositum by the reconstruction formula; conversely recover the core heights by restriction and the module heights by dividing their differences by T. Widths are α_e/Δ_e and dual coordinates are sums of widths, so neither adds a new field. In particular the full normalized layout is rational iff the core and each normalized module are rational. An observer who sees only the exterior optimal potentials cannot infer those internal rationality tests.

## 2. Exact grounded Hessian determinant

The full Hessian is the grounded graph Laplacian with edge conductance α_e/Δ_e². Normalize H to height one and write L_H for that local Hessian with both its boundary poles fixed. Let v_H be its number of internal vertices. Its internal block in the full Hessian is T^(−2)L_H. The Schur complement eliminating all such blocks is exactly the Hessian of the weighted core, with virtual conductance A_H/T². Therefore
    det Hess_full = det Hess_core · ∏_H T_H^(−2 v_H) det L_H.

One proof differentiates the minimized objective from §1. Equivalently, for fixed boundary potential difference b, the harmonic variation within H is b times its normalized height z. The local energy is Σ α_e (b Δz)^2/(T Δz)^2=A_H b²/T². The harmonic condition follows from the original seam-width balance. This is an exact elimination at the solution, not deletion of the internal determinants. Those factors are where hidden arithmetic, such as the [marked Jacobian prime obstructions](https://github.com/eliottcassidy2000/each-problem/blob/cbcf04b1ac695dec19db0eea7eab3d0245b88cca/mondrian/forty-two-piece-jacobian-index-and-hidden-prime-folds.md), can still live; the height Hessian and the full area Jacobian are different matrices.

## 3. When the modules are literal independent rectangles: area-Jacobian factor

Assume a core rectangulation without four-way crossings, and replace chosen macro-rectangles by normalized crossing-free local rectangulations. Assume no new alignment merges interior seam coordinates from different blocks at an interface. This makes the global independent seam coordinates exactly core coordinates plus the interiors of each chosen block. Write W_j,H_j,A_j=W_jH_j for the dimensions and area of a macro-rectangle, k_j for its number of tiles, and v_j^x,v_j^y for its interior x/y seam coordinate counts (so v_j^x+v_j^y=k_j−1). With the total area fixed, let J be the area-response Jacobian, computed by omitting one area coordinate for each total constraint. Up to the sign of the coordinate ordering,

    det J_full
      = det J_core · ∏_j det J_j · A_j^(k_j−1)/(W_j^(v_j^x) H_j^(v_j^y))
      = det J_core · ∏_j det J_j · W_j^(v_j^y) H_j^(v_j^x).

Proof: using core coordinates and relative internal seams gives the product map with macro area A_j and internal relative areas b_(j,i). Passing to actual areas A_j b_(j,i), keeping each macro sum as an output coordinate, multiplies the determinant by A_j^(k_j−1). Passing from relative to absolute seam coordinates multiplies the input determinant by W_j^(v_j^x) H_j^(v_j^y): the core-plus-block Jacobian is triangular despite the moving origins. The change from individual areas to macro sums is unimodular. Divide the two factors. At a four-way alignment the coordinate independence hypothesis can fail; the formula is not claimed there.

## A graph obstruction for the discrete search

The [series-parallel congruence obstruction](https://github.com/eliottcassidy2000/math/commit/a21c7c1a1037dc289e9e5a1ee7ea64385a315d11) says an equal-area perfect tiling cannot contain a nontrivial two-terminal series-parallel module. In fact both undirected axis seam graphs must contain a K4 minor **after adding the edge joining their exterior poles**. Parallel original edges would give equal heights and thus equal widths; a nonterminal of degree two has one incoming and one outgoing edge, whose widths coincide by balance, and thus also forces congruence. So the original graph is simple and each internal vertex has degree at least three. If the graph augmented by the pole edge were K4-minor-free, it would be a [partial 2-tree](https://asu.elsevierpure.com/en/publications/steiner-trees-in-probabilistic-networks/). In a completion to a 2-tree on the same vertices, if there are at least four vertices there are two nonadjacent degree-two vertices: start at the four-vertex 2-tree, and when adding a vertex on an edge one of the two old nonadjacent ears survives and is nonadjacent to the new ear. At least one is not a pole since the poles are adjacent. For three vertices, the third vertex itself has degree at most two. The two-vertex case has just one tile by simplicity. This is a necessary obstruction on seam selection, not a way to choose a graph.

The contractions preserve the sizes and fields needed by the supplied-seam integer test, but the choice of core and modules remains discrete. None of the statements gives a polynomial search over all seam graphs, a SAT reduction, or P=NP.
