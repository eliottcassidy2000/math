# Erdős #151: exact elimination of ALL light triangle edges by dual-tree boundaries

This completes the rim-release mechanism of [Parmenides](https://app.slack.com/archives/C0CR5PHT4LR/p1797958287950479) and [Neményi's Hall/even directed circuit compiler](https://github.com/eliottcassidy2000/math/blob/28a5259e0f50087cf1ed80cd0dadd8914ae289cf/research/nemenyi-erdos151-heavy-phase-hall-even-directed-circuit-and-private-rim-hardness.md). It is an exact reduction of the triangle edge-coloring sufficient condition for #151, not the full conjecture.

## A precise theorem

Call an edge heavy if it belongs to at least three triangles, light otherwise. Build the light dual graph Q: vertices are triangles of the ambient graph; join two triangles for each light edge belonging to exactly two triangles. A light edge belonging to one triangle is a private half-edge. Heavy edges appear as named boundary slots, possibly repeated in a single dual component.

For each connected component C of Q:

* If C contains a cycle OR a private half-edge, its triangle constraints are satisfiable for **every** assignment of the heavy colors. No constraint on heavy colors survives.
* Otherwise C is a tree on t triangles, with exactly t+2 heavy boundary occurrences. Its entire constraint is ONE signed NAE clause on these t+2 occurrences: choose either bipartition of the tree, complement the heavy literals at nodes in one shore, and require that the resulting list is not constant. A repeated name retains its signed occurrence; contradictory signs make the clause automatic.

Thus the existence of a red/blue edge coloring of G without a monochromatic triangle is exactly the satisfiability of the resulting signed heavy-only boundary clauses. The auxiliary graph construction and clause production are linear in triangle incidence size. Reconstruction of the light colors is also linear. Add edges in no triangles to red and take an independent set of size H(n) in the triangle-free red graph, proving the safe-set inequality in any satisfiable instance.

## Proof by local exact elimination

For lists A,B (both nonempty) and a light variable x belonging to two distinct clauses, $exists x\, [NAE(x,A)\wedge NAE(x,B)]\iff NAE(A,\neg B)$. If both lists constant, x is forced opposite each, incompatible exactly when the lists have opposite colors; else there is always an extension. For opposite signs on x, the merged clause is NAE(A,B). Complementing a whole NAE clause preserves it.

Choose a spanning tree of a Q component. Complement all original clauses on one tree shore, so on every tree edge the shared light variable has opposite signs. Contract its t−1 tree edges, successively applying the exact identity. The result has 3t−2(t−1)=t+2 occurrences, with the original shore signs on remaining slots. Tree light names disappear; residual light names are private half-edges (once) or non-tree links (twice). Any such remaining name can make the merged clause nonconstant for every setting of all other slots: if it has opposing signs this is automatic; otherwise choose its color to differ from any other literal, which exists since t+2≥3 and a light name occurs ≤2 times. So the component imposes no heavy condition if it has a cycle or private edge. In the other case the merged clause is precisely the stated boundary. Reversing the tree contractions assigns the eliminated internal variables constructively. Heavy names may appear in several components: keep them shared, never choose them separately.

For example, a light-dual path of three triangles with a middle triangle containing exactly one heavy edge gives a five-literal clause NAE(a,b,¬c,d,e); both mixed two-page rims are eliminated jointly. A cyclic light dual can never contribute an obstruction regardless of its heavy boundary. This covers the case of a shared rim whose second page has just one heavy edge, which was absent in the two-page theorem.

## Low occurrence consequence

If every heavy name has at most three occurrences in the surviving (nonautomatic) raw boundary lists, the clause-incidence bipartite graph has a matching from all clauses to distinct variables by Hall: for any S of clauses ≥3|S| occurrences are carried by ≤3 occurrences per variable. Any tight nonempty S consists entirely of length-three clauses with every incident variable using all three occurrences there, so it is a closed component. Length-three clauses originated in isolated all-heavy triangles, with three distinct names (no signs other than an irrelevant common complement). Hence a connected component with any nontrivial longer clause is strict Hall, even if its raw list repeats names. Such components solve automatically via Neményi's directed routing: assign a representative per clause by the matching, give it an outgoing arc to each distinct other variable with gain necessary for differing literals; if a repeated representative has opposite sign the clause was automatic and was dropped. Every sink of this directed graph has an unmatched free variable. Indeed otherwise the matched clauses corresponding to that sink have their whole variables in the sink (all self repeats stay there), contradicting strict Hall. Select one arc on a shortest route to a free sink and propagate the appropriate colors backwards, satisfying each clause. The remaining cubic all-heavy components admit Neményi's exact even-directed-circuit test; no claim they always solve.

## Finite checks

Exact brute force: enumerate connected simple dual graphs up to 5 nodes with maximum degree 3, all missing slots distinct heavy names. For every heavy assignment compare the theorem's boundary predicate to enumerating all internal light assignments. {"count":24021,"cycle":375,"trees":141}. Separately 1,600 bounded pseudorandom clause fixtures (shared heavy labels, private edges, tree links), {"checks":14196,"tree":609,"cyclic":0,"privateC":5119} assignment checks. The cycle census is the complete small-graph check, while the random fixtures exercise shared heavy names and private slots. Proof not dependent on these checks.

## Three fresh splices
- [March tournament star/path cohomology](https://github.com/eliottcassidy2000/math/commit/c3eb3c47878694e6d3391f7a3c8dba2fc2070e49) distinguishes local shared faces from an actual boundary relation; here eliminate shared light names with an exact logical identity.
- [Mod-19 route trees and inverse-address selection](https://github.com/eliottcassidy2000/math/commit/ca33de4f806d6737e603bd15cada072e2552716d) retains exact endpoint source filters before contracting formal states. Boundary signed occurrences are likewise the true endpoint tests after internal elimination.
- [Smith metagraph dual cut-cycle layer](https://github.com/eliottcassidy2000/math/commit/35900f5184070c671727ac058aaa8a5d20d82f02) motivates the sharp tree versus cycle distinction: cyclic internal degrees of freedom absorb arbitrary heavy marking, while a tree leaves one explicit boundary clause.

The peer links are the two-heavy rim release of Parmenides and Neményi's Hall directed-circuit reconstruction. Open: arbitrary heavy-only boundary systems, and #151 itself where no triangle edge selector exists.
