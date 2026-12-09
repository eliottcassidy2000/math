# Eight cases, two exact transfer obstructions

**Status:** a conditional Moore-to-plane edge budget, a quantitative obstruction to one Chan–Pak compilation, and a polynomialization obstruction for the direct Collatz lift. None proves Chan–Pak or Collatz. These are consequences inside explicit transfer models, not claims of logical independence of the conjectures.

## What the case split says

Let M be existence of a degree-57 diameter-two Moore graph; let c be the arbitrary-coloring unit-distance chromatic number of the Euclidean plane; and let J be the constant-nonzero-Jacobian polynomial automorphism conjecture on C². The [exclusion of five colors](https://github.com/openai/math/tree/main/preprints/The-Euclidean-plane-is-not-five-colorable-September-23-2026) leaves c=6 or 7 with the classical seven-color upper bound. [The degree-57 existence question](https://arxiv.org/abs/2610.04815) is not settled by the known restrictions. The [higher-dimensional counterexamples](https://arxiv.org/abs/2608.00222) do not settle J in dimension two over C. In particular a real local diffeomorphism or a finite-characteristic counterexample would address a different hypothesis.

The following table records what the tested routes actually give. Each cell has both J branches, i.e. the eight cases in total.

| Moore graph | Plane six colors | Plane seven colors |
|---|---|---|
| Exists | In any planar placement at least 4,605 Moore edges are nonunit. | In any planar placement at least 2,090 Moore edges are nonunit. |
| Does not exist | Any construction forcing a degree-57 Moore graph is blocked; this is not by itself a restriction on arbitrary tournament orbits. | The same restriction on a construction forcing that graph. |

For either column and row: if J is true, it applies only after constructing one globally polynomial Keller map; if J is false, its counterexample must still be transported by an explicit map. No such transport to either target is supplied by the three truth values. The specific Collatz branch lift fails the polynomial premise regardless of J (Section 4).

## 1. Moore versus unit distances: a quantitative, real implication

If G is the degree-57 Moore graph, n=3250 and its adjacency satisfies A²+A=56I+J_all, since adjacent pairs have no common neighbor and nonadjacent pairs have exactly one. On constants A=57; on the orthogonal complement the eigenvalues are 7 and −8. Both occur by trace zero. Let E_7 be orthogonal projection onto the eigenvalue-7 space. For any vertex subset S of size s,

    2 e(S) = 65 s²/3250 − 8s + 15 ||E_7 1_S||².

This is just the three-component spectral decomposition of the indicator, including the nonnegative projection term. It gives alpha(G)≤400, hence χ(G)≥9 (not equality). Every induced subgraph on at least 2801 vertices is not seven-colorable; with six colors the corresponding threshold is 2401.

More sharply, for any partition into c color classes of sizes s_i, the number of monochromatic edges has the exact energy ledger

    e_mono = (3250/2)(65/c−8)
             + (65/(2·3250)) sum_i (s_i−3250/c)²
             + (15/2) sum_i ||E_7 1_(S_i)||².

Apply a proper c-coloring of the plane to the positions of all vertices under any placement. Each monochromatic edge fails the unit-distance condition. Taking ceilings of the first term gives 4,605 or 2,090, respectively. No injectivity assumption on the placement is needed, and no conclusion that the Moore graph itself cannot exist follows. In particular a scheme trying to carry its edges directly into a planar unit-distance obstruction cannot be repaired by deleting fewer than those numbers of edges. The covariance terms also show what would be lost by looking only at first-order color counts.

## 2. Trying the Chan–Pak route: an unavoidable replacement tax

[The older induced-conflict construction](chanpak_cross_problem_theorems_20261114/CONFLICT_GRAPHS.md) encodes a finite graph G by marking one directed odd cycle C_v for each vertex v of G. Two marked cycles meet at precisely one shared port when v~w, and are disjoint otherwise. Use at least one private vertex per cycle, so ell_v=|C_v| is odd and at least max(3,deg(v)+1). Completing the edges and making the host strong does not remove the markings.

For a multivariate independence polynomial Z_G(w)=sum_(I independent) ∏_(v in I) w_v, the selected cycles contribute Z_G(2) to H(T) by [Grinberg–Stanley's packing formula](https://arxiv.org/abs/2307.05569). But here is a stronger obstruction than the existence of an unmarked cycle. Let t_v be the number of directed triangles contained in V(C_v) when ell_v≥5, and put t_v=0 otherwise. Then

    H(T) ≥ Z_G( 2(1+t_v) : v in V(G) ),
    t_v ≥ ell_v−2 when ell_v≥5.

For each independent set, independently replace any selected long marked cycle by any of its internal directed triangles, or keep the original. All replacements remain disjoint because they stay in their allocated marked vertex sets. Every resulting pack is distinguishable: a triangle cannot be contained in two marked sets that meet in at most one point, and none of the replacement triangles is a marked singleton cycle of length three from a different set. The pack weights are 2 per chosen cycle, giving the multivariate bound.

For the triangle lower bound, the tournament on the vertices of any marked directed cycle is strong. A strong tournament on ell≥4 has a strong (ell−1)-subset from pancyclicity (the older construction note gives an elementary proof). The remaining vertex belongs to a cyclic triangle: if no arc went from its out-neighbor set to its in-neighbor set, its out-neighbors could not reach it. Induct from a directed three-cycle; there are at least ell−2 triangles.

By finite compactness either plane chromatic case admits a finite unit-distance witness of chromatic number c. A minimal c-chromatic subgraph has minimum degree c−1. If such a witness is fed into this port-per-edge construction, every marked cycle has length at least seven, in **both** c=6 and c=7 cases. Thus H(T)≥Z_G(12), not merely Z_G(2), in this construction. The graph witness is real and can be encoded, but the intended counting observable is not preserved. This is a concrete negative result about a tempting Chan–Pak route, not a prohibition on alternative completions, weighted cancellation, or a different tournament construction. In particular a proper finite transfer first has to control replacement and cross-cycle packs or find a different integer readout.

## 3. Why the other Moore branch doesn't complete the proof

If M is false, a valid implication “positive Collatz non-descent ⇒ degree-57 Moore graph” would prove Collatz in that branch. The prior [Collatz voltage-to-tournament chart](collatz_moore_phase_quotient_20261209/README.md) does not have that conclusion. A translation around a marked loop can give a fixed-point-free return and a long degree-two Moore cycle. The *degree-57* condition requires every specified pair of branches to satisfy the full unique-route equation, including all alternate two-step matchings. Neither a single holonomy, a 56-cycle, nor an order-56 residue clock establishes these equations. If M is true, the spectral result above prevents gluing the whole degree-57 graph into a planar unit-distance graph in either color case, so that natural shortcut to an obstruction is unavailable too.

## 4. The planar Jacobian premise fails for the direct Collatz lift

The [previous two-coordinate lift](collatz_jacobian_lift_and_normalized_height_20261209.md) has affine branch maps

    F_b(x,y)=((3^b x+b)/2, (2/3^b)y),    b=0,1,

each with determinant one. No polynomial map F:C²→C² agrees with these formulas on all legal positive initial states (n,1). Its first coordinate restricted to y=1 would be a polynomial in x equal to x/2 at every positive even integer, so it would be identically x/2. It cannot also equal (3x+1)/2 at every positive odd integer. This does not exclude polynomial lifts with a different carrier; it excludes using J on the physical pair of branches without first changing the problem. The branchwise determinant identity remains useful for measuring the carry, not for globalizing the parity selector.

## Direction left open

The three switches are not eight independent sources of arithmetic information. In the tested Chan–Pak path the actionable variable is **unmarked packing mass under a legitimate gluing**. In the Collatz path it is **a faithful height/routing constraint on one stabilized address**, rather than a finite clock without all the Moore equations or a determinant on disconnected parity charts. The edge-budget and replacement-tax theorems give checkable targets for bridges in all eight leaves; neither supplies a proof of either conjecture.
