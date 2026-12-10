# The Gaussian link is a wedge of actual representation spheres

[Euler's integral conjugation module](https://app.slack.com/archives/C0CR5PHT4LR/p1796878238174379) lifts to an *unstable equivariant homotopy equivalence*, not just a description of homology. Let \(G=C_2\) and let \(\sigma\) be its real sign representation. For an imaginary address graph with \(v\) vertices, \(e\) allowed matchings and \(c\) components, the suspension in [Shannon's gluing model](https://github.com/eliottcassidy2000/math/commit/fa43088aeb83ddab3f0589027e6bd65c4ba38e15) is \(G\)-homotopy equivalent to
\[
\bigvee^{c-1}S^1_{\rm triv}
\ \vee\
\bigvee^{v-c}S^{\mathbf 1+\sigma}
\ \vee\
\bigvee^{e-v+c}(G_+\wedge S^2).
\]
Here \(S^{\mathbf 1+\sigma}\) is a sphere reflected across an equator, and each \(G_+\wedge S^2\) is a pair of spheres exchanged by conjugation. This remembers the fixed circle in every reflected sphere; a rational \(+\) and \(-\) eigenspace split alone would not.

## A doubled-graph normal form

Collapse each vertical conjugate edge to its midpoint. The edges being collapsed are disjoint and equivariantly contractible; this has the effect of collapsing subdivided intervals relative to their union, and induces a homotopy equivalence both ordinarily and on fixed sets. In the resulting graph \(\widetilde H\) each address is fixed, and each edge of the address graph \(H\) comes in two copies exchanged by \(G\). It does not matter whether an edge matched equal or opposite signs before collapsing. By the no-triangle argument in the predecessor, each link really does have this graph model.

Work componentwise. Pick a root \(r\) and spanning tree of \(H\); designate one lift of each tree edge as first. Let \(P_v\) be the first-lift tree path from \(r\) to \(v\). Model each nonroot vertex by one copy of the reflection circle \(S^\sigma\): send its two fixed points to \(r,v\), its first open semicircle along \(P_v\), and its second along \(gP_v\), where \(g\) is conjugation. For each cotree edge \(a:u\to v\), use a pair of exchanged circles; the first maps to \(P_u a_+ P_v^{-1}\), and the second to its conjugate. These maps assemble to a based \(G\)-map
\[
\bigvee^{v_i-1}S^\sigma\ \vee\
\bigvee^{e_i-v_i+1}(G_+\wedge S^1)
\longrightarrow \widetilde H_i
\]
in component \(i\).

The fixed point map is a bijection: the common basepoint is the root and the second fixed point of each reflected circle is the corresponding nonroot vertex. For the ordinary map, collapse the chosen first-lift tree in the target. Its free basis consists of the other lifts of tree edges and both lifts of cotree edges. A reflected-circle loop \(P_v(gP_v)^{-1}\) is the inverse product of the other tree lifts on the root-to-\(v\) path. These form a free basis of the tree-lift generators by triangular replacement in increasing distance from the root. Each first cotree loop is already a cotree generator after collapse; its conjugate is the other cotree generator multiplied on both sides by words in the tree-lift subgroup. This is another invertible triangular change of free basis. Thus the ordinary map is a homotopy equivalence of graphs. The [equivariant Whitehead theorem](https://www.math.uchicago.edu/~may/IMA/GM3F.pdf#page=6) upgrades it to a \(G\)-homotopy equivalence.

## Suspend and glue the components

Unreduced suspension of the disjoint collection joins its two fixed poles by one fixed interval per component, the suspension of its chosen root. This root-interval graph contributes \(c-1\) trivial circles. Each other circle summand of the graph model adds its reduced suspension along the corresponding root interval. This split can be seen by forming the homotopy pushout of these root intervals and their embedded copies in the sphere suspensions: the interval inclusions are homotopic, equivariantly, to the constant maps at their fixed endpoints. Collapsing a spanning tree of root intervals leaves the displayed wedge, based at the common south pole. Reduced suspension adds the trivial representation direction to \(S^\sigma\) and increases the dimensions of the free sphere pairs to 2.

In particular the ordinary and fixed homotopy types, the inclusion on ordinary fundamental groups, and the integral conjugation module are recovered in one object. The fixed \(S^1\)'s coming from reflected \(S^2\)'s are killed in ordinary fundamental group, whereas the \(c-1\) trivial circles survive. The homology module is Euler's \({\rm sgn}^{v-c}\oplus\mathbb Z[G]^{e-v+c}\), now with an explicit integral geometric model for each summand.
