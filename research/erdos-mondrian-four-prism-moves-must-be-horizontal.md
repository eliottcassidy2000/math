# Every four-move square–hexagon prism dissection preserves height

Let two equal-height right prisms have parallel axes and equal-area regular square and hexagonal bases. Allow arbitrary relative placement, oblique polyhedral cuts, disconnected pieces, and vertical components in the displacement vectors. **In any dissection with at most four distinct translation vectors, their vertical components are all equal.** After aligning bottom heights each move is horizontal. In particular, every optimal bank slices into planar four-move dissections at almost every height. The pieces need not be extrusions; the bank of motions cannot be genuinely vertical.

This closes the noncoplanar branch of [Littlewood's prism test](https://github.com/eliottcassidy2000/math/blob/b794f90c0a550077920e09e7a4375efc884b0110/research/littlewood-mondrian-prism-four-shifts-noncoplanar-test.md). It is a rigidity theorem for the optimal parallel-axis bank, not a restriction on banks with five or more motions.

## Two additive vertical flags

Let \(E\) be the horizontal plane and \(Z\) the upward vector whose length is the common prism height. Subtract the first move from the target. Let \(V\subset\mathbb R^3\) be the rational span of the other move differences, and \(V_E\subset E\) its horizontal projection. Both have rational dimension at most three.

Fix an unoriented base direction \(d\). Keep oriented boundary facets parallel to \(d+\mathbb R Z\); in their oriented boundary chains keep only vertical edges.

* **Length flag:** weight an oriented vertical segment by its signed length times \(f(\operatorname{proj}_E x)\), which is constant as a weight along that segment. For \(f\) a quadratic product of rational linear forms on \(E/V_E\), this flag is unchanged by every relative move.
* **Endpoint flag:** weight a segment \(a\to b\) instead by \(g(b)-g(a)\). This is unchanged if \(g\) factors through \(\mathbb R^3/V\).

The flags are additive: take a common polyhedral subdivision, cancel internal facets as oriented chains, then take their boundaries and select the vertical segments. Subdivision of segments preserves the endpoint sum by telescoping, and signed lengths by additivity. Cancellation can be carried out within each selected supporting plane; no integration of discontinuous rational-linear forms is necessary.

On a prism the length flag is, up to a fixed sign convention, the common height times the planar endpoint sum over sides parallel to \(d\). On a prism the endpoint flag is the same kind of planar endpoint sum, but with each base vertex \(x\) weighted by \(g(x+Z)-g(x)\); the bottom layer may be at any height. These statements follow by tracing the two opposite vertical edges of each selected rectangular side facet.

## The horizontal projection has rank three

The length flag gives equality of all planar quadratic endpoint sums in \(E/V_E\). Apply the [published square–hexagon endpoint argument](https://github.com/kanicoro0/regular-polygon-four-translations/blob/main/paper/main.tex), which depends only on those equalities: at most one side direction is shared, so all direction sums vanish by telescoping over directions. The hexagon's radii vanish in the quotient (three successive radii satisfy \(u_0+u_2=u_1\), inconsistent with a common nonzero radius up to sign), and a square side vanishes as well. The equal-area hexagon radius span \(D_6\) has rational dimension two and is disjoint from the square radius span by the manuscript's separation lemma. Consequently \(\dim_\mathbb Q V_E=3\). In particular \(V\to V_E\) is injective, so the nonzero vertical vector \(Z\) does not belong to \(V\).

## Lift all three constraints back to the actual bank

Write \(W=\mathbb R^3/V\) and let \(F:W\to\mathbb Q\) be any rational linear form. In the endpoint flag take \(g(x)=F([x])^3\). The difference across the prism height is
\[
 g(x+Z)-g(x)=3F([Z])F([x])^2+3F([Z])^2F([x])+F([Z])^3.
\]
On the boundaries of both even regular bases the constant and linear endpoint tests vanish in each direction: opposite oriented sides cancel their displacements. The remaining quadratic term is independent of the placement of the base center, including its vertical coordinate. If \(\Delta_d(F)\) denotes the difference between the two planar quadratic endpoint sums computed on horizontal radius vectors mapped into \(W\), the endpoint flag therefore proves \(F([Z])\Delta_d(F)=0\).

Since \([Z]\ne0\), choose a form \(F_0\) nonzero there. For any \(F\) substitute \(F+tF_0\) for every rational \(t\). Except for at most one \(t\), the resulting quadratic polynomial \(\Delta_d(F+tF_0)\) is zero; thus it vanishes identically, in particular at \(t=0\). Polarization now gives equality of the endpoint tests for every product of two forms on \(W\).

Apply the very same planar endpoint reasoning to the horizontal vectors in **this full quotient**, not the projected one. The conclusion is \(D_6\subseteq V\) and that a horizontal square side outside \(D_6\) also lies in \(V\). These three rationally independent horizontal vectors exhaust \(\dim V\le3\), so \(V\subset E\). All moves have the same vertical component. Because the prisms have equal height and are filled by the moved pieces, this common component is exactly the difference in bottom heights. Once removed, horizontal slicing at almost every height gives a polygonal dissection; the planar lower bound forces all four moves at each such slice.

The distinction between projected and full displacement spans is essential. The projected bound alone allows a graph of a nonzero vertical linear map on the rational span. The cubic flag, differentiated by the common height, rules out that map. Compare the earlier [vertical-facet reduction](https://github.com/eliottcassidy2000/math/blob/3d64d054eed199b5c5780ca3603571c8c4a2fb91/research/shannon-mondrian-four-translations-prism-and-platonic-flag-obstruction.md) and the [cubic solid flag](https://github.com/eliottcassidy2000/math/blob/51f91a91ba71815b41add98fa34d6a6604e183b7/research/four-translations-cubic-solid-flag-petersen-fermat-boundary.md).
