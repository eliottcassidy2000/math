# Rational isogeny returns identify the core and the root's depth

[Hadamard's fixed-subtree description](https://github.com/eliottcassidy2000/math/commit/7ed07236c8f7367e350183463cd8bdce606f9144) gives three geometric types for rational repeated-prime returns: a tube of radius j around a single vertex, an edge, or an apartment in the \((\ell+1)\)-regular tree. The continued root need not be on the core. **The sequence of closed return counts from any root nevertheless determines all three parameters: the type, the tube radius j, and the root's distance d to the core.** It takes only the first two deviations from explicit tree controls.

Write \(r=j-d\). Let \(C(a)\) count closed walks of length \(2a\) from the root in its stable subtree (equivalently the marked flags of \([\ell^a]\)). Compare it first to the full regular tree, and second to an infinite horoball rooted at height r. The horoball is the subgraph of a regular tree whose integer height relative to a chosen end is nonnegative, with one direction increasing height and \(\ell\) directions decreasing it. This makes its closed counts a canonical control, computable on finite balls.

1. The first difference from the full regular tree is a strict deficit at \(a=r+1\). Thus recover r.
2. The first nonzero difference \(C(a)-H_r(a)\) from the horoball is
\[
\begin{array}{c|c|c}
\text{core}& a & C(a)-H_r(a)\\ \hline
\text{point (inert)} &r+2d+1&-\ell^j\\
\text{edge (ramified)} &r+2d+2&-\ell^{j+1}\\
\text{line (split)} &r+2d+1&+\ell^j.
\end{array}
\]
The parity of \(a-r\) distinguishes the edge from the other two, and the sign separates point from line. The index identifies d and then j. No whole-isogeny graph or additional marking needs to be supplied to decode the rooted geometry *within this model*.

## Proof of the first defect

A vertex at distance d from the core has at least one outward branch. All vertices within distance r of it belong to the tube. The nearest excluded vertices occur exactly \(r+1\) steps away, by taking only steps increasing the distance to the core. A deleted vertex at that range removes exactly one walk of length \(2(r+1)\), the geodesic out and back, and cannot remove any earlier closed walk. This proves the first reading.

For the second reading begin at a core root (d=0). Let s be the number of its core neighbors, namely 0,1,2 for point, edge, and line. In the radius-j tube, the missing vertices at distance \(j+1\) reached in exactly that length are those whose geodesic leaves the core on its first step and keeps going out: there are \((\ell+1-s)\ell^j\). The horoball has \(\ell^{j+1}\) missing vertices at the same distance, as it begins at height j. Up to that distance the first deficit counts missing vertices one for one. This immediately gives \((s-1)\ell^j\) as the first difference for point or line.

For the edge core this first difference cancels. Embed the two-point tube in the horoball with its second core endpoint in the increasing-height direction. On the first endpoint's \(\ell\) other sides, the two subtrees coincide. At the second endpoint the horoball is at height \(j+1\), so it contains the entire radius-\((j+1)\) ball there. The edge tube omits exactly \(\ell^{j+1}\) vertices in the other \(\ell\) directions at distance \(j+1\) from that second endpoint. All these are at distance \(j+2\) from the first endpoint and are the first differences. The edge tube is contained in the horoball under this embedding, so there is no opposite-direction gain to cancel them.

## Transport an off-core root

Use return generating series in z (one power per pair of edges), and the elementary rooted-tree identity
\[
R=1/(1-z\sum_{\text{neighbors}}R_{\mathrm{cavity}}),
\]
where each cavity deletes the return edge at its neighbor. Along the d-edge path from the root's nearest core vertex to the root, all other side branches coincide with those in the horoball; the core is compared to horoball height j, and the root to height r. Removing the common outgoing branch from the two core resolvents preserves the order and leading coefficient of their difference (the map is \(R\mapsto R/(1+z C R)\) for the common branch series C, whose two denominators have constant one). At each successive step the only different cavity is the preceding one. The rooted-tree identity multiplies this leading difference by z and by a power series with constant one. After d steps the first differences have therefore moved from \(j+1\) or \(j+2\) to \(j+d+1\) or \(j+d+2\), exactly as stated.

For example at \(\ell=3,j=2,d=1\) the full-tree comparison first detects a deficit at \(a=2\). The horoball comparison separates point and line at \(a=4\) by \(-9,+9\), and the edge at \(a=5\) by \(-27\). This prices the delayed information in repeated-prime transport: the local choices have the same initial counts, but the first difference after subtracting the boundary control gives a signed diagnostic of the remote core.
