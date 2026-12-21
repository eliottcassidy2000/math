# Nine-shore complementary bank has no hidden -8 mode

Conditional on a Moore graph of degree 57. This is structural, not an average spectral bound.

Root the graph; its 57 leaf shores each have 56 vertices. Each pair of shores has a perfect matching, no leaf edges within a shore. The leaf graph has no triangles or quadrilaterals. On vectors with zero sum in each shore its eigenvalues are 7 and -8.

For any subset of k≤8 shores, the induced leaf graph has degree k-1≤7, so no branch-zero vector supported there can have eigenvalue -8. The borderline k=9 case has degree 8; its -8 eigenspace is spanned by signed bipartite components. I show that in fact **no nine-shore induced graph has a bipartite component**.

Suppose one exists. Since each intershore matching maps a component bijectively to itself between the shores, every shore contributes equal size to the component. A bipartite coloring alternates along every such matching, hence for each pair of different shores the number of plus vertices in one equals the number of minus vertices in the other. Using a third shore, both sides have the same size s in every shore, with 1≤s≤28. Thus the component has 18s vertices.

Let X be the plus side, size 9s. Two plus vertices from the same shore have their center as their unique common neighbor, so cannot have a common leaf neighbor. Two from different shores have exactly one common neighbor, which must be a leaf. Among the 36s² pairs in distinct shores, precisely 9s*binom(8,2)=252s have a common neighbor inside the component, because every minus vertex has eight plus neighbors and no two pairs can be repeated. No other vertex within these nine shores touches the component. Consequently there are exactly
36s²−252s
pairs counted by outside common leaf neighbors.

Each of the 48 outside shores receives exactly 9s edges from X (one matching edge from each plus vertex). Write d_v for the plus-neighbor count of its 56 vertices. By Cauchy-Schwarz,
sum binom(d_v,2) ≥ ((9s)²/56−9s)/2.
Summing over 48 outside shores gives
36s²−252s ≥ 24(81s²/56−9s)
or equivalently (9/7)s²−36s≥0, i.e. s≥28. Since s≤28, equality is forced. But equality in Cauchy-Schwarz requires d_v=9*28/56=9/2 for each leaf, impossible.

Therefore every nine-shore graph has minimum eigenvalue strictly greater than -8 (on the entire induced graph, not merely the contrast space). Every nine-shore complement has zero hidden -8 modes.

In particular the complement dimension formula in [the seventh-moment construction](./shannon-moore-seventh-moment-1754-ties.md) gives exactly 1672−55*9=1177 pins on the other 48 shores; the raw tree budget is 3249−48*56+1177=1738. This is **not** a 1738-tie construction: the available outside leaves are just 504, so the joint one-child matching cannot be used. It is a precise target for the multi-pin path cover repair.

A geometric intermediate observation: the smallest hypothetical bipartite component, with 7 vertices of each color per shore, completes canonically to a projective plane of order eight by adjoining nine infinity points and one new center, treating minus vertices as lines missing their own shore, and adding the nine group lines plus the infinity line. That order-eight plane is not itself forbidden; the surrounding 48 Moore shores rule it out by the stronger second-moment argument above.
