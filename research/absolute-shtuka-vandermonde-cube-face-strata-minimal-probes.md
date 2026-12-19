# Active-direction strata of the cube facet and an exact read budget

[Shannon’s facet-law dimension](./absolute-shtuka-vandermonde-cube-facet-hidden-line-law-dimension.md) describes the top cube facet with all direction totals positive. If only r of m direction totals are positive, the hidden affine dimension is exactly
```
D = k^(m−r)[r k^(r−1) − k^r + (k−1)^r] − r + 1.
```
In particular **two active directions can still conceal k^(m−2)−1 dimensions**, even though the entire two-register cube has no ambiguity. The passive coordinates supply the unseen context. There is an explicit minimum-size family of linear reads for every stratum.

## Zero totals remove an entire line family

Let A be the r active directions and w_i(x_{−i}) their nonnegative line probability functions. They obey Σ_(i∈A) w_i(x_{−i})=k/k^m at every x, and the specified total of each direction fixes its constant tensor component. An inactive direction has all line weights zero. The uniform-within-direction law has every active weight strictly positive, so positivity is not a further affine constraint on hidden perturbations after direction totals are fixed.

Split functions on a coordinate into constants and mean-zero factors. For a nonempty interaction support S⊂[m], each direction in A∖S has one copy of the (k−1)^|S|-dimensional tensor space. Their sum is constrained to zero by the vertex marginal equation. The hidden dimension in that block is therefore
```
max(|A∖S|−1,0)·(k−1)^|S|.
```
Summing gives the displayed D. Equivalently the zero-mean direction spaces have total dimension r(k^(m−1)−1), and the vertex constraint cuts the sum of all nonconstant interactions **not** containing all of A, of dimension k^m−k^(m−r)(k−1)^r−1. This yields the closed formula and makes the r=m result a special case.

## A minimal linear probe bank and the two-direction polytope

Fix a basis of mean-zero contrasts in each coordinate. For each nonempty S with at least two active directions outside S, omit one distinguished direction in A∖S. Read every S-tensor coefficient of each of the other directions in A∖S. A coefficient is a weighted line-mass average with a product of the named coordinate contrasts. Reconstruct the omitted coefficient by the sum-zero relation. Singleton blocks need no probes; the constant blocks were already given by the prime reports. Thus precisely D scalar reads suffice. Fewer linear reads cannot distinguish a neighborhood of the uniform-within-direction positive law, by the dimension and nontrivial-kernel argument. This is a minimum **linear summary** budget, not an assertion about how many raw line samples it takes under noise.

For r=2 write the active directions as i,j and all other coordinates as z. The vertex equation at each fixed z forces w_i(x_j,z) and w_j(x_i,z) to be separately independent of x_j and x_i. Hence
```
w_i(z)= (k/k^m) θ_z,     w_j(z)= (k/k^m)(1−θ_z),    0≤θ_z≤1.
```
The direction total is the average of θ over the k^(m−2) contexts. The hidden polytope is exactly that cube cut by a single sum constraint. At a vertex, at most one context is fractional: any two fractional coordinates could be perturbed in opposite directions. Thus line orientation can be fixed differently in different passive contexts while reports and vertex means stay identical.

This is a boundary-stratum refinement of the [top Vandermonde cube facet](./absolute-shtuka-vandermonde-cube-facet-sharp-nonline-layer-gap.md). The [full Gaussian parity example](./absolute-shtuka-gaussian-full-lower-marginals-parity-height-gap.md) hides one highest-order interaction after projections, while here the missing tensor blocks are exactly those with at least two transverse directions. The [support activation entropy coefficient](./absolute-shtuka-source-entropy-boundary-activation-coefficient.md) concerns opening zero rows in a different optimization; dropping direction totals here instead changes the affine nullspace. Neither interpretation implies the arithmetic height axiom.
