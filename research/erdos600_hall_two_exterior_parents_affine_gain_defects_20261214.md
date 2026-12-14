# Hall rows with two exterior parents: an additive gain-defect decoder

This extends the [one-exterior-parent rank certificate](https://github.com/eliottcassidy2000/math/blob/8805968346c0ff135c0a6e4f64ec6c7a2184ef88/research/erdos600_hall_high_valence_one_exterior_parent_decoder_erdos_20261214.md). Allow a fixed h named hubs and arbitrarily many hub incidences per row, and allow **two exterior parents** per row. Assume the signed magnitude coefficients on those two exterior parents have a common nonzero rational gauge (ignore the hub coefficients for this check). After this gauge the two-exterior rows have the form
```
w_e |y_u−y_v−ℓ_e(H)|,   w_e>0,
```
where H is the vector of named hub values and ℓ_e is a rational linear form in H. The other rows can have zero or one exterior parent. Let k be the number of translation-defective rows: deleting them from the *gain equations only* permits ℓ_e=ψ_u−ψ_v for a rational linear-form potential ψ. Deletion is never applied to the physical objective.

**Result.** There is an exact decoder in (2^h(B+1)^{max(h-1,0)}operatorname{poly}(	ext{input size},3^k)), where B is the number of distinct nonzero terminal constraint hyperplanes defined below. The free alphabet has at most (O(n+m+1) 3^k) values. This is FPT in h,k,B and polynomial for fixed h,k with no bound on hub arity, ordinary vertex count, or number of crossings. Even k=0 permits arbitrarily many crossing rows involving two exterior parents. Neither the magnitude hypothesis nor the additive defect budget is implicit in arbitrary higher-valence rows.

## 1. Gauge twice, but retain zero-address marks

Write y_v=z_v+ψ_v(H). Every two-exterior cost is now w_e |z_u−z_v−δ_e(H)|, with δ_e=0 on all unmarked rows. The source mass remains a sum of positive weighted absolute values, with free terms |z_v+ψ_v(H)| and hub terms |H_i|. Build an anchor list of linear forms in H from:
- every named exterior zero coordinate, z_v=−ψ_v(H);
- every one-exterior row's zero, which reads z_v as a single linear form in H.

Adjoin 0 if convenient. There are at most n+m+1 forms before deduplication. A zero physical coordinate after translation generally does **not** have z_v=0, so retaining every displaced zero mark is essential. Let ℒ be this anchor list plus all sums of the k residual forms with coefficients in {−1,0,1}; thus |ℒ|≤(n+m+1)3^k. The terminal constraint pool consists of the nonzero forms
```
terminal-only row forms,   L−L′−δ   (L,L′∈ℒ, δ∈{0}∪{δ_e: e marked}).
```
Count distinct hyperplanes (identify nonzero rational multiples); this is B, at most m+(k+1)|ℒ|². Zero coefficients after restricting to a live hub subset can be discarded.

## 2. Every optimal active chart supplies enough terminal equations

Apply the [active-minor certificate](https://github.com/eliottcassidy2000/math/blob/f14076d184e6ffa0c631aa4c773aacae4a7ff978/research/erdos600_hall_sparse_exit_unequal_weights_tree_and_minor_certificates_20261214.md) in the original coordinates, including the equations x_v=0 at all coordinates off its chosen support. The complete system of active homogeneous equations then has nullity one. The two rational gauges are invertible linear coordinate changes including H, so nullity remains one.

If some hub is live, consider the graph of all tight two-exterior difference rows on **all** exterior sites (zero sites retain the anchor equation). Each of its components must have an active anchor. Otherwise a uniform additive translation on that component, keeping H fixed, would lie in the active nullspace independently of the known nonzero hub vector. Choose one anchor per component and propagate along a spanning tree of its active rows. Propagation uses zero shifts except at k named rows; a simple tree path uses each marked row at most once. Every exterior value is therefore L(H) for an L∈ℒ. Substitute these expressions into the remaining active equations. Every tight two-exterior edge reads L−L′−δ=0, and a second active anchor is the δ=0 case. Active terminal-only rows contribute their own forms; zero hub coordinates are handled by the chosen live subset. The reduced system still has nullity one, since lifting its solutions back through the component formulas is unique. Thus |S|−1 independent pool hyperplanes determine the optimum up to scale on its live hub set S. Normalize its first value to +1.

Enumerate each nonempty S and each choice of |S|−1 terminal hyperplanes, retaining only uniquely solved anchored systems. Spurious choices are safe: they merely provide values at which the original objective is evaluated. If all hubs are zero, all linear shifts vanish, and taking absolute values in the gauged exterior does not increase difference costs while preserving unary costs and the weighted mass. One ordinary nonnegative LP gives that branch.

## 3. Two exterior sites are still a cut problem after pinning hubs

For each admissible trial H use the ordered labels {L(H): L∈ℒ}. A two-exterior term w|s−t−δ_e(H)| is Monge on the common real order, irrespective of the sign or size of the offset: the derivative of the convex function |·| is increasing, so the increment between increasing row labels is nonincreasing in the column label. All one-exterior rows and source terms become unary and all hub-only terms constant. The threshold-chain min-cut therefore minimizes E−λM exactly for every rational trial λ; every physical exit term is present, including the k shifted ones. A pinned +1 hub guarantees nonzero mass. Determinant bounds for the |S|-dimensional systems and finite rational sums give polynomial separation bits, so exact rational bisection returns the winning input. One of the accepted trials contains the active-minor optimum, which proves completeness.

The signed magnitude gauge and a candidate translation gauge are found by two forest transports, first for ratios and then for linear forms. If desired, the translation defect set of size k can instead be found by [the protected-row group feedback reduction](https://github.com/eliottcassidy2000/math/blob/aedc33eddf80307ba580798373ce41879d467d18/research/erdos600_hall_quotient_tree_small_alphabets_and_joint_faults_20261214.md), now over additive rational h-vectors. Multiply by a common denominator and reduce every coordinate modulo an integer exceeding twice the sum of the edge-vector ℓ¹ norms; this preserves every simple cycle test without factoring. The construction does not drop the corresponding costs.

## Small witness: a real two-exterior interaction

With hubs H=(H₁,H₂), use the rows y₁−y₂−H₁, y₂−y₃−H₂, and y₃−y₁+H₁. The first two admit ψ₁=0, ψ₂=−H₁, ψ₃=−H₁−H₂. The third then has residual shift H₂, so in the z-chart it is |z₃−z₁−H₂|. The original y₂=0 and y₃=0 anchors are z₂=H₁ and z₃=H₁+H₂, rather than zero. The third row is an actual two-exterior hinge and must still be charged. This example illustrates both sides of the construction: affine transport preserves the ordered cut, but forgetting the displaced zero marks would not preserve the active chart.

This is a compact finite Hall decoder. No implication for the unrestricted Erdős #600 gap or arbitrary rows with three or more exterior parents is asserted.
