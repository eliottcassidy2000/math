# Overlapping two-radius charts give an exact signed cut

In the [disjoint symmetric two-radius model](./project-zeros-symmetric-circle-transport-exact-partition-gluing.md), the remaining radius choices always prefer opposite bits. Allowing overlap changes the signs in an exact geometric way. Keep mass four on ±a_i,±b_i in [−R,R], and write I_i=[a_i,b_i], length w_i. Let P be the sum of independently minimal pair costs. Define

    Δ_ij=4(w_i w_j−2R |I_i ∩ I_j|).

Then the minimum common cost, even with fractional coupling, is P plus the minimum over binary choices at all charts of the total weight |Δ_ij| on frustrated pairs. A pair prefers opposite bits if Δ_ij>0, equal bits if Δ_ij<0, and is indifferent at zero. This reduces the optimization to weighted signed cuts, including mixed attractive and repulsive edges rather than only the partition problem.

Synchronize all signs independently of the radii as in the disjoint model: f(a+b)−f(|a−b|)=4 min(a,b)(R−max(a,b))≥0 for f(d)=d(2R−d). This loses nothing because the common sign preserves the symmetric marginals. It remains to couple the lower/upper radius bits. For two intervals the linear absolute-distance cost on the parallel pairing minus the crossed pairing is −2|I_i ∩ I_j| before multiplying by 2R. This follows by integrating the difference of threshold indicators across their common interval, or by splitting at the four endpoints. The squared-distance difference is −2w_iw_j by expansion. Replacing d by f(d) and accounting for the mass-four pair (each of the two pairs has mass 2) gives Δ_ij exactly.

Any joint bit law pays the expected frustrated weight plus P. A minimum deterministic sign assignment, mixed equally with its global complement, already gives the unbiased bit marginals and attains that energy. The independent common sign finishes the coupling with four equally weighted rows.

The pair penalty has a Gram form: Δ_ij=−8R ∫(1_(I_i)−w_i/(2R))(1_(I_j)−w_j/(2R)) on the full interval [−R,R]. Thus one can equivalently choose signs to minimize the squared norm of the signed sum of these centered interval indicators. The full Gram information is the geometry that the sign pattern alone discards.

For a mixed example with R=6 take I_1=[1,4], I_2=[2,5], I_3=[9/2,6]. The pair differences Δ_12,Δ_13,Δ_23 are −60,18,−6. The two equal preferences and one opposite preference are incompatible, so the minimum excess is exactly 6, attained by frustrating the weakest edge. This remains a free-coupling calculation; it does not replace any prescribed transport in the original Lean comparison.
