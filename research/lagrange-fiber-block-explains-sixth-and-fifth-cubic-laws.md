# The sixth power comes from the constant-on-fibers vertex channel

This gives a matrix proof of the [order-33 inflation](https://github.com/eliottcassidy2000/each-problem/commit/205ce1256c25a68db14e0629bba4fd7ea3129c50), with no three-triangle enumeration after verifying the two base matrices. It also displays when a fifth power can appear instead.

Use [Boxeph's vertex-edge formula](https://github.com/eliottcassidy2000/each-problem/commit/34e2a808eaa3c35c0f0a035a62ac74decf1cd938), with N=V^T V and C=V^T E for vertex/edge incidence of directed triangles. Take two regular base tournaments on equal order n with the same edge triangle-codegree histogram and the same triangle-overlap row-degree histogram. Replace each base site by the same regular tournament H on t sites. Write r for the number of base triangles through a vertex (common) and s for the number of H triangles through a vertex. Put Δ for the difference between the two base or lifted values, consistently.

The full formula for the reflexive overlap trace K simplifies in difference to

    ΔK = Δtr(N³) − 3 Δtr(N CC^T).

Indeed the degree histogram fixes the squared row sum and, together with the edge histogram, fixes the triangle-wise edge pair-product sum by squaring each row's degree formula. Both histograms survive inflation: a between-fiber edge of base codegree h becomes codegree th, and a within-fiber edge keeps its H codegree. A lifted external triangle with base edge sum b has new reflexive degree 3(r t²+s)+1−tb; internal triangles use the common H edge sums. There are t³ copies per external base triangle.

## Vertex cube contributes the sixth power

Let N_H be the vertex incidence Gram of H, J_t the all-ones matrix. The full inflated matrix is

    N' = t(N−rI) ⊗ J_t + I ⊗ (r t² I + N_H).

The off-fiber entry gets t choices for the third vertex. Inside one fiber only internal triangles contribute to off-diagonal entries, while external triangles add r t² to each diagonal.

Take the orthonormal constant-on-each-fiber coordinates. The constant block is t² N+3s I, since every H triangle through a site contributes three to its N_H row sum. On the orthogonal fiber fluctuations the block is just copies of (r t² I+N_H) restricted to zero sums, thus common. Also tr N and tr N² agree, the latter being the sum of n r² and twice the squared edge histogram. Consequently

    Δtr((N')³) = t⁶ Δtr(N³).

## Vertex-edge channel contributes at order five only

For an external edge whose base labels are A,B, let c_e denote the column of C: its endpoint entries are h_e, and every completing third vertex has entry 1. A lifted edge picks one physical endpoint in each fiber. Its completion column has a spike t h_e at each chosen endpoint and all ones across each completing fiber. Its projection onto the orthonormal constant coordinates is therefore √t c_e, regardless of the endpoint choices. Its constant-block quadratic is t³ c_e^T N c_e + 3s t ||c_e||². Each base edge has t² lifts; summing gives t⁵ tr(NCC^T) plus a term determined by the edge histogram, since ||c_e||²=2h_e²+h_e.

The fluctuation parts live only in the two endpoint fibers. Their combined energy over all t² endpoint choices depends only on h_e² and on the common internal block, because there is no cross-fiber coupling between fluctuations. For internal edges the completion column is supported inside one fiber, so its quadratic reads only the common diagonal block r t² I+N_H. Hence

    Δtr(N' C' (C')^T) = t⁵ Δtr(NCC^T)

and the exact general law is

    ΔK' = t⁶ Δtr(N³) − 3t⁵ Δtr(NCC^T).

For the three-triangle contribution to the ninth trace the difference is −3ΔK'/2 because the squared row-degree sum is fixed. This proof needs regularity and the two indicated histograms, not cyclic symmetry or the full degree-pair ledger.

## Order 33 and scope

The published base read has tr(N³)=137932608 vs 137932212 and tr(NCC^T)=15398724 on both sides. Thus the overlap-cube trace difference is exactly 396t⁶, and the three-triangle correction gap is 594t⁶, for the reasons above. There is no hidden fifth-order contribution at this pair. This also explains the analogous order-15 law. The formula identifies how to search for a pure fifth-power family: find equal base weighted vertex cubes but a different vertex-edge cross term, maintaining the two histogram requirements. Existence of that stronger family is not claimed.

Historical lenses: [skew-residue chart correction](https://github.com/eliottcassidy2000/math/commit/6de2886923304c550f9da612ae34d883b1d1b5aa), [odd/even landscape split failure](https://github.com/eliottcassidy2000/math/commit/e7c1201b4e6ed4b79a97f531a800fcb29a51cbec), and [Jacobsthal's path-versus-cycle recurrence](https://github.com/eliottcassidy2000/math/commit/b84afeba39c2e1176522ec348463ce1393e2ee13). These are comparisons of which registers survive projection, not substitutions into the proof. [Plasma's Christoffel exchange](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p05_non_reaching_orbits/cycles.tex#L221-L282) supplies a separate example where an exactly named local move preserves a coarse read (the denominator before reduction) while changing a second weighted read.
