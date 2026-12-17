# Optimal normal widths for marked rectangle pegs of fixed aspect

[The square strip theorem](https://github.com/eliottcassidy2000/math/blob/8beb74603e15b50a1145bd296802573966605d20/research/square-peg-optimal-strip-crossing-certificate.md) extends to every fixed aspect. For a counterclockwise model rectangle of side lengths a,b>0, four marked transverse strips of longitudinal half-length h guarantee a directly similar rectangle for all four continuous crossing arcs of common normal half-width ε exactly up to the optimal threshold

    ε/h = sqrt(a²+b²)/(a+b).

Here the optimum is over choices of strip directions. It is a marked local certificate: choose h small enough to keep the strips at consecutive corners disjoint, for example 2sqrt(h²+ε²)<min(a,b), to exclude collapse. It does not assert that an arbitrary Jordan curve supplies those four crossings. At aspect 3:4 the threshold is exactly 5/7.

## Lower bound on the necessary response

Use z=(0,a,a+ib,ib), unit tangents exp(iθ_j), and write deviations as exp(iθ_j)(t_j+i n_j). The homogeneous displacements preserving direct similarity have the form A+Bz_j. In a transverse chart the equations on t,n are t+D n=0. Each real row can be written Re Σ c_k deviation_k=0 with c_k exp(iθ_k)=δ_jk−iD_jk. Its conditions are Σ c_k=Σ z_k c_k=0. In row zero divide by the nonzero c_0 and write w=c_2/c_0=x+iy, d=sqrt(a²+b²). The absolute response on other slots, divided by |c_0|, is

    |w| + (|ib−aw| + |−a+ibw|)/d
    ≥ |w| + (a+b+(b−a)y)/d
    ≥ (a+b)/d + (1−|b−a|/d)|w|.

The first inequality uses supporting real linear functionals in the directions of ib and −a respectively. Thus the response of row zero is at least (a+b)/d; the same applies at all corners by cyclic relabeling and interchanging a,b. At equality the opposite coefficient is zero and |c_j|=1, hence the self-normal response is also zero. This is stronger than replacing both neighboring coefficients by their larger absolute upper bound.

## Attainment and sharpness

Set c_j=exp(−iθ_j) and c_opposite=0. For adjacent k and other adjacent ℓ the forced ratio r_jk=c_k/c_j is (z_ℓ−z_j)/(z_k−z_ℓ). Choose θ_(j+1)−θ_j=π/2−arg r_(j,j+1) modulo π, so every forward coefficient times its unit tangent is purely imaginary. The forward ratios alternate ib/(a−ib) and −a/(a+ib), whose fourfold product is negative real. For each neighboring pair the forward and backward ratios have positive real product, respectively b²/d² or a²/d², so the reverse coefficients also have zero real tangent component. The resulting four real rows vanish on the similarity kernel and evaluate as the identity on the four tangent columns, proving transversality. Their normal response has no self or opposite terms, and every row has absolute sum (a+b)/d.

The boundary condition |(Dn)_j|≤h for all rows now follows when ε≤h d/(a+b). The cube face argument is the same as in the linked square proof: strict inequalities give the signs on the endpoint faces, and equality follows by scaling the normals by factors tending to one and taking a convergent parameter subsequence. Conversely, if ε exceeds h divided by the maximum absolute row sum, choose constant normals with signs aligning along a worst row. The resulting four straight segments satisfy the crossing assumptions but no matched similarity solution can stay in that row's allowed longitudinal interval. This proves the optimum in the specified model, not a counterexample to an unmarked peg problem.

## Check

The phase construction above was independently evaluated over all 1,296 integer aspects 1≤a,b≤36. All 10,368 forward/reverse tangent pairings had real part below 7e−16 in absolute value; all 5,184 row norms agreed with (a+b)/d to 1e−12. The inequalities and phase-product proof do not rely on this floating-point regression.
