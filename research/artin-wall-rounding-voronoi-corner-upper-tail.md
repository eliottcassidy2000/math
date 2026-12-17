# Two exact upper-tail coefficients for mandatory-wall rounding

Use the [projected-cube sampler](https://github.com/eliottcassidy2000/math/blob/be6722058afff3a82a03a22e99c39b876a653e70/research/artin-wall-voronoi-cube-full-law-mean-and-worst-penalty.md). Let the m≥2 positive masses be L_i, with L=ΣL_i and d=m−1. Sample a top cube face i with probability L_i/L. The surcharge is Q(z)=Σ z_j²/L_j−(Σz_j)²/L. Write W for its maximum. Consider each sign vector ε with S=Σε_j of smallest possible absolute value (0 for even m, 1 for odd m) and each i with ε_i=+1. In that face at z=ε/2 put
```
α_j = 1/L_j−S ε_j/L  (j≠i),
w_(ε,i) = (L_i/L) / (d! ∏_(j≠i) α_j),
A_(ε,i) = [ 2 Σ_(j≠i) 1/(L_j α_j²)
               − ((Σ_(j≠i) ε_j/α_j)²+Σ_(j≠i)1/α_j²)/L ]/(d+1).
```
Then
```
Pr(Q≥W−s) = s^d Σ w_(ε,i) + s^(d+1) Σ w_(ε,i) A_(ε,i) + O(s^(d+2)).
```
In particular in even dimension of the cube (even m) the leading coefficient simplifies to
```
 binom(m,m/2)·(m/2)·(∏ L_j)/(L (m−1)!).
```
It depends on the masses only through the product and total. All formulas describe the ambient Voronoi law; an actual bin-count orbit needs the equidistribution assumption of the original mandatory-wall result.

## Proof

The sampler's quadratic is strictly convex on each fixed top face (its only ambient kernel is the line spanned by the positive masses). Hence its maximizers are precisely the balanced-sign corners on that face. Away from small disjoint neighborhoods of these corners there is a positive gap to W by compactness.

Near an eligible corner put z_j=ε_j(1/2−t_j) with t_j≥0 and t_i=0. Exactly,
```
W−Q = Σα_j t_j − [Σ t_j²/L_j−(Σε_j t_j)²/L].
```
All α_j>0 because L_j<L and |S|≤1. Rescale u_j=α_j t_j, write r=Σu_j and θ=u/r. Then W−Q=r−r² q(θ), with q the displayed bracket after replacing t_j by θ_j/α_j. Along corner rays the small boundary is r=s+q(θ)s²+O(s³), uniformly since q is bounded. The leading corner volume comes from the positive simplex of radius s and its Jacobian ∏α_j⁻¹. Its next relative coefficient is d·E q(θ) for uniform θ on the (d−1)-simplex. The moments E θ_j²=2/[d(d+1)] and E θ_jθ_k=1/[d(d+1)] yield A_(ε,i). Multiply by the sampler's face probability, and sum. For even m, α_j=1/L_j, so each eligible pair of corner and face contributes the same leading volume, and each balanced corner has m/2 positive faces.

For m=2 this gives tail 2s/K+2s²/K²+O(s³), with K=1/L_1+1/L_2, matching 1−sqrt(1−4s/K) exactly to second order.

Three archive transfers: [weighted cube coatom cliques](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/weighted-cube-subregular-coatom-cliques.md) insist on retaining the joint corner cost, not adding single changes; [signed-star corner tomography](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/three-flag-corners-signed-star-tomography.md) motivates counting each marked corner in its actual face chart; [Pascal address derivatives](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-address-derivative-and-sharp-corner-reads.md) distinguish support corners from a projection's original source corners. There is no claim of changing the uniform-bin arithmetic.
