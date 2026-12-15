# Exact simultaneous X/Y cost of the monic first higher Roth output

This extends [Ramanujan's one-axis budget](https://github.com/eliottcassidy2000/math/blob/240fb6f46bbbe27cac77e0cd0438ce48690768fd/research/ramanujan_roth_monic_first_output_exact_axis_order_budget_20261215.md). Maintain both donors in the same presentation. The original [Roth graph relation](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M05058.lean#L24-L35) supplies the graph input, but this is an exact sector computation, not the terminal recursion.

Over F_p, p>d≥2, take z=x^d+y^d and w=d x^m u+d y^m v+C(x,y), where m=p(d−1), and C is the homogeneous degree-pd binomial Witt carry. Use the raw weights (1,1,c,p,p,pc) on (x,y,z,u,v,w), with 0≤c<d. Require literal coefficient 1 on the monomial w and graph image in (x^A y^B), allowing zero, for A,B≥1. Define
```
s_x = ceil(A/d),                    s_y = ceil(B/d)
H_u = floor((m−A)/d),               H_v = floor((m−B)/d)
K = max(0, min(H_u−s_y+1, H_v−s_x+1)).
```
The exact minimum raw weight is **pd−(d−c)K**. Arbitrary nonlinear terms do not improve the bound. If K>0, the construction has nonzero graph image and its raw price is strictly *more* than the direct boundary weight A+B, even at c=0. If K=0, the literal graph relation gives the optimum, possibly with zero image.

## Both donor coefficients enforce a common lower cutoff

As in the single-axis argument, first project to the true homogeneous degree pd, then to the coefficient of u. All other tail monomials drop out and the graph image in this degree still has both divisibilities. In the y-exponent class 0 mod d, use t=y^d/x^d as a **coefficient index**, not an inverse in the original graph. The final u coefficient divided by d x^m is some R(t) supported on t^s_y,…,t^H_u, where the low cutoff is forced by y^B and the high cutoff by x^A. A cap W below pd requires the correcting monomials to carry at least k=ceil((pd−W)/(d−c)) copies of z. Their images are multiples of (1+t)^k. Therefore
```
R(t) ≡ 1 mod (1+t)^k.
```
This congruence has a solution supported on that interval exactly when k≤H_u−s_y+1 for positive k. Write R=t^s_y Q and set q=1+t. Truncate t^(−s_y) at q=0 through degree k−1. The required coefficient at the first forbidden degree j=H_u−s_y+1, if applicable, has absolute binomial binom(H_u,j), nonzero since 0≤j≤H_u<p. If the support interval is empty and k>0, even the constant term fails. Interchanging the two marked axes gives the bound k≤H_v−s_x+1 in the v coefficient. A degree projection thus rules out gains from every nonlinear tail correction.

## One cap attains both bounds

If K>0, take the two truncations just described with k=K and recover polynomial corrections by dividing (R−1) by (1+t)^K in the u lane and its symmetric counterpart in the v lane. These are head polynomials in the actual monomial carrier: the degree bound on the quotient is at most floor(m/d)−K so every term lifts to one containing z^K. For the scalar carry, express C=x^(pd) C₀(t) with deg C₀≤p. Choose its final coefficient S(t)=t^s_y Q₀(t) supported on s_y≤deg≤p−s_x, and match C₀ modulo (1+t)^K by the same truncated inverse. This is possible since K≤min(H_u−s_y+1,H_v−s_x+1)≤p−s_x−s_y+1. Hence the scalar correction also lifts at the same cap. The original output monomial w costs pc≤pd−(d−c)K. The u output is nonzero since R≡1 mod (1+t)^K. For K=0 use the unmodified graph relation, of weight pd.

For the comparison with the naked boundary, K≤(m−A−B)/d+1 whenever positive; therefore
```
pd−(d−c)K ≥ pd−dK ≥ A+B+p−d > A+B.
```
For the cubic p=5,c=2, symmetric axis orders A=B=1,3,4,6 have respective exact weights 12,13,14,15. This differs from the one-axis list and rules out treating the two separate minima as a joint budget. This does not rule out a nonconstant coefficient on w, or a different higher-output sector.

For context, [named axis filtration](https://github.com/eliottcassidy2000/abstract-structures/commit/88f6144a29d92174b3dd6bffaa215fea7d9e394d) and [weighted staircase](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/weighted-elimination-marked-staircase.md) keep the actual two boundaries. The [graph lift with a nonconstant branch product](https://github.com/eliottcassidy2000/math/commit/ba03dedcc831cbde7809dbded8535d49dadeabc6) and [cheap donor-linear lane](https://github.com/eliottcassidy2000/math/commit/20ce449d0584d2cb4510f373303ece2f54abdeb9) are genuinely different sectors. The [absolute-shtuka docket](https://github.com/eliottcassidy2000/each-problem/blob/main/absolute-shtuka/README.md) remains open.
