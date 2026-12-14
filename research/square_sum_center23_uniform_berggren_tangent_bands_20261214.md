# A uniform square-sum band count over the Berggren tangents

Fix center 23. For an oriented primitive positive Pythagorean tangent v=(a,b,h), define the layer of a physical conflict (x,y,z) by L=hz−ax−by. Put A=max(a,b). The count of ordered conflicts with 5≤x,y≤M, x≠y, z>0 and 1≤L≤Y is
```
2 κ sqrt(2MY/A) + O(sqrt(M/A) log²(2Y) + Y),
κ = 2 L(1,χ_184)/(3 ζ(2)).
```
The error constant is **uniform in the tangent**, not dependent on h. This extends the [3:4 growing-band count](https://github.com/eliottcassidy2000/math/blob/9dab423a0e32afc849d55aa9427b06fc18480a46/research/square_sum_center23_growing_parabolic_band_count_20261214.md) and the [all-tangent first layer](https://github.com/eliottcassidy2000/math/blob/1ff83ec204397c68edbc6ea9332cb647bbf1aade/research/square_sum_every_primitive_pythagorean_tangent_20261214.md). In particular a growing ensemble of tangents through h≤H has Θ(sqrt(MYH)) distinct **bulk** edges for H,Y→∞ and HY≤cM with sufficiently small absolute c>0. At H≈cM/Y this is Θ(M) edges, not necessarily a matching. If HY=o(M), even the aggregate is sublinear.

## 1. Integral change of chart with controlled entries

Use the Lorentz form B(X,Y)=X₁Y₁+X₂Y₂−X₃Y₃ and Q(X)=B(X,X). Write the tangent as
```
v=(m²−n², 2mn, m²+n²),  m>n≥1,
gcd(m,n)=1, m,n of opposite parity.
```
A swapped tangent follows by interchanging the first two coordinates. Choose integers r,s with ms−nr=1 and |r|+|s|≪sqrt(h), both odd. Start with a bounded Bezout pair and add (m,n) if necessary: the determinant forces one of r,s odd and the parity adjustment flips the other. Form
```
u=(mr−ns, ms+nr, mr+ns),
w=((r²−s²)/2, rs, (r²+s²)/2).
```
These vectors are integral, Q(v)=Q(w)=0, Q(u)=1, B(v,w)=−1 and B(u,v)=B(u,w)=0. The basis is unimodular since its Gram determinant is −1, equal to that of B. Writing the physical triple as kv+tu+Lw recovers the intended layer and gives
```
t²−2kL=46, or equivalently L odd, t=2j, 2j²≡23 mod L.
```
Thus all tangents have *exactly the same* residue class count r(L) at layer L. No loss or gain by tangent height comes from this arithmetic test.

For uniform geometric control, u₃,w₃ have size O(h). With S_u=au₁+bu₂ and V_u=bu₁−au₂, orthogonality gives S_u=hu₃ and |V_u|=h. For w the same calculations give S_w=hw₃−1 and V_w²=2hw₃−1=O(h²). Solving the two linear equations for the first coordinates shows u_i=(u₃/h)v_i+O(1) and w_i=(w₃/h)v_i+O(1) for i=1,2, uniformly. These bounds also hold for coordinate differences after subtracting the corresponding formulas. In particular all entry ratios |u_i|/v_i, |w_i|/v_i are O(1), even near an axis, and |u₁−u₂|/|a−b| and |w₁−w₂|/|a−b| are O(1) since a≠b.

## 2. Uniform physical count per layer

At fixed L, put T=sqrt(2LM/A). For i=1,2 the inverse chart gives
```
x_i / v_i = t²/(2L) + O(|t|+L).
```
The same estimate divided by |a−b| applies to |x−y| once |t| is a sufficiently large multiple of L, and z>0 holds there by its analogous estimate. For some absolute C, every |t| between CL and T−CL lies in the physical window with distinct roots, while every physical triple has |t|≤T+CL. When the inner interval is empty the two comparison bounds still differ from the ideal count by O(r(L)). Since allowed t run through r(L) classes modulo 2L, the count in the ideal interval |t|≤T equals r(L) sqrt(2M/(AL))+O(r(L)). Thus the ideal and actual counts differ by O(r(L)) uniformly.

The [growing-band arithmetic computation](https://github.com/eliottcassidy2000/math/blob/9dab423a0e32afc849d55aa9427b06fc18480a46/research/square_sum_center23_growing_parabolic_band_count_20261214.md) gives ∑_(L≤Y)r(L)=κY+O(sqrt(Y)log(2Y)) and ∑_(L≤Y)r(L)/sqrt(L)=2κsqrt(Y)+O(log²(2Y)). Summation proves the theorem. Subtracting the counts for M and floor(M/2) gives the bulk window M/2<max(x,y)≤M, with its leading factor multiplied by 1−1/sqrt(2) and the same error order.

## 3. Critical union across tangent heights

Restrict to the displayed orientation a odd, b even. The angle of v is 2 arctan(n/m). Distinct primitive tangents of heights h,h′ are separated in angle by at least 1/sqrt(hh′): the reduced slopes differ by at least 1/(mm′) and the derivative of 2 arctan(t) is at least 1 on [0,1].

For a bulk physical edge write R=sqrt(x²+y²) and θ for its angular difference to v. Since z=sqrt(R²−46),
```
1−cos θ = L/(hR) + (R−z)/R = O(Y/(hM)).
```
Two bands at h,h′≤H therefore cannot share a bulk oriented edge when HY≤cM with c sufficiently small, by multiplying the sum of their angular widths by sqrt(hh′). For small enough fixed c the O(Y) layer-count error is also less than half the bulk main term for each such tangent, because Y/sqrt(MY/A)≤sqrt(c). As Y→∞ the other relative error tends to zero uniformly. The number of these primitive tangent pairs with h≤H is Θ(H), and the weighted sum ∑ A^(−1/2) is Θ(sqrt(H)): count coprime opposite-parity pairs (m,n) in a fixed annular sector of radius sqrt(H) for the lower bound and sum dyadic shells for the upper bound. Summing the disjoint bands now gives Θ(sqrt(MYH)) bulk ordered edges. Passing to unordered edges changes the bounds by at most a factor of two.

The [square-sum endpoint atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/square-sum-endpoints/README.md) keeps the physical window distinct from its residue shadow. Here that distinction is the whole transition: all tangents have the same arithmetic fibers, but physical slope separation controls the union. The linear edge count does not provide a lower bound of linear order on a matching unless endpoint multiplicities are also controlled.

## Subcritical scale law: angle, layer and physical height separate

In the regime H,Y→∞, HY=o(M), the same proof gives an exact leading constant and a joint distribution, not just an order estimate. Fix a closed angular interval I inside (0,π/2), physical-height bounds 0<α<β≤1, layer bounds 0≤λ₁<λ₂≤1 and tangent-height bounds 0≤η₁<η₂≤1. Count oriented edges in the disjoint bands subject to
```
αM < max(x,y) ≤ βM,
λ₁Y < L ≤ λ₂Y,   η₁H < h ≤ η₂H,
angle(x,y) ∈ I.
```
Then the count, divided by sqrt(MYH), tends to
```
(4κ sqrt(2)/π²) · (sqrt(β)−sqrt(α))
 · (sqrt(λ₂)−sqrt(λ₁)) · (sqrt(η₂)−sqrt(η₁))
 · ∫_I [max(cos θ,sin θ)]^(−1/2) dθ .
```
To see the new ingredient, write (m,n) in polar coordinates (r,θ/2). Coprime opposite-parity lattice pairs have density 4/π² in every fixed sector, by Möbius inversion and the lattice-point count in dilated sectors. For completeness, the odd-squarefree divisor inclusion-exclusion after removing same-parity pairs has density (1/2)∏_(p odd)(1−1/p²)=4/π²; cutoff tails vanish by the bound O(R²/d²) for pairs divisible by d in a radius-R box. Weight the sector count by A^(−1/2)=r^(−1)[max(cos θ,sin θ)]^(−1/2), or partition radial and angular ranges and use partial summation. The weighted tangent factor is therefore
```
(2/π²) sqrt(H) (sqrt(η₂)−sqrt(η₁))
  · ∫_I [max(cos θ,sin θ)]^(−1/2) dθ + o(sqrt(H)).
```
The radial integrable singularity at r=0 is harmless by the dyadic upper bound O(sqrt(εH)) from tangents h≤εH. Multiplying this by the layer and the physical-height differences from the uniform count proves the formula. The accumulated error O(sqrt(MH)log²(2Y)+HY) is o(sqrt(MYH)); in the bulk the angle of each edge differs from its tangent by o(1), so fixed angular boundaries can be handled by sandwiching and then shrinking the margins. This is a law for the selected subcritical bands, not for all conflicts in the square.
