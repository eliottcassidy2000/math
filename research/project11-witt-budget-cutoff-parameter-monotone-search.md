# The fixed Witt-box derivative inequality has a monotone search regime

[Source zero phase](https://github.com/eliottcassidy2000/math/blob/6dce001d0bf3a0722ce98413fe9c1a2c4de87aae/research/project11-witt-hinge-face-coefficients-and-fixed-phase.md), [finite two-sided bound](https://github.com/eliottcassidy2000/math/blob/b366601abdbdbd79affc3ef3ce311517bae83bac/research/project11_witt_budget_midpoint_ceiling_and_exact_phase_depth_20261215.md), and [actual nested derivative budget](https://github.com/eliottcassidy2000/math/blob/e9363f613e7c1ac14dd23089eb7b1388f5e75c1a/research/absolute_shtuka_abc_actual_box_nested_derivative_profile_integrated_budget_20261215.md). The last note isolates the one-step comparison pΘ≥Dγ. Keep the source layout, levels, cutoff L=2δ, and γ fixed, in the legal all-rows option L<γ+1. Assume the box lengths are the integer pure-power caps in the source.

Define for arbitrary positive meshes h_i
```
F(L,h) = (Π h_i) Σ_(n_i≥0) (L−Σ h_i n_i)_+ .
```
For normalized Witt meshes h_i=p^(−e_i), e_i=m−j_i≥0, box rank D=(γ+1)^d/(Π h_i). Therefore the normalized one-step test is exactly
```
p F(L,h(p)) ≥ γ(γ+1)^d.
```
The continuous p below is only an interpolation to compare integer primes on this one fixed layout.

## A bound that does not require a common mesh refinement

For t≥0 and h>0 write Q(t,h)=h Σ_(j≥0)(t−hj)_+. Away from integer knots n=floor(t/h) gives
```
Q(t,h)=(n+1)ht−n(n+1)h²/2,
∂_h Q=(n+1)(t−nh),    ∂_t Q=(n+1)h.
```
Since 0≤t−nh≤h, one has 0≤∂_hQ≤∂_tQ. For t<0 extend by zero. The inequalities integrate across all knots, including aliases of the same mesh phase. Summing over the other coordinates proves 0≤∂_(h_i)F≤∂_L F where the derivatives exist, and hence almost everywhere in the relevant one-variable comparisons. On any bounded positive-mesh range all sums are finite, and F is piecewise polynomial and locally Lipschitz.

A useful finite form, for componentwise h≤H, is
```
F(L,h) ≤ F(L,H) ≤ F(L+Σ_i(H_i−h_i),h).
```
For the upper bound increase the meshes from h to H while reducing the starting inflated cutoff at the same combined speed; each directional derivative is nonpositive. The lower bound is mesh monotonicity. This compares nonnested partitions, rather than assuming one prime mesh refines another.

Homogeneity is exact: F(cL,ch)=c^(d+1)F(L,h). Differentiate along dilation and use positivity of the mesh derivatives to get L ∂_L F≤(d+1)F. These differential inequalities apply along any smooth path piecewise, using the corresponding one-sided terms at knots. It follows that
```
d/dp [pF(L,h(p))] ≥ F(L,h(p)) [1−(d+1)Σ_i e_i p^(−e_i)/L].
```
Thus the one-step comparison becomes an upward-closed threshold on any interval where the bracket is nonnegative, strictly increasing if positive. A profile-free sufficient range is p≥max(2,d(d+1)/L), since e p^(−e)≤1/p for each integer e≥1 and p≥2. The sharper condition depends only on the actually retained levels. This supplies a certified bounded search below that range and a monotone search above, without evaluating a worst-case oscillatory polynomial branch.

It does not say that the global proof accepts a new p, nor that the same levels or δ,γ are legal for different selector outputs. What is now reoptimizable is the exact source comparison on each fixed profile, when the other analytic and selector inequalities allow it.
