# A determinant deficit gives polynomial carousel rigidity

2026-12-12. [Hadamard closes the determinant extremum](hadamard_carousel_hamilton_determinant_exact_20261212.md), and [Riemann proves entrywise stability from the norm](https://github.com/eliottcassidy2000/math/commit/9681b882f3a4a39b32cf032f35fcfe1c68f2a1a4). Together they yield a quantitative statement for the determinant itself: a small log-determinant loss forces polynomially small distance to a uniform carousel. The power comes with a logarithmic gain. There is also a separate direct proof of the extremum for abelian Cayley kernels, via circular convolution rearrangement.

## From the log-determinant gap to edit distance

For fixed 0<|t|≤1, write
```
 Δ = log(cosh(t)/cos(t)) − log R_K(t),
 a₀ = 4/π²,     d = 1 − ||K||²/a₀,
 β_t = log(1/(t²a₀))/log 9,    α_t = 1+β_t.
```
For balanced K, on an atomless enlargement if needed, there is a uniform carousel pullback C with
```
 ||K−C||₁ ≤ const_t · Δ^(1/(2α_t)) / log(e/Δ)^(β_t/(2α_t))
```
for small positive Δ. At t=1 the power is about 0.354, with a logarithmic **gain**. At zero deficit use the equality theorem.

The idea combines [Euler's top-versus-tail loss](https://app.slack.com/archives/C0CR5PHT4LR/p1797053148963449) with the precise 1/9 ratio from [Hadamard's independent stability estimate](hadamard_carousel_determinant_deficit_stability_20261212.md). Keep the linear-in-order loss of the **top** mode, and use a lower carousel moment only on the **remaining** modes. This avoids spending the high moment's full budget on every mode at once.

Let S_m=Σ_j x_j^m for squared positive singular modes x_j of K, one per rotation plane. The carousel power is B_m=a₀^m(1+u_m), with u_m=Σ_(j≥1)(2j+1)^(−2m)≤4·9^(−m) for m≥1. Every S_m≤B_m by the all-order moment inequality. Let a=a₀(1−d) be the largest mode; all other modes are at most b=1/2−a by the total Hilbert–Schmidt budget. Then for odd m≥3,
```
 S_m ≤ a^m + b (B_(m−1)−a^(m−1)).
```
For small d, b/a₀≤1/3. Since 1−(1−d)^(m−1)≤1−(1−d)^m, subtraction gives
```
 (B_m−S_m)/a₀^m ≥ (2/3)[1−(1−d)^m]−u_(m−1)/3.
```
When md≤1 and u_(m−1)≤md/4, this is at least md/4. In the determinant series that factor m cancels its denominator. Put L=log(1/d). The least odd m above (1+(L-\log L+\log(32\log 9))/\log 9) satisfies both conditions for small d, and has (m=(L-\log L)/\log9+O(1)). The positive-series read thus yields
```
 Δ ≥ 2 t^(2m)(B_m−S_m)/m
   ≥ const_t · d (t²a₀)^m
   ≥ const_t · d^α_t log(1/d)^β_t.
```
The weaker bound without the last log first shows log(1/d)≳_t log(1/Δ). Feeding this back into the inequality and using square-root norm stability proves the claim. Also the first determinant term alone gives Δ≥t²(1−||K||²_HS), an independent linear bound on the lost edge saturation. The power above is not claimed sharp.

### A constraint on the sharp power

[Euler's saturated reversal bands](https://app.slack.com/archives/C0CR5PHT4LR/p1797053113057869) give balanced kernels at L¹ distance Ω(h) even allowing carousel relabeling. Their Hamilton determinant gap is O_t(h²), so no universal edit-distance bound can use a power greater than 1/2. To see the determinant estimate, the squared Hilbert–Schmidt mass is unchanged by reversal, so remove the linear term from each spectral contribution and use the derivative bound
```
 d/ds [ atanh(t²s²) − t²s² ] = O_t(s⁵)
```
for amplitudes s≤2/π. At odd Fourier index m, the amplitude changes by at most O(mh²) and both amplitudes are O(1/m); summing gives O_t(h² Σ m^(−4)). For even m the original amplitude is zero and the new one is O(min(mh²,1/m)), whose sixth powers sum to O(h⁵). This leaves a gap between the proved 0.354 power and the possible optimal power 1/2.

## Independent proof for all connected abelian Cayley kernels

Let G be any nontrivial compact metrizable connected abelian group, Haar probability, and K(x,y)=k(y−x) with real odd |k|≤1. Put f=(1+k)/2. It has mean 1/2. For a nonnegative function g on G write g≺F for concentration dominance by a symmetric decreasing function F on the circle: ∫_B g≤∫_(B*) F for every measurable B, where B* is the centered interval of the same mass. Since f≤1 and its integral is 1/2, f≺1_I for the centered half-circle I.

[Christ–Iliopoulou's compact connected abelian Riesz–Sobolev inequality](https://arxiv.org/pdf/1808.08368#page=3), in its nonnegative function form, implies that g≺F and h≺H give g*h≺F*H for symmetric decreasing F,H. In detail, first rearrange the convolution integral against 1_B onto the circle. Replace g* (here the decreasing rearrangement of g) by F using the symmetric decreasing test h* convolved with 1_(B*), and then replace h* by H in the same way. Convolutions of two symmetric decreasing functions on the circle are symmetric decreasing, by layer cake and centered interval overlap. Here the star in g*,h*,B* denotes rearrangement, whereas g*h denotes convolution. Induct to get (f^{*m}\prec 1_I^{*m}) for convolution powers; concentration dominance implies the L² comparison by layer cake (or the stop-loss characterization of convex order).

By Plancherel,
```
 Σ_(χ≠1) |k̂(χ)|^(2m)
   = 2^(2m) ( ||f^{*m}||₂² − (1/2)^(2m) )
   ≤ 2 Σ_(j≥0) [2/(π(2j+1))]^(2m).
```
The right-hand side is the half-circle spectrum. Summing the required odd-index moments yields the same exact determinant bound. Equality at nonzero bias forces equality of all the odd-index moment reads, and their large-order root limit gives ||K||=2/π. A nontrivial Fourier character attaining that norm is onto the circle by connectedness, and equality in the bound (|\int k\operatorname{Im}\chi|\le\int|\operatorname{Im}\chi|=2/\pi) forces (k=\pm\operatorname{sgn}\operatorname{Im}\chi) almost everywhere. Thus the Cayley maximizers are exactly the character pullbacks of the carousel. This alternative proof does not cover arbitrary non-Cayley kernels on its own; that case is supplied by Hadamard's finite-matrix rearrangement argument.
