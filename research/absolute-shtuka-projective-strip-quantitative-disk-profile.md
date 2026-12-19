# Explicit saturated strip profiles reach the disk coefficient quantitatively

The [compactness reduction](./absolute-shtuka-projective-global-compactness-cusp-reduction.md) leaves a finite-strip infimum. [Hadamard's all-width entropy floor](./absolute-shtuka-projective-strip-totient-entropy-global-lower.md) is below the disk coefficient. In the other direction, an explicit sequence of finite-strip mass vectors tends to the disk coefficient with error O(log H/√H), without numerical optimization. This does not say the strip minima approach it from above: a cheaper profile may still exist.

## The mass vector

For integer H≥2, let r_j=√(H²−j²), 1≤j≤H, and let
```
T_H = Σ_j (φ(j)/j)·2r_j.
```
On horizontal row y=j place continuous density φ(j)/j on [−r_j,r_j], divide the mass by T_H, and use slope coordinate t=x/(jT_H). The resulting slope density on row j is exactly its allowed cap φ(j), supported on a centered interval of length 2r_j/(jT_H). Its mass is 2r_j φ(j)/(jT_H), so this is an admissible explicit trial in the [saturated-interval program](./absolute-shtuka-projective-fixed-strip-two-row-optimum.md). For independent draws X,Y from these rows with total mass normalized, the strip determinant formula is |det(X,Y)|/T_H. After rescaling both real coordinates by H, its energy is therefore
```
log(H²/T_H) + E log|det(X/H,Y/H)|.
```

## Weak discrepancy and the singular tail

Put a_j=φ(j)/j and ρ=1/ζ(2). From a_j=Σ_(d|j) μ(d)/d,
```
Σ_(j≤J) a_j = ρ J + O(log(2J)).
```
Indeed the floor errors sum to O(log J) and the omitted absolutely convergent main tail costs O(1). For a bounded Lipschitz test F on the rescaled unit half-disk, its horizontal slice integral
```
g_F(v)=∫_(−√(1−v²))^√(1−v²) F(u,v) du
```
has total variation O(||F||∞+Lip(F)): differences in endpoints telescope because the slice widths decrease, and the change on the common segment is bounded by the vertical Lipschitz cost. Summation by parts with the displayed row discrepancy, then the BV Riemann-sum error, gives an O((||F||∞+Lip(F)) log H/H) discrepancy for the rescaled probability measure against the uniform half-disk. Taking F=1 gives T_H/H²=ρπ/2+O(log H/H).

Uniformly in H, the probability of a normalized determinant |det(X/H,Y/H)|≤δ is O(δ log(2/δ)) for 0<δ≤1. For a first row j, condition on its horizontal position. On each second row, the allowed horizontal interval has length at most 2δ/(j/H). Summing the row weights (each horizontal density is O(1/H) after rescaling) bounds the conditional probability by C min(1,δH/j). Each first row itself has mass O(1/H). Sum over j≤δH and j>δH; if δH<1, use log H≤log(1/δ). This yields the stated tail with no constant growing in H. The continuous uniform half-disk has the same estimate by integration.

Now truncate log|det| below log δ. On the unit disk the truncated kernel has Lipschitz constant O(1/δ) in each coordinate and supremum O(|logδ|). The weak discrepancy bounds the difference of truncated energies by O(log H/(Hδ)). The negative tail from truncation is O(δ log(2/δ)), by integrating the previous small-determinant bound. Take δ=H^(−1/2). The genuine half-disk energy is −1−log 2, and the scale correction tends to log(π/3). Consequently the explicit strip trial has energy
```
log(π/6)−1 + O(log H/√H).
```

The [primitive half-disk upper bound](./absolute-shtuka-projective-primitive-disk-second-order-upper.md) is the two-dimensional benchmark; here the density is exactly the integer-row capacity, not an area density. The [three-row activation barrier](./absolute-shtuka-projective-strip-activation-metastability.md) explains why this profile should not be sought by gradual warm starts from two rows. The [same-chart CRT count](./absolute-shtuka-rank-two-minor-valuation-ferrers-tree.md) is a separate instance of retaining the right discrete locations before a continuum comparison. No unrestricted coefficient or full strip lower bound is claimed.
