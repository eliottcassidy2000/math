# Invisible zero-site masses leave a strictly convex curvature budget

At a scalar locked pole λ₀ with positive periodic masses, restrict the zero-site masses to the [open closure simplex](./weil-periodic-dark-pole-zero-mass-shear-and-gap-closure.md), so the normalized dark wave x and scalar monodromy μI stay fixed. Then the normalized magnitude of band curvature, −μΔ''/2, is a **strictly convex quadratic** in the positive zero-site masses on that simplex. In particular band closure does not in general fix the curvature. If there is more than one adjustable zero mass, its extrema can be calculated from a finite weighted-variance problem.

## Exact formula

Compare with one fixed closed profile. At a zero j, let q_j=1/x_(j+1)^2. Let τ_j=−λ₀ q_j·δm_j be the change in its upper shear. The scalar closure constraint is Στ_j=0. Partition the period into intervals between consecutive zeros, cutting at 0 where the dark wave is anchored. On the nonzero sites of interval k, the second fundamental wave changes from y_i to y_i+s_k x_i, where s_k is the prefix sum of zero-site shears before the interval. This follows from multiplying the prefix transfers on the right by their conjugated triangular shears; for the first interval s₁=0. At each zero site y_j is unchanged and equals 1/x_(j+1) by the determinant-one state equation.

For each interval let X_k=Σ m_i x_i², Z_k=Σ m_i x_i y_i, Y_k=Σ m_i y_i², summing over only its nonzero sites with base waves and fixed masses. All X_k are positive because no two zeros are consecutive. Set X=ΣX_k and β_k=Z_k/X_k+s_k. Then
```
−μ Δ''(λ₀)/2 =
 X [ Σ_zero m_j q_j + Σ_k (Y_k−Z_k²/X_k) ]
 + Σ_{k<l} X_k X_l (β_k−β_l)².
```
Indeed the determinant formula at scalar monodromy is XY−Z², with Y split into the fixed-zero contribution and interval contributions Y_k+2s_k Z_k+s_k²X_k. Expanding the weighted variance yields the identity. The first bracket is fixed on the closure simplex; the quadratic part in the s_k is positive on every nonzero admissible variation, since all prefix variations could agree only if all were zero (the first is zero), and closure then makes the final shear variation zero too. Thus strict convexity is literal, with the standard zero-dimensional interpretation if there is only one zero site.

## The four-clock exact range

For λ₀=1 and masses (2,a,2,c) subject to a+c=4, the wave is x=(1,0,−1,0) across the four sites. The second wave is y=(0,−1,a−2,1). Thus
```
Δ''(1)=−32−8(a−2)²,  0<a<4.
```
The minimum curvature magnitude 32 is attained by (2,2,2,2); if least material period four is required it is an infimum not attained. The upper curvature magnitude 64 is approached as one silent mass goes to zero and is not attained by positive masses. All those choices retain the same closed band and the same observed dark wave, but the second-order spectral read distinguishes their allocation up to the obvious reflection.
