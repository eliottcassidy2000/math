# The finest-grid switch has an exact k-resolution Chebyshev form

The [two-parameter finest-end switch](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6d1aae2cc5359002ec01cf9ad44de31c05067c6e/research/artin-calibration-two-noise-thresholds-and-finest-grid-switch.md) extends to any number of unknown lower coefficients in the **reduced polynomial observation model**. Observe Σ_(j=1)^k a_j t^j on τ≤t≤1 with bounded error ηt^p, and recover a_k. Here τ>0 is the finest relative mesh. No statistical independence is assumed.

At **p=k**, the exact error is
```
η |T_(k−1)((1+τ)/(1−τ))|,
```
attained by k resolutions from the Chebyshev extrema after reversal and affine scaling. At **p=k+1**, let c=cos(π/(2k)) and z_*=(c−cos(π/k))/(1+c) (for k=1 this is 1). As soon as τ≤z_*, the sharp error is
```
η τ · k(1+c)/sin(π/(2k)).
```
Use t_i=τ/z_i, where z_i=(c−cos(iπ/k))/(1+c) for i=1,…,k. The sharp bank stays at the **finest end**, with all of its mesh ratios fixed as τ decreases. For k=2 its coarsest-to-finest ratio is 1+√2, as in the two-grid result. Reading more resolutions cannot improve these bounded-noise errors.

## Reversal, lower bounds, and exact interpolation

Set z=τ/t. Multiplying the observation by (z/τ)^k produces a polynomial Q(z) of degree at most k−1 whose constant term is a_k. The noise is now bounded by ητ^(p−k) z^(k−p) on [τ,1]. A polynomial whose weighted sup norm is at most one gives two opposite profiles that can share the all-zero transcript under the allowed noise; this proves the corresponding lower bound.

For p=k, the ordinary Chebyshev polynomial mapped from [τ,1] to [−1,1] attains the largest possible evaluation magnitude at z=0. To see sharpness without invoking another extremal theorem, interpolate Q at its k extrema. The Lagrange evaluation weights at an exterior point have alternating signs, so the polynomial with alternating unit values both saturates the interpolation noise budget and realizes the lower bound.

For p=k+1, write g(z)=zQ(z). The new observations of g have uniform error ητ, g has known root zero, and a_k=g′(0). The polynomial T_k((1+c)z−c) has exactly that root, lies in the unit band for every z∈[0,1], and alternates at the k points z_i. When τ≤z_* all these points are available. Interpolate g(z)/z in its degree k−1 at those points to extract g′(0). The exterior evaluation weights divided by z_i again alternate; the displayed polynomial simultaneously attains the lower bound and saturates the noise budget of the interpolator. Differentiating it at zero gives the stated constant.

The continuum design concerns selectable relative resolutions. At asymptotically fine original grids, rounding each resolution to the nearest available integer bin count approximates any fixed positive design. The reduction does not automatically transfer error terms from higher-order optimizer expansions and is not a modification of the Lean uniform grid.
