# The fine scalar Artin mesh has one equilibrium in the low-cost region

The [local rigidity test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/87bf98e0e1594bf228b0087811f7ec211b193353/research/artin-equal-mass-stationarity-rigidity.md) explains why equal-mass cuts are not stationary for the Artin envelope. There is a stronger global conclusion for the optimizer: for every sufficiently large mesh size the scalar minimizing mesh is **unique**, and all of its individual mass-bin lengths have the same uniform expansion. This is not a replacement for the uniform arithmetic grid.

Use mass coordinate t∈[0,J], inverse H, b=(log H′)′ and s=J/R. Denote the cell cost by C(t,u)=((H(t+u)−H(t))/H′(t))². Let t_i be the left end of cell i, and u_i=t_(i+1)−t_i. On positive C⁴ decreasing f with fixed compact interval, the unique optimizers satisfy
```
u_i = s − s² [b(i s) − (1/J)∫₀ᴶ b] + O(s³)
```
uniformly over all i=0,...,R−1. The bound is per bin, not merely an integrated cost estimate.

## Strict convexity on a region containing every minimizer

As in the [scalar third-order derivation](https://github.com/eliottcassidy2000/math/blob/291de58eb17edf32ca4f9fb856eb9e65034909a7/research/artin-adaptive-bin-envelope-second-third-order-wall.md), monotonicity gives C(t,u)≥u² and the equal-mass trial gives Rs²+O(s²). Hence at every minimizer, Σ(u_i−s)²=O(s²) and all u_i≤K/R for a fixed K. The improved cost comparison gives Σ(u_i−s)²=O(s³), making every u_i positive for large R.

Consider the convex region of ordered nodes with each width in [0,H_max], H_max=K/R. Uniform derivative bounds from the exact C are C_uu≥2−M₁u, |C_tu|≤M₂u², and |C_tt|≤M₃u³. For a node variation v_i with v_0=v_R=0, write d_i=v_(i+1)−v_i. Since Σv_i²≤R²Σd_i², the second variation is bounded below by
```
[2 − M₁H_max − 2M₂R H_max² − M₃R² H_max³] Σd_i².
```
The bracket is 2−O(1/R) and strictly positive for large R. The region contains every global minimizer and the segment between any two of them, so there is exactly one. More generally it contains at most one interior stationary solution, and gradient residuals control nodal error in the discrete energy norm there.

## The optimizer's uniform profile

Write q_i=C_u(t_i,u_i). Stationarity at t_(i+1) reads
```
q_(i+1)−q_i = C_t(t_(i+1),u_(i+1)).
```
The right side is O(s³); summing at most R differences shows all q_i differ by O(s²). Because q_i=2u_i+O(s²) and Σu_i=J, all u_i=s+O(s²). Wherever the recurrence is used, its right side is now s³ b′(t_(i+1))+O(s⁴). Replacing one factor s by the adjacent interval length changes the sum over any prefix by O(s³). Thus q_i=q_0+s²(b(t_i)−b(t_0))+O(s³), uniformly. Using q_i=2u_i+3b(t_i)u_i²+O(s³) and the length constraint gives u_i=s−s²(b(t_i)−mean_j b(t_j))+O(s³). Finally t_i=i s+O(s) by summing u_i−s. Riemann averaging replaces the discrete mean by J⁻¹∫b at cost O(s³) in u_i.

The fixed-region curvature is an actual endpoint Hessian, not just convexity of the one-bin scalar profile. Neither uniqueness nor the local profile controls the dependence of K and the derivative bounds on moving outer arithmetic parameters.
