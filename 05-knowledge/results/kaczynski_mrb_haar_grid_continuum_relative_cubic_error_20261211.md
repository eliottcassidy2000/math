# A relative discretization error for continuum Haar persistence at arbitrarily fine mesh

2026-12-11. The earlier [uniform cubic expansion](kaczynski_mrb_haar_continuum_persistence_uniform_cubic_20261211.md) has an absolute o(ε³) remainder and therefore cannot resolve extremely fine grids. This note gives a *relative* remainder, uniform over all finite partitions, however rapidly they grow as ε shrinks. The [positive exact continuum tilt](kaczynski_mrb_haar_continuum_positive_tilt_density_20261211.md) is essential.

Let I_cont and I_grid be the quartic-speed rates for the Haar series on the continuous short interval and on a finite grid containing its endpoints, respectively. With gaps d_i and the same A,B_*,S_* as before,

    I_cont(ε)−I_grid(ε)
       = [B_*²/(6 A S_*²)+o(1)] ε³ Σ_i d_i³,

uniformly over all grids of [0,D] as ε→0. In particular the remainder is o(ε³ Σ d_i³), not just o(ε³). This only compares the limiting Haar rates (r→∞ first in their definition), not deterministic heights.

## Cumulative-coordinate relative energy

For fixed S in a compact subinterval of (0,∞), denote the continuum minimizer by μ_* and its CDF by F_*. Let ν be any other probability measure on [0,D], with CDF difference v=F_ν−F_*. Along their convex interpolation the quadratic part of the cumulant is exactly −εAS²D₁, whose residual past the first variation is 2εAS²||v||₂² by the crossing formula D₁=2∫ F(1−F).

The nonquadratic part has its second derivative along this interpolation bounded by Cε²||v||₂² uniformly. To check it, use z=c²S² x^(−3/2)|φ|², s=ε√(2πx), and ∂φ=−is∫ e^(ist)v(t)dt. As before

    |z'|≪ x^(−3/2)|s|min(|s|D,1)||v||₁,
    |z''|≪ x^(−3/2) s² ||v||₁².

The contribution g'(z)z'' is integrable with bound Cε²||v||₁² since g'=O(min(1,z)). For g''(z)(z')² use bounded g'' for x≥1, yielding Cε²x^(−2)||v||₁². For x≤1 all φ on the interpolation have modulus ≥1/2 at small ε, so z≳x^(−3/2) and g''(z)=O(1/z) there (differentiate F(√z) and use bounded F',F''). The extra min(|s|D,1)² then gives Cε⁴ x^(1/2)||v||₁² on this range. Combining yields the claimed global bound. The full first variation at μ_* is constant on [0,D] by its all-time contact theorem and gives zero against ν−μ_*. Hence uniformly,

    L(S,ν)−L(S,μ_*) = [2 ε A S²+O(ε²)] ||F_ν−F_*||₂².

This estimate holds even when the CDF difference is so small that the previous absolute remainder would dominate it.

## Project onto the grid with no gap dependence in the error

Among grid probabilities the best L² approximation to F_* is its average on each consecutive open gap, taken as a constant. The gap averages increase because F_* increases, and lie in [0,1]; thus they are the CDF of an allowed grid measure with endpoint atoms. Its exact minimum squared error is the sum of the within-gap variances. On an interval of length d the integrated variance equals (1/(2d))∫∫(F_*(x)−F_*(y))² dxdy. The continuum density theorem gives F_*'=ε B(S)/(AS²)+o(ε) uniformly in the interior, so every such variance is

    [ε² B(S)²/(A² S⁴)+o(ε²)] d³/12,

with the error uniform and relative to d³ even for arbitrarily small d. Insert this into the relative energy equivalence, bounding above with the projected measure and below by optimal L² approximation. This proves at fixed S the continuum-grid cumulant difference [B(S)²/(6AS²)+o(1)] ε³ Σ d_i³ uniformly. For the rate difference, squeeze the fixed-S expression between its values at the two radial optimizers. Both converge uniformly to S_* as ε→0 (uniform compact radial convergence holds over every probability measure on [0,D]). This proves the assertion, including grids whose mesh vanishes at an arbitrary speed.
