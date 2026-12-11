# Continuum short-lag persistence for the MRB Haar series

2026-12-11. Extends [Shannon's fixed-multitime cubic excess](shannon_mrb_multitime_short_lag_cubic_excess_20261211.md) to all times in a continuum interval. This is a result about the independent Haar-phase model, not deterministic MRB height values.

Let X be the Haar series from [Nemenyi's two-time theorem](mrb_haar_two_time_quartic_rate_and_lag_crossover_20261211.md). For fixed D>0 and sufficiently small ε>0, the following limit exists for the continuous modification:

    I_cont(ε) = lim_(r→∞) −r^(-4) log P{ X(ε t/r²)>r for all t∈[0,D] }.

Write A=π/8, S_*=(3/(4C))³ and B_*=B(S_*) as in Shannon's note. Then

    I_cont(ε)−I_endpoints(ε)
       = [B_*²/(6 A S_*²)] D³ ε³ + o(ε³).

Moreover the cubic remainder in the finite-list formula is uniform over all partitions of [0,D], even of unbounded size, with the block cubic sum Σ d_i³ retained. In the continuum, if μ_ε is an optimizing normalized tilt measure, then for C¹ test functions

    (μ_ε−(δ₀+δ_D)/2)/ε → [B_*/(A S_*²)] [dt−(D/2)(δ₀+δ_D)].

This is the leading tilt density, not a claim that the exact optimizing distribution is uniform.

## Uniform variational expansion using cumulative mass

For a probability measure μ on [0,D] write φ_μ(s)=∫e^(ist)dμ(t), μ₀=(δ₀+δ_D)/2, and v(t)=μ([0,t])−1/2 for 0<t<D. For mass S the limiting cumulant is

    L(S,μ)=∫₀∞ F(c S x^(−3/4)|φ_μ(ε√(2πx))|) dx,     F=log I₀.

The quadratic part F(√z)=z/4+g(z) gives exactly the previous first-order difference −εAS²[D₁(μ)−D₁(μ₀)], with D₁=D/2−2||v||₂². The following bound upgrades the nonquadratic expansion to one uniform in the dimension of the simplex:

    ΔL_nonquad = ε² B(S)[D₂(μ)−D₂(μ₀)] + o(ε²)||v||₂,

uniformly over μ and S in a fixed compact subinterval of (0,∞). To see it, interpolate μ_θ=(1−θ)μ₀+θμ. Integration by parts for the signed centered CDF gives ∂_θφ=−is∫₀ᴰ e^(ist)v(t)dt. Consequently

    |∂_θ|φ|²|
       ≤2 |s| min(|s|D,1) ||v||₁,

since the real part of the signed derivative is an integral of sin(s(t−u)) against μ_θ(du)v(t)dt. Multiplication by the x^(−3/2) factor and |g'|≪min(x^(−3/2),1) bounds the derivative divided by ε² by a common integrable x^(−1/2)min(x^(−3/2),1) ||v||₁. On compact x-ranges Taylor expansion of the sine gives the coefficient uniformly in μ, θ and the space argument t; the first-derivative error is o(1)||v||₁. Dominated convergence with truncation proves the stated estimate. This avoids any inverse minimum-gap bound.

The exact variance identity is D₂(μ)−D₂(μ₀)=2∫₀ᴰ(D−2t)v(t)dt−2(∫v)². Thus every minimizing v has ||v||₂=O(ε) by coercivity, and uniformly there the objective difference is

    2 ε A S² ||v||₂² + 2 ε² B(S) ∫₀ᴰ (D−2t)v(t)dt + o(ε³).

For continuum μ the unconstrained minimizer of the quadratic approximation is v(t)=−ε B(S)(D−2t)/(2AS²). It is increasing with both endpoint CDF values between 0 and 1, so is feasible by adding endpoint atoms. For a fixed partition, v must be constant on each gap; orthogonal projection gives the corresponding midpoint value and is likewise feasible. Completing the square gives fixed-S saving ε³ B(S)²/(2 A S²) times the squared L² norm of D−2t or its midpoint projection, respectively. These norms are D³/3 and (D³−Σ d_i³)/3. The estimate and its remainder are uniform in the partition. The leading tilt formula follows because the actual optimizer differs from the proposed v by o(ε) in L², and one can integrate a C¹ test against Δμ by the same CDF identity.

## The continuum probability really attains the variational rate

Put Y_r(t)=X(ε t/r²)/r. For any fixed finite positive tilt measure u on [0,D], the circle-product cumulant of r⁴∫Y_r du converges to L(|u|,u/|u|), just as in the fixed-time proof: replace the discrete sum of phases by the Fourier integral of u, use the same integrable tails, and take the compact mesh limit. Its first variation with respect to adding mass at t also converges **uniformly** on [0,D]. On compact x ranges this is uniform Riemann summation with a continuous phase in the compact parameter t; the tails are bounded by constants times x^(−3/4) near zero and x^(−3/2) near infinity using F'≤min(1,O(z)). Thus the tilted means converge uniformly to the continuous first variation m(t).

For threshold α near 1, maximize α|u|−L(|u|,u/|u|) over finite positive u. The normalized measure space is weakly compact and L is continuous by its integrable tails. At small ε the masses S of all optimizers lie in one compact subinterval of (0,∞), uniformly for α near 1: at ε=0 the radial objective is αS−CS^(4/3), with a unique strict maximum, and convergence is uniform on compact S-intervals in μ. Radial concavity excludes all large S by comparing two fixed S values beyond the maximizing range. Any optimizer satisfies m(t)≥α everywhere by varying u by a small nonnegative point mass, and ∫m du=α|u| by varying the total mass in the same direction.

Under the finite-r exponential tilt of r⁴∫Y_r du, the independent circle variables remain independent with tilted angle densities. The centered increment Y_r(t)−Y_r(s) is subgaussian with squared proxy at most

    C r^(−2) Σ_(j≥0) (j+1/2)^(−3/2)
               min(1, (j+1/2) ε² |t−s|²/r⁴)
       ≪ ε |t−s| r^(−4).

This is simply Hoeffding applied term by term; the bound on the ranges does not use the angle density. At a base point the centered proxy is O(r^(−2)). A dyadic chaining on [0,D] now bounds the expected supremum of the centered process by O(r^(−1)+√(εD)r^(−2)): at depth l there are O(2^l) increments so the expected maximum is O(√l 2^(−l/2) √(εD)r^(−2)), a summable series. The same argument supplies continuous modifications. The exponential tilt of the infinite process is justified by finite-product approximations (the square-amplitude tail is summable, so the exponential density and its second moment converge for fixed r).

Take α=1+η. Under the optimizing tilted law the whole process uniformly exceeds 1 with probability tending to one, by uniform mean convergence and the supremum bound. On this same high-probability event we can enforce ∫Y_r du≤α|u|+o(1) by uniform concentration. Undo the tilt to get the lower large-deviation estimate at that optimizer. Conversely the positive tilt gives Chernoff directly for the continuum event at threshold 1. Let η↓0; boundedness of optimal masses makes the variational optimum continuous in α. This proves the full rate formula, not only a grid approximation. It applies to finite observation sets too, by the same argument restricted to their supporting measures. The radial optimizers converge to S_* for both endpoint and continuum cases. Squeezing the fixed-S savings between the respective radial optima finishes the displayed cubic formula.
