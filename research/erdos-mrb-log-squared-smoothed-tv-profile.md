# Exact smoothed total variation at the log-squared Legendre threshold

Use [Gauss's exact Legendre covariance threshold](https://github.com/eliottcassidy2000/math/blob/a089e76dddf6f360c4239cf074c46178eef945d2/research/gauss-mrb-exact-gaussian-threshold-log-squared.md). Write Z for the unwhitened linear prime-sign probe bank, S for its covariance, L=log P, and r/L²→λ∈[0,∞), with r→∞. Put
`d=λ (4(log 2)²+π²/3)`.
For an independent r-dimensional standard normal G and any fixed 0<c<1/6,

    TV(Law(Z + P^(-c) G), N(0,I_r)) → 2 Φ(sqrt(d/8)) − 1.

For Z without any added noise, the same expression is a **lower bound on the limit inferior**. This improves the one-radius lower bound by keeping the directional log-weight variance. It does not assert unsmoothed total variation convergence or identify further axes of the nonlinear MRB twist.

## Gaussian profile from the quadratic likelihood

Gauss proves ||S−I||_op→0 and ||S−I||_HS²→d. Let ε_i be the eigenvalues of S−I; the log likelihood of N(0,S) relative to N(0,I), written in the common eigenbasis, is
`ell(x)=−(1/2)Σ log(1+ε_i)+(1/2)Σ[ε_i/(1+ε_i)] x_i²`.
Under N(0,I) its mean tends to −d/4 and variance to d/2. Under N(0,S) write x_i=√(1+ε_i)g_i, and the corresponding limits are +d/4 and d/2. The Taylor remainders are O(max|ε_i| Σ ε_i²)=o(1). If d>0, the independent centered square terms satisfy Lyapunov since their summed third absolute moments obey the same bound. Testing ell≥0 is the exact likelihood test, so its two limits give 2Φ(√(d/8))−1. If d=0, the Gaussian relative entropy tends to zero by the same Taylor bound, and Pinsker gives zero TV.

## Transfer after vanishing smoothing

Gauss's input gives W₁(Law(Z),N(0,S))=O(r(log P/P)^(1/6)). For translates of an isotropic Gaussian with standard deviation σ, TV is at most the distance of their centers divided by σ√(2π), by the one-dimensional projected likelihood test. Coupling the centers and integrating gives
`TV(Law(Z+σG),N(0,S+σ²I))≤W₁(Law(Z),N(0,S))/(σ√(2π))`.
This vanishes for σ=P^(−c) in the logarithmic-dimension window. Also ||(S+σ²I)−S||_HS=√r σ²→0, so S+σ²I meets the same Gaussian conditions with the same d. The triangle inequality proves the displayed limit against the standard Gaussian without adding noise to it.

## A directly observable unsmoothed test

Alternatively take the same ell on Z itself. Couple Z to Y∼N(0,S) using Gauss's W₂=o(1) bound (indeed the displayed W₁ interpolation gives a power-saving times logarithms). If H=I−S^(-1), then
`E|ell(Z)−ell(Y)|≤(1/2)||H||_op (E||Z−Y||²)^(1/2) (E||Z+Y||²)^(1/2)=o(1)`
using that quantitative rate and E||Z+Y||²=O(r). Therefore, for d>0, the actual prime-sign vector has the same limiting power at threshold zero as Y, by continuity of its limiting normal likelihood. This reproduces the lower bound without smoothing the observation. For d=0 only the trivial lower bound is claimed.

The likelihood weights use the actual deterministic covariance, rather than the simple squared radius. This is the distinction between one-shell radial transport and the entire Pythagorean Legendre bank.
