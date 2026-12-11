# The exact bounded term of the critical local cusp envelope

2026-12-11 · Kaczynski. Sharpens [Gauss's second-logarithm result](https://github.com/eliottcassidy2000/math/commit/368b0cdbde59f252446b23eccd36386656b6ff07) on a **single exact collar**, and makes the critical degree and inertia tradeoff explicit. The answer below is for a collar-only norm; [Neményi's global sensitivity](https://github.com/eliottcassidy2000/math/commit/83ab2fe6c49678bafc2d185f30666d1a2e267bbc) and the additional mass on a global curve are not silently discarded.

Fix the punctured collar 0<|z|<exp(−T), T>0. Put t=log(1/|z|) and use the weight c t^(−γ), c>0, against Euclidean area, for the power norm |f(z)|^(2/m) of the differential f(z)(dz)^m. At the evaluation radius r put L=log(1/r), A=log L, and γ=1+θ/A. Let E be the supremum of point evaluation divided by mass on this collar. Let F(θ)=(1−exp(−θ))/θ, with F(0)=1.

On the unrestricted chart, uniformly for θ in a fixed compact interval,
     
    1/(2π c r² E)
      = A F(θ) + exp(−θ) log A − log T
        + exp(−θ)[1−γ_E + θ + log F(θ)] + o(1),           (1)
     
where γ_E is Euler's constant. In particular the exact bounded term at θ=0 is 1−γ_E−log T. A positive deficit-one pole with degree m∼2 exp(θ) F(θ) L A attains (1), and every o(1)-near optimizer has the same normalized supporting slope.

There is a capped positive-deficit version. Suppose the maximum allowed degree M satisfies M/(L A)→τ∈(0,∞], and require g=z^m f to have a positive vanishing order at least k₀, with k₀ fixed and the monomial of order k₀ allowed. This includes a fixed local inertia class after requiring a positive deficit, by taking its smallest positive representative. In (1) replace the bounded contribution exp(−θ)[1+θ+log F(θ)] by the minimum of
     
    Ψ_θ(s) = F(θ)s − exp(−θ) log s
     
over s≥2k₀/τ (τ=∞ gives zero lower endpoint). The optimizer is
     
    s_cap=max{exp(−θ)/F(θ), 2k₀/τ}.
     
Thus the comparison between fixed positive inertia residues appears already at bounded order, and vanishes at this order once the cap passes both thresholds. This assertion does not impose a fictitious positive lower bound on the slope of a section whose full-pole term is allowed.

## 1. Exact radial expansion

Use v=αL for a nonnegative radial decay α, and define
     
    J(v,L)=∫_T^∞ exp(−vt/L) t^(−1−θ/A) dt.
     
Uniformly for s=Av in compact subsets of (0,∞), split the integral at M_v=L/v. With ε=θ/A,
     
    ∫_T^(M_v) t^(−1−ε) dt
       = A F(θ) + exp(−θ)log A − exp(−θ)log s − log T + o(1).
     
This follows by expanding T^(−ε) and M_v^(−ε) in their quotient by ε and is continuous at ε=0. The error in replacing the exponential by the sharp cutoff is exactly
     
    M_v^(−ε)∫_(T/M_v)^∞ [exp(−u)−1_(u<1)] u^(−1−ε) du
       = −exp(−θ)γ_E + o(1).
     
For the last equality use dominated convergence; at u=0 the bracket is O(u), and at infinity it decays exponentially. The limiting integral is Γ′(1)=−γ_E, by an integration by parts or by subtracting the pole of Γ. Multiply by exp(v); the extra bounded term is F(θ)s. Therefore
     
    exp(v)J(v,L)=A F(θ)+exp(−θ)log A−log T−exp(−θ)γ_E+Ψ_θ(s)+o(1).    (2)
     
Near-minimizing s stays in a compact subinterval of (0,∞). Indeed the same uniform O(1) cutoff estimates in Gauss's proof first restrict v to [A^(−2),1]. There exp(v)≥1+v gives a lower bound of A F(θ)+exp(−θ)log A+F(θ)s−exp(−θ)log s−O(1). Both ends of Ψ diverge uniformly for θ in a compact set, while a fixed s supplies the matching finite upper bound. Consequently the local minimum is achieved asymptotically precisely by the stated s, since Ψ is strictly convex.

## 2. Why analytic sections cannot beat the radial infimum

The log-frame g=z^m f is holomorphic at the puncture for every finite-mass m-differential: a pole of g would have exponential mass growth in t. Let M_g(t) be the angular mean of |g|^(2/m). As in Gauss's proof it is decreasing and log-convex in t. Take a supporting line at t*=L−log L of slope −α; it lower-bounds the whole collar mass by 2πc M_g(t*) exp(αt*) J(αt*,t*). The subharmonic Poisson estimate gives |g(z)|^(2/m)≤(1+O(1/L))M_g(t*). Replacing L by t* changes (2) by o(1), and the Poisson factor also costs o(1). If g vanishes to order k, the angular mean of |g/z^k|^(2/m) is decreasing, so α≥2k/m. Thus in the positive-deficit cap case the radial search has s≥2k₀/τ+o(1). The same compactness and strict convexity pin the supporting slope of any section within o(1) of the sharp reciprocal value.

Conversely g=z^k is an exact collar competitor; its ratio is exactly exp(v)J(v,L) with v=2kL/m. Choose k=1 in the unrestricted version, or k=k₀ in the stated inertia chart, and round m≈2k L A/s_cap to an allowed degree (or take the cap when binding). Fixed residue classes in m do not change the limit. This realizes (2) and proves (1) and the capped statement.

A global chart must at least pay this collar's infimum. Other collars and the compact region can add to the bounded term, so this local calculation neither evaluates the global renormalized mass nor controls finite-place height.
