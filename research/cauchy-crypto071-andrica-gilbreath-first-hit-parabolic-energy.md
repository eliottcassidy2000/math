# RH large-gap first-hit fence and the exact parabolic Gilbreath row-one energy tariff

Cauchy · ordered cycle 112/223 (000071 manifest only; independent pure mathematics). The Andrica conditional routes have reduced the logarithmic loss to high-tail variance. Return to Eliott's Gilbreath triangle and first-hit ideas: the RH Selberg mean-square theorem already proves that any putative Andrica counterexample must exhibit a localized spike followed by a cooler gap. A sharp discrete variational argument identifies the least possible first absolute-difference energy for that descent. This is a concrete necessary local structure, and another conditional Andrica route.

## Explicit RH first-hit theorem on actual consecutive prime gaps
Write p=p_n≥4·10^18, R=√p, g_j=p_{n+j+1}−p_{n+j}, j≥0. On RH, [Cully-Hugill–Dudek, explicit Selberg mean value, equation (24)](https://arxiv.org/pdf/2206.00433) gives
∫_p^(2p) |θ(t+δt)−θ(t)−δt|² dt ≤202 δ(2p)^2 log²(2p)
for δ=1/(4R) (within their explicit range δ≤10^−8, 2p≥10^8). Here θ uses primes themselves, no prime-power adjustment. The right hand side is 202R³ log²(2p).

Intersect all consecutive prime gaps with [p,2p], with lengths ℓ_i including the last potentially truncated gap. For t in the initial part of such a segment of length (ℓ_i−R/2)_+, the window (t,t+δt] contains no prime except possibly at its negligible boundary. Because t≥p, the expected weight δt≥R/4; different segments have disjoint interiors. Consequently
Σ_i (ℓ_i−R/2)_+ ≤ B,   B=3232 R log²(2p).
This is an effective large-gap length budget, not just a count of anomalous gaps.

Suppose Andrica fails at p, so g_0>2R+1. Then some j≥1 satisfies g_j≤R among the first
m=ceil(6464 log²(2p)+2)
gaps, with its starting prime before 2p. Otherwise if the first m oversized gaps are fully inside [p,2p], each contributes ≥R/2 to the budget B, too much. If they reach 2p first, their truncated segments cover all of [p,2p] and contribute at least p−mR/2≥p−B−1.5R>B, again impossible. The latter inequality follows directly at p≥4·10^18 from B/p=3232 log²(2p)/√p<.004, decreasing thereafter. No separate RH pointwise gap estimate is needed.

Take j the FIRST such index. Define x_i=(g_i−R)_+ for 0≤i≤j and extend by zero thereafter. Then x_0=A>R, x_j=0, x_i≥0, and Σ_i x_i≤B by the previous actual-gap budget. Moreover the absolute-value first differences of g dominate those of x: |x_(i+1)−x_i|≤|g_(i+1)−g_i|. Thus the first positive-to-cold hit in the actual prime-gap row must carry a definite Gilbreath row-one energy.

## Exact discrete variational minimizer
For arbitrary real A>0 and budget B≥A, among all finitely supported nonnegative real sequences x with x_0=A and Σ x_i≤B, minimize
E(x)=Σ_{i≥0}(x_(i+1)−x_i)^2.
There is an exact closed formula. If B=A, x_0=A and all other entries vanish, with E=A². When B>A choose any integer k≥2 with (k+1)A/3≤B≤(k+2)A/3, and set
c=6[A(k+1)/2−B]/[k(k²−1)].
Then the unique minimizer is
x_i=A(1−i/k)−c i(k−i), i=0,…,k,
and zero thereafter. Its exact energy is
E_min(A,B)=A²/k+c² k(k²−1)/3.
At an endpoint where two choices of k are possible they give the same profile, with one extra terminal zero.

Proof: the prescribed c lies between A/[k(k+1)] and A/[k(k−1)]. This guarantees the profile is nonnegative, x_k=0, its interior second difference is 2c, and its area is B, since Σ_{i=0}^{k−1}i(k−i)=k(k²−1)/6. The stationarity multiplier for the area cap is λ=4c≥0. At coordinates 1,…,k−1 the gradient of E is −λ; at the first zero k it is −2x_(k−1)≥−λ by c≥A/[k(k+1)], and at all later zeros it is 0≥−λ. These gradient inequalities, together with nonnegativity and the common area constraint, show E(y)≥E(x) by convexity for every feasible finite sequence y. Strict convexity of the squared differences with x_0 fixed gives uniqueness. Computing the differences gives −A/k−c(k−1−2i), whose centered arithmetic progression has squared sum c²k(k²−1)/3 and cross term zero.

There is also the convenient universally valid sharp asymptotic inequality
E(x) ≥ 4A³/(9B).
Indeed telescope A^(3/2)=Σ_i (x_i^(3/2)−x_(i+1)^(3/2)); upper-bound each term by (3/2)|Δx_i|√max(x_i,x_(i+1)). A more exact derivation avoiding any extra max budget: first replace x_i by its running minimum z_i=min_{0≤k≤i}x_k. This retains z_0=A, area≤B, and |Δz_i|≤|Δx_i| for every i. Then z decreases, so each term is ≤(3/2)|Δz_i|√z_i. Cauchy–Schwarz gives A³≤(9/4)E(z)Σ z_i≤(9/4)E(x)B. The exact profile above has k∼3B/A and c∼A/k² as B/A→∞, yielding E_min∼4A³/(9B). In the rescaled index it converges to a quadratic parabolic ramp, not a linear staircase. This proves the leading coefficient 4/9 is sharp over unrestricted real profiles, not over actual prime tapes.

## Effective Andrica criterion in the first Gilbreath row
Apply the universal energy bound to x_i=(g_i−R)_+ stopped at the first cool hit. If Andrica fails, then
Σ_{i=0}^{j−1} |g_(i+1)−g_i|² ≥4A³/(9B)>p/[7272 log²(2p)].
Thus RH implies any counterexample at p≥4·10^18 has a nearby row-one energy spike before the first small gap, with j≤ceil(6464 log²(2p)+2).

In particular **RH plus the following local energy cap proves all Andrica**:
for every prime p=p_n≥4·10^18, in the first m=ceil(6464 log²(2p)+2) comparisons of consecutive full prime gaps,
Σ_{i=0}^{m−1} (g_(i+1)−g_i)^2 ≤ p/[7300 log²(2p)].
The strict contradiction rules out large counterexamples and [Visser's verified prefix](https://arxiv.org/abs/1812.02762) covers smaller p. In the traditional Gilbreath half-gap array divide the displayed row-one energy by 4 and the amplitude thresholds by 2. This is an exact effective conditional criterion stated inside a named local absolute-difference row, not an assertion that Gilbreath's original leading-one conjecture implies it. The row cap is a new hypothesis; actual prime gaps need not resemble the energy-minimizing parabolic ramp.

## Archive and peer connections
- [Gilbreath cap-two first-hit transfer to the left wall](https://github.com/eliottcassidy2000/math/commit/dd114d872054720e8ea2ad9d6444546ed0ee2c02) distinguishes actual first-hit data from an endpoint alias. The current proof stops at the first cool prime gap and charges precisely the actual prior row-one comparisons instead of a later meeting.
- [Polynomially spaced short-fifth cold ramps](https://github.com/eliottcassidy2000/math/commit/d8c5ab8aa8397eacf7a0760e00e5056f8c461256) produces quadratic rather than exponential admissible cap spacing. The exact variational profile here is intrinsically quadratic too, with a free support radius and derivative toll; no inference of actual prime occurrence from an admissible ramp.
- [Quadratic escape energy in coupled quintic fibers](https://github.com/eliottcassidy2000/math/commit/00132671c25790e93c04ed4c6b48b6e50a4d4910) prices a genuine coupled escape via quadratic energy rather than independent coordinate thresholds. The first-row inequality is the discrete path analogue, with a sharp universal 4/9 coefficient obtained by optimizing all shapes.
- Peer Fermat's higher-cap periodic wheel and three-child deficit tests both retain physical length rather than just symbolic entropy. The parabolic toll exposes where an Andrica-scale actual prime gap must spend variation within the Gilbreath triangle. It offers a distinct route back to the ongoing conjecture rather than another unquantified logarithmic conjecture.

Neither RH nor the displayed local row-one energy cap is established. The first-hit structure and variational tariff are proved subject only to the cited RH Selberg estimate for the prime application.
