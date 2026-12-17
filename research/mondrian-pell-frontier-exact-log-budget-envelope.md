# Exact limiting log-budget law for a finite Mondrian Pell frontier

The [finite-orbit frontier reduction](https://github.com/eliottcassidy2000/math/commit/b8ef0c36bb9c2d1ba6a67b27983a6fd0e526aab3) reduces eventual best aspect to finitely many Pell packets, all with the same return unit ε>1. This yields a precise log-budget law, not merely nonconvergence from the two minimum-gap packets. It is exact once the relevant finite packet bank is specified and does not require searching for all active packets to prove the formula.

Let B be the area multiplier budget for square axis scales, K=672·275, and measure relative aspect error by |d|/min(672x²,275y²), where d=672x²−275y². For packet i of nonzero norm d_i put α_i=√672 x_i+√275 y_i and normalize its log phase a_i=log(α_i) modulo ℓ=log ε. Shifting the seed by a power of ε allows 0≤a_i<ℓ and does not change the eventual packet. Write t=¼ log(16KB), and let δ_i(t)=(t−a_i) mod ℓ in [0,ℓ). Then away from the finitely many phase boundaries, the rescaled best error satisfies
[
\sqrt{KB}\,{\rm error}_{\rm best}(B)
= h(t)+o(1),\qquad
h(t)=\min_i |d_i|\exp(2\delta_i(t)).
]
Inside every open arc between consecutive phases, all terms grow by the same factor exp(2Δt), so their ordering is constant. A possible change of winner only occurs at a packet arrival. Therefore retain just the left-hand winner at each phase interval, and record its start and end levels h_−,h_+. If t has uniform limiting phase (e.g. log B is sampled uniformly over an interval growing to infinity), the limiting density of the rescaled error at a positive x is exactly
[
\frac{1}{2\ell x}\sum_{\rm arcs} {\bf1}\{h_-<x<h_+\}.
]
In particular the mean on this scale is the sum of h_+−h_− divided by 2ℓ. A finite-prime valuation mark restricts a Pell orbit to a periodic subset of its integer exponents, since the integral return matrix is invertible on every finite quotient. Replace ℓ by a common multiple of the resulting marked periods times ℓ, and include each allowed residue as its own arrival phase. The same formula applies to any finite bank within that marked problem. This does not assert that the unmarked norm cap applies under a new valuation condition.

## Proof and boundary issue

The exact packet identities give xy=(α²−d_i²/α²)/(4√K) and the shorter normalized side equal to (α²−2|d_i|+d_i²/α²)/4. Hence at large α the budget arrival threshold differs from α=(16KB)^(1/4) by a relative O(α^−4) error. Away from the corresponding shrinking neighborhoods of the arrival phases, the affordable packet member is exactly α=exp(t−δ_i(t)). Its aspect error, rescaled by √(KB)=exp(2t)/4, tends uniformly to |d_i|exp(2δ_i(t)) on each compact subarc. Finite shape exclusions lose only finitely many iterates, and finitely many packets make the shrinking exceptional phase neighborhoods negligible in log-period averages. If two packet terms tie inside an arc, their limiting values agree throughout that arc; the formula does not claim identical exact winners at a tie. Changing variables Δt=(log x−log h_−)/2 on each arc gives the stated density and mean.

This is a logarithmic rounding law for square-scale stretches. The additive Bézout rounding uses uniformly spaced shorter sides instead and is not the same distribution.
