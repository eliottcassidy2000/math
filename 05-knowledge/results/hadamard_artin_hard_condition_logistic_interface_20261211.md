# Exact logistic interface under hard conditioning on arithmetic primes

The [tilted arithmetic interface](https://github.com/eliottcassidy2000/math/commit/a46351660da986ae2fb88983ae240b3548aa2686) survives hard conditioning. This transfers the mechanism of [Kaczynski's independent-model result](https://github.com/eliottcassidy2000/math/commit/1f26573fd48d2271319201f2723ad845f7e612d4) using a narrow recentering window and relative positive-moment comparisons, without requiring a local limit theorem.

As before p is drawn from primes p≡5 mod 8 in [X,2X], B is its actual base-2 failure budget with weights w_q=log(q)/q^α over odd primes, u=S_α(z)=sum_(q≤z)w_q, z=o(log log X), z→∞, and α ranges in a fixed compact subinterval of (0,∞). Put n_z=z/log²z, y_q=(q−z)log z/z. Under the hard condition B≥u the random measure

    (1/n_z) sum_(q|I(p)) δ_(y_q)

converges vaguely in probability to density 1/(1+exp(2α y)); for varying α this means tracking that density. Fixed positive deviations for a fixed continuous compactly supported test function have conditional probability exp(−Ω(n_z)).

## Find the tilt without losing the interface address

Let K(t) be the independent Kummer log moment, and set t_s=2z^α+s z^α/log z for bounded real s. Write π_s(y)=1/(1+exp(2α y−s)). The PNT and logistic odds calculation give, uniformly for bounded s,

    K'(t_s)−u = (z^(1−α)/log z) [s/(2α)+o(1)],
    K''(t_s)  = z^(1−2α) [1/(2α)+o(1)].

For the first expression the scaled interface integral is integral(π_s−1_(y≤0))dy=s/(2α), by reflection at s=0 and differentiation in s. The variance integral is integral π_s(1−π_s)dy=1/(2α). Weights in compact y intervals are (1+o(1))log(z)/z^α and the prime count scale is n_z. To justify passing to the whole line, on [z/A,Az] the wrong-state probabilities and variances are O(exp(−c|y|)), and each unit y-slab contains O(n_z) primes. Above Az the bound ρ_q exp(t_s w_q)≪q^(−2+κ) for a fixed small κ gives negligible weighted first and second moments by summing over integers. Below z/A split at sqrt(z): below sqrt(z) the wrong-state odds are exponentially small in z raised to a fixed positive power; from sqrt(z) to z/A they are O(q^(−M)) for any prescribed M after choosing the fixed A large enough. This controls the low-prime end even when z^(1−α) tends to zero.

Put δ=z^(1−α)/log³z and choose t_+ so that K'(t_+)=u+δ. The first asymptotic sandwiches t_+ between t_(−s),t_s for any fixed s>0, so t_+=2z^α+o(z^α/log z). The address y_q therefore does not shift at leading order.

## A window with negligible untilting cost

Under the model tilt t_+ the variance is O(z^(1−2α))=o(δ²). This concentration also transfers to the arithmetic tilt without differentiating a pointwise approximation. For any fixed λ, the relative moment comparison applies both at t_+ and at t_++λ/δ: these parameters lie in the same bounded s window. A second-order Taylor bound with K'' shows that the arithmetic tilted moment of exp(λ(B−u−δ)/δ) tends to 1. Using large fixed positive and negative λ proves that the tilted probability of u≤B≤u+2δ tends to one.

The perturbed interface comparisons of the previous note hold at t_+ as well, giving an exponential bound exp(−c n_z) for a fixed deviation under the arithmetic tilt. To untilt from any such event within B≥u costs at most exp(2t_+δ)/(1−o(1)) relative to the window in the denominator. Since t_+δ=O(z/log³z)=o(n_z), the deviation bound survives. This proves the hard-conditioned profile. No claim about individual very large failed gates follows.
