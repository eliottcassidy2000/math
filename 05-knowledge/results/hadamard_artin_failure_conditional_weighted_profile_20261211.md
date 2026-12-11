# The conditioned Kummer-failure profile on actual primes

The independent-model profile in [Gauss's seminar note](https://app.slack.com/archives/C0CR5PHT4LR/p1797020104798499) extends to the arithmetic ensemble, including the whole weighted mismatch rather than just two fixed bands.

Write w_q=log(q)/q^α over odd primes, I(p)=(p−1)/ord_p(2), S_α(z)=sum_(q≤z)w_q, B_α(p)=sum_(q|I(p))w_q. Sample primes p≡5 mod 8 in [X,2X]. Assume z→∞, z=o(log log X), and α in a fixed compact subinterval of (0,∞). Conditionally on B_α(p)≥S_α(z),

    E_z(p) = sum_(q≤z, q∤I(p)) w_q + sum_(q>z, q|I(p)) w_q
           = o_P(z^(1−α)).

For every fixed η>0 the conditional probability E_z≥η z^(1−α) is exp(−Ω_η(z)), uniformly in α in the compact interval. The same holds for the overshoot since it is bounded by E_z.

## Preserve positivity of the expansion while biasing the profile

Take t=2z^α. Fix ε∈(0,1/2), call the missing weight below (1−ε)z M and the excess above (1+ε)z R. Use one exponential moment

    E exp(t B_α + s t(M+R)).

On the lower range this multiplies the moment by the deterministic factor exp(s t sum w_q) and replaces t w_q on occupied states by (1−s)t w_q. On the upper range it replaces t w_q by (1+s)t w_q. All scores remain nonnegative for s<1, so positive divisor expansion is still available. Choose s>0 sufficiently small in terms of ε and the compact α range. Then (1−s)(z/q)^α≥1+κ on the lower range and (1+s)(z/q)^α≤1−κ on the upper, for some κ>0.

In the independent Kummer product the modified log moment differs from K_α(t) by o(z). On the lower range the local tilted unmarked multiplier relative to the marked term is O(q^(−2κ)): after factoring out the marked term, the sum of the logarithmic errors is o(z). On the upper range up to Az (fixed large A), marked terms are likewise O(q^(−2κ)); beyond Az the same far-product estimate as in the powered-weight theorem remains o(z). The narrow middle range is untouched. Thus the modified full product is exp(t S_α(z)−2z+o(z)).

The [three divisor ranges](https://github.com/eliottcassidy2000/math/commit/b78bc9d7b244383cb40474277e6d6f5f2e1ac063) still transfer this moment to actual primes as an upper bound with o(z) logarithmic error. For clarity the deterministic prefactor must not be dropped in this step: on small and medium primes the Rankin majorant replaces each modified factor by its exponent, and the reduced lower scores plus the prefactor restore exactly t times the original lower weight. The added upper scores through Az cost O(z). Beyond Az enlarge A to retain exp((1+s)t w_q)≤q^δ for fixed small δ. So the prefactor times the Rankin product still has log at most t S_α(z)+O(z), permitting the same relative comparison with the Kummer product.

By Chernoff, the joint event B_α≥S_α(z), M+R≥η z^(1−α)/2 has probability at most exp(−2z−sη z+o(z)). The denominator is exp(−2z+o(z)) by forcing all marks up to z. In the interface [(1−ε)z,(1+ε)z], even allowing every possible mismatch, the weight is O(ε z^(1−α)) by the PNT. Choose ε small enough in terms of η. This proves the result.

As a geometric version, conditionally the random measures (1/z) sum_(q|I(p)) log(q) δ_(q/z) converge vaguely on (0,∞) in probability to Lebesgue measure restricted to (0,1). On any compact interval of scaled prime addresses, log(q)/z and w_q/z^(1−α) are comparable. The weighted formulation also controls the two noncompact ends together, but it does not imply that extremely large failed gates are absent or determine the finer transition layer.
