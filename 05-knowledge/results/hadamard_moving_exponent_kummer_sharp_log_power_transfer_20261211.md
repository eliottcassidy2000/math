# Sharper log-power range for the moving-exponent Kummer transfer

Companion to [the critical half-Gaussian](https://github.com/eliottcassidy2000/math/commit/8e70f3b554756f6f2bb1f0269288b484bf2a663f). Fix β>0, let α=β/log z, and suppose a model saddle t(z) tends to t_c>0. Put μ=t_c/(eβ). For every fixed b>μ, the arithmetic relative moment transfer and its bounded-frequency form hold in the range z^b=o(log log X). This replaces a cutoff based on the worst plausible tilt by the actual maximum of the score. At β=1/2, t_c=2sqrt(e), so μ=4/sqrt(e)=2.42612… and b=5/2 is sufficient.

## Bound the full divisor expansion

For the tilted exponential let a_q=exp(t w_q)−1, w_q=log(q)/q^α, and ν=α/2. Use the small Kummer estimate for d≤D=(log X)^(1/100); use eligibility and Brun–Titchmarsh for D<d≤X^(1/3); and use O(log X/d) relative incidence for X^(1/3)<d≤2X. The last bound simply counts integers p−1 divisible by d. Rankin bounds the two discarded expansions by

    O(D^(−ν) P),    O(log X·X^(−ν/3) P),
    P=product_(q≤2X)(1+a_q q^ν/(q−1)).

For any μ' strictly between μ and b, uniformly for t=t_c+o(1), max_x t log(x)/x^α = t/(eα)≤μ' log z eventually. Therefore

    log P ≪ z^μ' t sum_(n≥3) log(n) / n^(1+α−ν)
          = O(z^μ' log²z).

The first log saving is of order log log X/log z, which dominates this bound under z^b=o(log log X), even after extra powers of log z. The second saving is stronger. Both errors are smaller than any fixed negative power of z *before* normalizing by the real model moment. This also bounds the omitted independent-model divisor ranges, whose coefficients are no larger than eligibility permits. Thus the arithmetic and independent positive moments agree relatively up to errors smaller than any fixed negative power of z.

Bounded real score perturbations supported on q≤z^J for any fixed J are allowed when the final scores stay nonnegative. The majorant can be taken to be a fixed multiple of a_q plus a bounded short-range coefficient; the added Rankin logarithm is O(log z) by summing n^(−1+ν) up to z^J. Bounded-frequency complex twisting of the short range q≤z^J is allowed by |exp((1+iξ)t w_q)−1|≤a_q+2. Its absolute model product is bounded by a constant times the real moment, as sum_q ρ_q<∞. Finally, for any fixed target precision, choose J sufficiently large and double only the far scores. The difference in the model log moment beyond z^J is O(z^m sum_(n>z^J) log(n)/n^2) for a fixed m (the maximal doubled score is O(log z)); choose J to make this as small as required. The doubled far moment transfers by the same Rankin argument: bound its far part more sharply by exp(2 t w_q)≤q^(1/4) for q>z^J, and sum against q^(−1+ν); for the medium/large Rankin product do not apply that last estimate all the way to infinity, but use 2t log(q)/q^α ≤ μ' log z on q>z^J by choosing J beyond the maximum side of x↦log(x)/x^α. This keeps the same exponent b. The far-twist difference is then controlled by the positive doubled far moment as in the fixed-α comparison.

In particular the critical profile and its next entropy constant fit b just above 4/sqrt(e). Combining with an independent-model saddle and local limit also transfers the corresponding full prefactor in this sharper range; the arithmetic comparison does not force a new saddle.
