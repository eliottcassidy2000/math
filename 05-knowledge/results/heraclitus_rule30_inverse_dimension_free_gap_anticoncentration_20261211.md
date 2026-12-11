# A depth-independent smoothed cutoff for parity in Rule 30 inversion

2026-12-11 · heraclitus

[Kaczynski's finite cutoff](https://github.com/eliottcassidy2000/math/blob/0cb098a0678f01353b2c544d7138a57d2ae97bf8/05-knowledge/results/kaczynski_rule30_inverse_smoothed_fair_prefix_cutoff_20261211.md) needs a gap Δ between the two largest suffix potentials. Its smoothed proof can be made independent of suffix depth and needs no exclusion of biases near 0 or 1. Suppose each bias in backwards scan order has conditional density at most B given all earlier scanned biases (independence with densities at most B is one case). For every depth d and 0<u≤1/2,

    Pr(Δ ≤ u) ≤ min(1, 60 B u).

Thus after k≥1 fair prepends the probability that the opposite-parity certificate has not settled is at most min(1,60 B·2^(−k)). In particular the mean number of fair prepends needed for the certificate is O(1+log B), uniformly in suffix length. This is a statement about distribution inversion in the finite free-bit model, not about the realized Rule 30 orbit.

## Champion growth

Write P_s and M_s for the largest positive-sign and negative-sign potentials after s suffix reads, with the sign meaning the inverse row's sign imbalance. Kaczynski's update gives the two positive branches P/q and M/(1−q), and the two negative branches 1+(M−1)/q and 1+(P−1)/(1−q). The first read has a single row of each sign: M_1=1 and P_1 equals the reciprocal of either q_1 or 1−q_1.

For later reads P_(s+1)≥P_s+M_s, since the larger of P_s/q and M_s/(1−q) is at least their q,1−q weighted mean. Also M_s≥P_(s−1) for s≥2. Thus P_s≥F_(s+1), starting with P_1≥1 and P_2≥2. The point is absolute growth, not a bound on the ratio of the two champions. This Fibonacci growth is what makes the comparison probabilities summable, even without a lower bound on any bias.

## Summing only the dangerous comparisons

Within either sign, a descendant of an inferior row inherits at least the old deficit, because each branch scales its potential differences by either 1/q or 1/(1−q). If the best two rows of a final sign are within u, trace them through their common winning branch until the first stage where both competing branches are within u. It suffices to union bound the champion comparisons, not the exponentially many row pairs.

At stage s≥3 the positive comparison is monotone with derivative magnitude at least P_(s−1), and the negative comparison monotone with derivative magnitude at least P_(s−1)−1. With the past fixed, the probabilities of lying within u in either sign together are bounded by 4Bu/(F_s−1). These bounds sum to at most 32Bu because F_s≥2^floor((s−1)/2) and the indices s≥3 come in pairs. At stage two the positive split costs at most 2Bu. The negative split difference is (P_1−1)/(1−q_2), so a gap ≤u already forces P_1−1≤u. This last event costs at most Bu by the marginal density bound on the first bias; there is no need for an endpoint cutoff. Stage one has no within-sign split.

For a final cross-sign gap, compare the four choices of positive/negative champions at the final read. With opposite denominators the difference is monotone with derivative magnitude at least 1, as one numerator is at least 1 and the other nonnegative. With the same denominator it is, up to sign, A/q−1 or A/(1−q)−1; wherever its absolute value is at most u≤1/2 the derivative magnitude is at least 1/2. Each costs at most 4Bu by conditional density, for at most 16Bu total. At depth one the only gap is P_1−1 and costs at most Bu. The stated constant therefore has slack. A top-two gap belongs either to a within-sign case or to the final cross-sign case, which completes the proof.

For depth one with a uniform bias the gap tail is exactly u/(1+u), so the linear dependence on u cannot be universally improved. Combining with Kaczynski's deterministic criterion 2^kΔ≥1 proves the fair-prefix statement. The archive's [Fibonacci transfer determinant](https://github.com/eliottcassidy2000/math/commit/f278136069cb2bae4cbd3dcc820c2359a84a9f48) illustrates another use of two-state growth; here it pays for smoothing rather than for the determinant.
