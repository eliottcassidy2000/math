# All valuation layers of the marked deck lift have a Poisson maximum law

The [top-rung law](./euler-riesel-top-rung-poisson-shock-law.md) extends to all layers, including the even integral clock of the [fixed-lift census](./hadamard-riesel-even-deck-lift-period-exception-four.md). For each source prime p^a exactly dividing d, put m_p=d/p^a. For each j=0,...,a−1 use independent Poisson points of intensity 2 log(p) m_p p^j. A point samples a vector W with independent entries: W_q is the exponent of the additive order of a uniform residue modulo q^a_q for q≠p, and W_p is the exponent of the additive order of a uniform residue modulo p^j. Here a_q=v_q(d). Equivalently,
```
Pr(W_q ≤ b) = q^(b−a_q)       (q≠p, 0≤b≤a_q),
Pr(W_p ≤ b) = p^(min(j,b)−j) (0≤b≤a).
```
Thin by the exact vector labels and pool counts of identical labels. For each prime p and each s=1,...,a−1, subtract 2 log(p) from the rate of the singleton vector W_p=s, all other W_q=0. This is legal: source p alone supplies that label at rate 2 log(p)(a−s)(p^s−p^(s−1)). The other coordinates vanish with probability 1/m_p, while for j≥s the mass at W_p=s is (p^s−p^(s−1))/p^j. All reduced rates are therefore nonnegative.

**Law:** for a seam point of order n, take the coordinatewise maximum of all valuation labels of the remaining Poisson points and the deterministic valuation vector of n/rad(n). This gives the exact joint law of period valuations for a uniform lift in that marked fiber. A stride k|d is allowed iff the deterministic floor fits. If it does, the probability that no uncorrected point violates the upper bounds b_q=v_q(k) is the exponential with logarithm
```
− Σ_(p^a || d) 2 log(p) [m_p Σ_(j=0)^(a−1) p^j − gcd(m_p,k) Σ_(j=0)^(a−1) p^min(j,b_p)].
```
Lowering the singleton rates adds 2 log(p) max(0,a−1−b_p) at p. These are exactly the seam-image terms in the [marked fixed-count formula](./hadamard-riesel-no-gaps-in-marked-deck-lift-periods.md) after division by the total fiber size. Lower-orthant probabilities determine the full joint law.

Thus the **entire** vector of period valuations, or of valuation deficits, is positively associated, as each coordinate is a monotone function of the independent label counts, in the same direction. Moreover all marked seams can share the same random counts: changing the seam changes only the deterministic floor. Equivalently the distribution for order n is the least common multiple of n/rad(n) with a random period drawn from the zero fiber. This couples the period statistics, not the actual geometric lifts.

At d=4 the only potentially positive singleton rate is exactly canceled, so the floor dictates the entire period. At d=45 the entire 3-axis below the floor is a real stochastic layer for seams whose order is not divisible by 9, but is removed deterministically for order divisible by 9. This is an exact finite probability law, not an arithmetic Riesel covering.
