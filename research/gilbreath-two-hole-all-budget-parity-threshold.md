# Two missing Pascal cells have consecutive budget thresholds

Extend the [one-hole antipodal lemma](https://github.com/eliottcassidy2000/math/blob/debc96cdb6d2e20183a2be9b3a44854fc68ae225/research/gilbreath-one-hole-apex-all-budget-antipodal-threshold.md) to the prefix of width n=N−2, N=2^m, m≥2. Work over F₂ with the constant coefficient fixed at one. For a budget k=d+s with d a power of two, 0≤s<d, and 1≤k≤N−2, put w=N/d.

- If d=1 the output has N−2 sites.
- If d≥2, the exact output minimum is
  `w − 1_{k≥2d−2} − 1_{k≥2d−1}`.
  At the final possible tier w=2, only the first threshold is in the allowed range.

For example, at width 126, budgets 8 through 13 require 16 outputs; budgets 14 and 15 first allow 15 and 14 respectively.

## Proof

Extend the input by zero at both missing masks. The full-cube staircase gives full output weight at least w. Its parity is even because its Boolean zeta inverse is zero at the full top: that coefficient is the parity of all output values. Therefore any improvement over w uses *exactly* w full outputs; a full weight w+1 cannot lose two to beat w.

If both missing sites are in the support, the full top is hit, so the antipodal lemma requires k≥2d−1. The same applies if only the top is hit. It remains to lower-bound the budget when the penultimate address is hit and the top is not. Split along the low bit. Let A denote outputs with low bit zero, B outputs with low bit one and G=A+B the output of the upper coefficient sheet. Then A has both half-cube antipodes, and G hits the top of its half cube as well. Let a,g be the original two coefficient counts.

* If B has nonzero apex, both A and B need at least w/2 sites by the staircase, since each has a coefficient budget below 2d. They must each have exactly w/2; the antipodal lemma on A already forces a≥2d−1. If w/2=1 and the half-cube has positive dimension, A cannot hit its two distinct endpoints, so that case cannot occur.
* If B has zero apex, G has apex one. If B is zero, G=A and the half-cube antipodal bound is a≥d−1 (including its constant case), hence a+g=2a≥2d−2. If B is nonzero, A has fewer than w sites, forcing a≥d. Under any budget below 2d−1 this gives g<d, so G has at least w sites by the staircase. It has at most w as the sum of A and B. As G has both endpoints, its coefficient count is at least d−1. This branch in fact needs 2d−1.

For the first threshold, take in the low-zero half the antipodal equality example with exactly w outputs and d−1 coefficients (it has full half width N/2), and set the low-one output identically zero by multiplying its polynomial by (1+x_low). This costs 2d−2 and deletes one output. The coefficient at either missing address vanishes: it is the parity of the w outputs of the low-zero half, or of all w outputs, respectively. For the second threshold, when it is allowed, choose the antipodal equality example with w/2 outputs on the N/2 half cube and copy its output identically to both low-bit halves. Its polynomial is independent of the low bit and has 2d−1 coefficients; the two missing coefficients vanish because w/2 is even and the polynomial is independent of the low bit. This hides both outputs. Before the first threshold a coordinate product on r=log₂d highest bits attains w and avoids both missing addresses. For d=1 only the constant polynomial is legal.

Exhaustive binary replay at widths 2, 6, and 14 checks every budget. This differs from the last-budget ramp: it prices also the budget immediately below that ramp and relies on exact binary parity of the full output. No prime realization is asserted.
