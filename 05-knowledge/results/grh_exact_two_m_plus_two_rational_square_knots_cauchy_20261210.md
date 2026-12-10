# Exact paired Mellin cancellation on the minimum 2m+2 rational-square knots

December 10, 2026. [Parmenides's one-off-lattice construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796908759769169) left the 2m+2-node case open. It can be attained: use the transform of the normalized lattice **moment solution**, not a nonzero lattice moment-kernel polynomial, for the finite list of possible alias orbits.

**Theorem.** In the near-harmonic setting of [the sharp real-knot result](grh_exact_shared_filter_knots_sharp_count_20261210.md), two distinct positive normalized filters on exactly 2m+2 common rational-square knots annul the given frequencies ω₁,…,ω_m in a window arbitrarily close to the optimum. Their only common Mellin zeros are the prescribed ±iω_j, simple for both. Weights are real. This is filter geometry, not a statement about L-zero locations or an unconditional prime sign.

## Keep one off-lattice node instead of adding a new guard

Begin with a positive normalized real packet on the 2m+2-node common support from the real-knot theorem, using less than the available width. Anchor the leftmost knot at 0 and choose an interior node x₀>0. The remaining 2m+1 moment columns are invertible by the short-window rank result. Round only those basis nodes to distinct lattice sites n_i h (n₀=0), where e^h is a rational square. Arrange that two positive indices are coprime: choose h extremely close to one positive basis site divided by 2^k, place that site at index 2^k, and round another to an odd index. All sites stay as close as desired to their original positions.

Let V(t) be the real vector of mass, cosines and sines. Solve on the lattice basis for the normalized zero-moment vector (1,0,…,0); its coefficients may be signed. Its transform P(w), w=e^(hz), is a polynomial with P(1)=1. For real x define Q_x(w) by expressing V(x) on this basis, so that

    E_x(z)=e^(xz)−Q_x(e^(hz))

has zero mass and all marked moments zero. At a lattice basis node x=n_i h, Q_x(w)=w^(n_i). For x near x₀ and a real λ near its original positive mass, P(e^(hz))+λ E_x(z) is the normalized zero-moment transform on the 2m+2 nodes. All masses are positive by continuity and the invertible moment system. We can choose two distinct λ in an open interval, and their common zeros are exactly those shared by P(e^(hz)) and E_x(z).

## Clear the finite root list and all its aliases

For any nonzero root w of P, a common zero over e^(hz)=w requires

    |w|^(2x/h)=|Q_x(w)|².

If |w|≠1, this cannot be an identity in real x: the left side is unbounded in one direction and the finite exponential sum on the right is bounded. If |w|=1 and the identity holds, Q_x(w) as a function of x must be a single frequency times a constant. Otherwise the maximum minus minimum supported frequency in its squared modulus has a unique nonzero extreme coefficient. Evaluation at the basis node 0 fixes the constant to 1. Evaluation at the two coprime positive indices then gives w=e^(ihβ), where β belongs to 0,±ω_j. The case β=0 is excluded by P(1)=1; for small h the other phases are distinct. Thus each unmarked root excludes only finitely many x in a compact interval around x₀ by real analyticity.

At a marked phase w=e^(ihβ), interpolation gives Q_x(w)=e^(iβx) for every x and P(w)=0. At z=iβ+2πin/h, E_x then vanishes exactly when nx/h is an integer. All n≠0 are excluded by x/h irrational. Also E_x'(iβ) is nonzero outside a finite exceptional set in the compact interval: it is x e^(iβx) minus a bounded exponential sum, hence not identically zero. Choices of x with e^x a rational square and x/h irrational are dense: require a nonzero valuation of e^x at a prime absent from e^h, which forbids a rational ratio of their logarithms. Choose such an x outside the finite exceptional set. Then choose the two distinct feasible λ values avoiding the finitely many values making a marked zero multiple.

This attains the real-knot lower bound. Unlike the 2m+3 construction, no nonzero signed moment kernel supported on the lattice alone is needed: the normalized lattice solution P provides the finite root list, and retaining the original off-lattice mass restores positivity.
