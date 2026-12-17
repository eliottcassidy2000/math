# The optimal local recovery exponent with any fixed number of log windows

The [two-window Pell reduction](https://github.com/eliottcassidy2000/math/blob/d85ab97d08f86b4c85351f5dfd9cce938c984d8a/research/heraclitus-twin-triangle-deficit-two-log-windows-pell-recovery.md) extends to every fixed number of windows. The exact best pointwise exponent using m+1 fixed window widths, m≥1, is m/(2m+1) for general nonnegative nondecreasing counting functions. The upper bound below gives particular widths attaining it; the obstruction works for *any* choice of m+1 widths, even if a different choice is made for each m.

Let V(x)=2 C₂∫₂ˣ du/log²u, and let f(t)=A(e^t)/V(e^t)−1. For a fixed h>0 take the lengths
```
H_j = h θ^j,  0≤j≤m,  θ=2^(1/(m+1)).
```
Write B=max H_j and suppose the absolute signed integrals of f over all of these lengths are at most ε at starting points within 4B of t. For t large and ε small,
```
|f(t)| ≪ ε^(m/(2m+1)).
```
All constants may depend on m,h. In the twin-prime case this bounds the triangle deficit divided by N² by O(ε^(2m/(2m+1))+V(e^t)^−2), with the floor/reference conventions of the linked reduction. Thus vanishing of all these fixed-window errors is equivalent to the Hardy–Littlewood triangle bound. No claim is made that any of the new prime window estimates hold.

## Proof of the local estimate

For any large integer Q, choose two different vectors in {0,…,Q}^m whose sums ∑a_j θ^j, taken modulo one, fall in the same one of Q^m equal subintervals. After correcting by an integer and choosing sign we get a positive δ=∑c_j H_j ≤ hQ^−m with ∑|c_j|≪Q. The polynomial x^(m+1)−2 is Eisenstein at 2. Hence the algebraic integer α=δ/h is nonzero. The absolute values of its m other conjugates are O(Q), so its nonzero integer norm implies δ≫Q^−m. This balances the displacement **at every large scale**, not just along a subsequence.

Regard the coefficients as a multiset of signed steps. Whenever both signs remain, move in the direction opposite the sign of the current displacement, choosing either available step at zero. The walk stays in [−B,B]; after one sign is exhausted, it moves monotonically to δ. If F is an antiderivative of f, the increments along this walk are signed tested windows, so
```
|F(u+δ)−F(u)| ≪ ε Q,   u=t or t−δ.
```
The normalized log derivative of V(e^t) is bounded for large t. Monotonicity of A then bounds f(t)+1 by e^(O(δ)) times the forward average of f+1 from above and the backward average from below. Both averages differ from 1 by O(εQ/δ). Therefore
```
|f(t)| ≪ Q^−m + εQ^(m+1).
```
Take Q comparable to ε^(-1/(2m+1)); for ε=0 let Q→∞. If |f(t)| tends to zero, each fixed signed window integral tends to zero as well.

## Sharpness for arbitrary fixed widths

For arbitrary positive H_0,…,H_m write λ_j=H_j/H_0. Simultaneous pigeonholing gives arbitrarily large positive integers b with max_j ||bλ_j|| ≪ b^(-1/m): partition the m-dimensional unit torus into Q^m cubes and use the Q^m+1 multiples of λ. If the resulting b stay bounded along a subsequence then a common exact period exists, and its multiples give the assertion instead. This is the standard [simultaneous Dirichlet principle](https://matwbn.icm.edu.pl/ksiazki/aa/aa16/aa1647.pdf#page=1).

Set g(t)=(c/b) cos(2πb(t−t_0)/H_0) with c small, fixed independently of b. Every H_0 integral vanishes; each other integral is uniformly O(b^(-2−1/m)), since its endpoint phase differs by O(b^(-1/m)) modulo a turn. At t_0 its value is c/b. For large x the function A_*(x)=V(x)[1+g(log x)] has derivative strictly between 0 and 1: g=O(c/b), the log derivative of g is O(c), and xV'(x)/V(x) tends to 1. Turn it into an integer count with unit increments by flooring A_*(floor x) and completing monotonically below a sufficiently large starting point. The change in the normalized function is O(1/V(x)); choose t_0 large enough that it is o(b^(-2−1/m)) throughout the tested neighborhood. This excludes any uniformly better exponent for arbitrary fixed windows, even with unit-increment counts. These are synthetic counts, not anomalous actual primes.

## Concrete tradeoff

Two windows give pointwise exponent 1/3; three give 2/5; four give 3/7. The ratio of triangle deficit to N² accordingly has exponents 2/3, 4/5, 6/7, approaching 1 as the number of windows grows. Each additional window supplies another independent integer coefficient in the short displacement. It also requires a separate prime estimate. The converse obstruction is the same lost-phase mechanism: a single high-frequency oscillation is almost periodic in all the tests at once. Neither the upper nor the lower model establishes a prime cancellation estimate.
