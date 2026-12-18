# A phase transition for weighting repeated prime-phase resets

Changing the physical period from six to twelve lowers both the [local seam cost and the large-prime clock](https://github.com/eliottcassidy2000/math/blob/0913b7ad160f2a6f14042b1f533f91b8bd0bda1b/research/riemann-gilbreath-period-twelve-breaks-six-period-reset-bound.md). To distinguish a few repeatedly reset primes from many briefly reset ones, let R_p(N) be the minimum number of phase resets for eligible prime p over N selected windows of a fixed periodic tape. Set
```
 S_q(N)=Σ_p R_p(N)^q,   q≥0,
```
with a zero contribution from R_p(N)=0 even when q=0. Let C and H be the leading and linear constants of the [finite-prefix reset theorem](https://github.com/eliottcassidy2000/math/blob/3c27575468210a65204900ef872cbae1cb1f4fbb/research/weil-gilbreath-finite-prefix-reset-second-term.md), and ρ_p the corresponding long-run rate at one prime (zero if excluded or globally reusable).

**Fixed exponents.**
```
 0≤q<1: S_q(N) ~ C κ_q N/log N,   κ_q=Σ_(r≥1) r^q/[r(r+1)].
 q=1:   S_1(N) = C N log log N + H N + o(N).
 q>1:   S_q(N)/N^q → Σ_p ρ_p^q.
```
In particular the number of primes making any reset at all is asymptotic to C N/log N. For concave weights q<1, the ordering by leading coefficient of the named tapes is still exactly the ordering by C; changes to any fixed finite prime bank are invisible at every inverse-log order. For convex weights q>1 the ordering is instead determined by the exact rates at individual primes, including the small guards.

**Critical window.** For fixed real β and q_N=1+β/log N,
```
 S_(q_N)(N)
 = e^β N [C log log N + H + C ∫₀¹ (e^(−βu)−1) du/u] + o(N).
```
This gives an explicit finite response when the penalty changes by only O(1/log N) at the linear exponent.

## Proof below the transition

Use A, t_a=A/(k d(a)) and the fixed unit residue classes as in the [inverse-log reset expansion](https://github.com/eliottcassidy2000/math/blob/16f9c0abac13e480307f4d56e2e30765a9b1b6d5/research/gilbreath-finite-prefix-reset-all-inverse-log-orders.md). A greedy phase segment has length p/t_(p⁻¹)+O(1), uniformly in its starting position. Choose Y=N/(log N)^K. For p>Y the number of exits is floor(tN/p), except in O(1)-width intervals centered at tN/j for j=O((log N)^K). The total discrepancy after taking a fixed power is still polylogarithmic, because both the number of exceptional integers and the size of the floors are polylogarithmic. There are no resets for p>D N for some fixed D.

For p≤Y, the bound R_p(N)≪N/p and the sum over all integers give total O_q(N^q Y^(1−q)), negligible to a prescribed inverse-log order if K is large. For p>Y apply the [fixed-modulus prime number theorem with its classical error](https://www.math.tau.ac.il/~rudnick/courses/sieves2015/fixed%20progressions.pdf) by partial summation in each residue class. The step function floor(t/x)^q has polylogarithmic variation on [Y/N,D] and has integrable logarithmic moments down to zero for q<1. The entire expansion is consequently, for any fixed m,
```
 S_q(N) = N Σ_(j=1)^m T_(q,j)/(log N)^j + o(N/(log N)^m),
 T_(q,j) = mean_a ∫₀^∞ floor(t_a/x)^q (−log x)^(j−1) dx,
```
again interpreting floor zero as zero when q=0. The integrals exist because q<1; the small-x contribution to each restored integral is O((log N)^(−K(1−q)) times a power of log log N). The interval with floor(t/x)=r has length t/[r(r+1)], proving T_(q,1)=C κ_q. In particular, among primes that make a reset, the limiting fraction making exactly r resets is 1/[r(r+1)], independent of the tape. For a fixed r use the same exceptional-interval argument for the indicator of that step.

## Proof above and inside the transition

For q>1, R_p(N)/N→ρ_p for every p. Also R_p(N)/N≪1/p uniformly, since R_p(N)=Nρ_p+O(1), ρ_p≪1/p, and actual resets vanish for p>D N. Dominated convergence gives the displayed limit.

In the critical window, replacing R_p(N) by Nρ_p for p≤D N costs O_β(1) per prime after taking q_N powers. For positive values this follows from the mean value theorem with the derivative uniformly bounded between a fixed positive lower bound and O(N); the remaining cases have both values bounded since their original difference was O(1). Hence the total error is o(N). Dropping N<p≤D N from the smooth rate sum likewise costs O(N/log N). Put t(p)=t_(p⁻¹) for p∤A and zero otherwise. Then
```
 S_(q_N)(N) = e^β N Σ_(p≤N) ρ_p^(q_N) + o(N).
```
The difference ρ_p^(q_N)−(t(p)/p)^(q_N) is uniformly summable for large N, by the O(p⁻²) rate error and the derivative bounded by p^ε for fixed ε<1. Its limiting sum is exactly the summable correction making up H. Replacing t(p)^(q_N) by t(p) costs O_β(log log N/log N) in the prime sum. The remaining deviation from the usual weighted reciprocal-prime sum is
```
 Σ_(p≤N) [t(p)/p] (e^(−β log p/log N)−1).
```
The prime number theorem in the fixed progressions gives the limit C∫₀¹(e^(−βu)−1)du/u, after changing variable to u=log p/log N. To justify the endpoint u=0, the integrand factor is O_β(u), and partial summation gives Σ_(p≤N^η)(log p)/p=O(η log N); cutting at u=η and then letting η→0 therefore introduces no error. The usual Mertens constant and the summable correction together give H.

These are observables of independently optimized modular phases on a named tape. They do not assert that any tape is realized by actual consecutive primes.
