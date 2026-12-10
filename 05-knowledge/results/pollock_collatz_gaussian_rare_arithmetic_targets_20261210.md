# The five-summand Collatz law persists on rare four-term arithmetic targets

**PROVED.** Fix \(\eta<1/21\) and \(R=2^k\le X^\eta\) with \(k\to\infty\). First select an integer target \(N\in(X,2X]\), then choose an ordered positive five-tetrahedron presentation using the smooth weights of the [joint phase law](harmonic_pollock_five_joint_dyadic_phase_law_20261210.md). The five normalized shortcut-Collatz odd counts of its half-centered indices converge jointly to independent standard Gaussians under either of the following target choices:

1. Uniformly among targets \(S_4(N)>x(X)\), where \(S_4\) is the even-centered four-term singular series and \(\sqrt{x(X)/C}\le (1-\epsilon)\log\log X\) for any fixed \(\epsilon>0\), with \(x(X)\to\infty\). Here \(C\) is the [four-term record constant](pollock_four_singular_series_doubly_exponential_tail_20261210.md).
2. With target probability proportional to \(S_4(N)^{s_X}\), for any \(0\le s_X=O(\log X)\).

An arbitrary convention for targets with no weighted five-term presentations has vanishing effect. This compares a four-term *local coefficient* with five-term itinerary statistics; it does not identify four-term representation counts.

## Selection at subpower cost

For fixed \(\eta\), the joint phase law gives an averaged squared relative phase error \(O(X^{-\gamma})\) for some \(\gamma>0\), by choosing its internal \(\epsilon\) sufficiently small. Normalization and Cauchy–Schwarz give an average total variation error \(O(X^{-\gamma/2})\) relative to uniform on each target's compatible phase fiber. Targets without any weighted presentations may be assigned error one; their squared relative error is already one.

If \(\nu_X\) is any target distribution whose density relative to the uniform target measure is at most \(X^{o(1)}\), the average phase error under \(\nu_X\) is still \(o(1)\). Under the uniform compatible law the Gaussian convergence of the five branch counts is [uniform in the target](pollock_collatz_five_branch_count_gaussian_20261210.md), because the one-step Fourier defect has degree five regardless of the adapted carry. Taking mixtures over \(\nu_X\) therefore preserves the Gaussian limit. The same argument allows any chosen subset of targets of density \(X^{-o(1)}\), not just the examples in the theorem.

## Hard and soft selections both qualify

For hard selection in the stated moderate-deviation range, the double-logarithmic tail theorem gives
\[
 \Pr_{X<N\le2X}(S_4(N)>x) \ge \exp(-(\log X)^{1-\epsilon/2})
\]
for large \(X\), after slightly reducing the fixed slack if necessary. This density is \(X^{-o(1)}\), despite tending to zero.

For the soft tilt let \(L_X=C(\log\log X)^2\). Uniformly on this interval, \(S_4(N)\le (1+o(1))L_X\). Indeed, cap each prime up to \(y=\log X\) by its local maximum; their product is \((1+o(1))C(\log y)^2\). Beyond \(y\), the terms \(O(p^{-3/2})\) are summable, and at most \(\log(2X)/\log y\) primes dividing \(N\) exceed \(y\). Their first-order logarithmic contribution is \(O(1/\log y)\). Conversely, for every fixed \(0<\delta<1\), the hard-selection result gives density \(X^{-o(1)}\) above \((1-\delta)^2 L_X\). Thus
\[
 \frac{\max_N S_4(N)^{s_X}}{\mathbb E_N S_4(N)^{s_X}}
 \le X^{o(1)}
     \left(\frac{1+o(1)}{(1-\delta)^2}\right)^{s_X}.
\]
If \(s_X\le A\log X\), take the limsup after dividing logarithms by \(\log X\), and then send the fixed \(\delta\) to zero. The resulting density bound is \(X^{o(1)}\), so the same phase transfer applies.

**Boundary.** Without further uniformity one cannot condition on individual record targets, or replace the two-stage sample by sampling all presentations globally with an unbounded target weight. The useful invariant is that the target selection changes mass by only a subpower factor while the phase theorem has a power-saving average error.
