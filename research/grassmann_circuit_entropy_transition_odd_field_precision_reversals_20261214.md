# The entropy threshold for Grassmann circuit precision reversals over every fixed larger field

In the [two-plane Grassmann circuit](https://github.com/eliottcassidy2000/math/blob/2f84386da7963096cae69c80d92e987a271fe4c5/research/ramanujan_grassmann_circuit_fixed_gap_but_equal_norm_rank_20261214.md), the binary norm comparison [alternates at every nontrivial layer](https://github.com/eliottcassidy2000/math/blob/9644a2f7eb724ecc6dc5e7de684a2d9e3d8cd0e8/research/grassmann_binary_two_plane_circuit_norm_alternates_every_precision_20261214.md). Over larger fields, early layers do not generally alternate. The [late-run theorem](https://github.com/eliottcassidy2000/math/blob/a0e51406df617f9e4e4bd824572060649f70a4a3/research/hardy_grassmann_odd_circuit_unbounded_late_precision_reversals_20261214.md) establishes unboundedly many late reversals. The transition can be located to **bounded additive error**, with a linear leading term and a logarithmic correction.

Fix \(q=p^f>2\). Let \(\alpha_q\) be the unique solution in \((0,1)\) of
\[
\Psi_q(\alpha):=-\alpha\log\alpha-(1-\alpha)\log(1-\alpha)+\alpha\log q=\log(q-1).
\]
Let \(k=a-1\) for the read modulo \(p^{fa}\), and let \(F(a)\) be original minus dual log-image size, divided by \(f\). The first layer is tied, and \(F(2)<0\). There is an \(O_q(1)\)-width window centered at
\[
k_*(m)=\alpha_q m+\frac{3\log m}{2\Psi_q'(\alpha_q)}.
\]
For \(2\le k\le m-1\) strictly below this window the gap is positive. Strictly above it, the sign is \((-1)^{m+k-1}\). Thus, ignoring zero reads, the number of strict reversals over all prime-power precisions is
\[
(1-\alpha_q)m-\frac{3}{2\Psi_q'(\alpha_q)}\log m+O_q(1).
\]
For \(q=3\), \(\alpha_q\approx0.18929\); for \(q=4\), \(\alpha_q=1/3\) exactly. These are asymptotics at fixed \(q\), not uniform when the field grows with \(m\).

## Two competing positive magnitudes

Let \(c_j\) be the signed number of orbits of size \(q^j\), \(R(z)=\sum_j c_jz^{m-j}\), \(t=q-1\), \(H=q^{m-1}\), and \(B(z)=(-1)^{m-1}R(-z)\). The orbit polynomial in the cited calculation gives
\[
B(z)=
\frac Ht\left[(1+z/H)(1+qz)^m-(1+qz)(1+z)^m\right]
+(-1)^{m-1}t^{m-1}\frac{H-1}{t}\,z(1+qz).
\]
To check this explicitly, temporarily assign the full original support rank \(m\). At every support size \(h\) the rank-one difference then uses \(H_h-qE_h=(-1)^{h-1}\) in the cited formula. Dividing coefficients by \(q^j\) and reversing produces the first bracket by the binomial theorem. At \(h=m\), the original image rank is actually \(m-1\), producing the displayed correction. The formal \(h=0\) binomial term is exactly the rank-zero difference \({m\brack2}_q-{m+1\brack2}_q=-q^{m-1}(q^m-1)/(q-1)\).

The normalized log-image difference is \(F(a)=[z^{a-1}]R(z)/(1-z)^2\). Thus for \(k\ge2\)
\[
F(k+1)=(-1)^{m+k-1}\frac Ht\,P_{m,k} \;+\; t^{m-1}\frac{H-1}{t}\,[t(k-1)-1],
\quad
P_{m,k}=[z^k]\left((1+z/H)\frac{(1+qz)^m}{(1+z)^2}-(1+qz)(1+z)^{m-2}\right).
\]
The second magnitude always favors the original chart, since \(t\ge2\). For \(k=1\) its sign instead favors the dual. Concretely the signed bracket at \(k=1\) yields \(F(2)=(-1)^m(H(m-1)-(H-1)/t)-t^{m-2}(H-1)\), which is negative: for even \(m\ge4\) use \(t^{m-2}\ge m\) and \(H>m\); odd \(m\) is immediate.

## Why the transition has a 3/2 factor

For \(k\le m-2\), expand \(1+qz=(1+z)+tz\). The coefficient of \((1+qz)^m/(1+z)^2\) is
\[
\binom m k\sum_{j=0}^k\binom k j t^j
  \frac{(m-k)(m-k-1)}{(m-j)(m-j-1)}.
\]
The fraction is between \((m-k)(m-k-1)/(m(m-1))\) and one. In any fixed compact subinterval of \(0<k/m<1\) this gives size \(\Theta_q(\binom m k q^k)\), also for \(P_{m,k}\): the subtracted coefficient is at most \((q+1)\binom m k\), while the \(z/H\) term is smaller than a constant multiple of the main upper bound. Divide the two competing magnitudes by \(H/t\). The second is \(\Theta_q(m t^{m-1})\) in this same range. By Stirling the logarithm of the first-to-second ratio is therefore
\[
m(\Psi_q(k/m)-\log t)-\tfrac32\log m+O_q(1)
\]
uniformly on a sufficiently small fixed neighborhood of the crossing. The concave \(\Psi_q\) has its maximum at \(q/(q+1)\); its terminal value \(\log q\) exceeds \(\log t\), so the crossing is unique and \(\Psi_q'(\alpha_q)>0\). Taylor expansion at the displayed \(k_*(m)\) gives a bounded-width window outside which the sign of the ratio comparison is fixed.

There are no remote extra windows. Away below the crossing, the upper bound \(O_q(\binom m k q^k)\) on the absolute first coefficient and the exponential entropy gap imply the second dominates, uniformly even at \(k=2\). Away above it through \(m-2\), the fraction in the coefficient lower bound is at least \(2/(m(m-1))\), and the entropy gap dominates that polynomial loss as well as the subtracted term. At \(k=m-1\), the alternating sign is positive, and both contributions favor it: the coefficient of the first difference without \(z/H\) is \(m(q-1)^{m-1}-q>0\), directly from the top binomial term. This proves the global pattern claimed outside the transition window.

Since \(R(1)=0\), the physical comparison is constant after \(a=m\); evaluating the derivative gives the normalized plateau \(t^{m-2}[(mq-2q+1)(H-1)-t]>0\). Between sampled precisions \(fa\) and \(f(a+1)\), the physical log-image difference interpolates linearly, because the valuations in this norm are all multiples of \(f\). There are no extra reversals between samples. Counting the alternating part and allowing bounded changes in the transition window proves the reversal-count formula.

The [binary Smith alternation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/9978f02717e4dc04b9d951d210ef6ff56fe33748/abstract-concepts/grassmann-binary-circuit-sharp-smith-alternation.md) isolates the full-support correction. Here it competes with an entropy-sized binomial term instead of being dominated at every layer. As checks, the exact integer orbit formula at \(m=400\) gives 321 reversals over \(q=3\), 263 over \(q=4\), and 221 over \(q=5\) (zeros ignored); the respective asymptotic expressions rounded to integers give 321, 262 and 221. The comparisons are for finite framed actions, not a cross-prime gluing construction.
