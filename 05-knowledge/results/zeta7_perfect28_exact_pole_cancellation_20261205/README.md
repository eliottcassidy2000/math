# An exact single-value integral on the perfect-28 divisor chart

## Perfect 28 cancels the pole, not the target

Set \(g_d(x)=x^{d-1}/(1-x^d)\), let \(S=\{1,2,4,7,14\}\) be the proper divisors of 28, and define
\[
K(x)=\sum_{d\in S}d^2g_d(x)-28^2g_{28}(x).
\]
The pole coefficient at \(x=1\) of \(g_d\) is \(1/d\), so the pole cancels precisely because \(\sum_{d\in S}d=28\). Moreover the cancellation is positive and can be replayed entirely in polynomial algebra:
\[
d g_d(x)-28g_{28}(x)
=\frac{d}{1+x+\cdots+x^{27}}
\sum_{j=1}^{28/d-1}\sum_{r=dj-1}^{26}x^r.
\]
Thus \(K\) is positive on \((0,1)\), regular at 1, with \(K(1)=(28^2-\sum_{d\in S}d^2)/2=259\). There is no assertion that every pole cancellation requires a perfect number: here perfection provides a natural integer coefficient budget, and the divisibility gives a direct geometric-sum certificate.

With \(t=-\log x\) and \(\int_0^\infty t^6 e^{-nt}dt=720/n^7\), integration of each positive geometric series gives the **exact** identity
\[
\frac1{720}\int_0^1(-\log x)^6 K(x)\,dx
=\kappa\,\zeta(7),\qquad
\kappa=\sum_{d\in S}d^{-5}-28^{-5}
=\frac{17766054}{28^5}>0.
\]
There is no truncation, other zeta value, or unknown residual term. This is an integral representation, not an exact rational evaluation or an irrationality proof.

## Recenter without losing the isolated value

Use the same integral multiplied by \(x^{28j}\) for \(j\ge0\). Each \(d\) divides 28, so it shifts the corresponding sum by the whole number \(28j/d\), giving
\[
m_j=\kappa\zeta(7)-R_j,\quad
R_j=\sum_{d\in S}d^{-5}H_{28j/d}^{(7)}-28^{-5}H_j^{(7)}\in\mathbb Q.
\]
The [previous rank-one Hankel mechanism](https://github.com/eliottcassidy2000/math/commit/6fc3577f9d2c1af862bb48bd9633988f7376b6a0) applies exactly. With \(y=x^{28}\), the weight of \(m_j\) at 1 is \(C(1-y)^6(1+O(1-y))\), \(C=259/(720\cdot28^7)\). Therefore the rational-block-normalized residual upgrades from \(h^{-12}\) to
\[
\kappa\zeta(7)-a_h\sim 7(6!)^2 C\,h^{-14}.
\]
For completeness the Jacobi kernel for weight \((1-y)^\alpha\) is the sum of \((2n+\alpha+1)\binom{n+\alpha}{\alpha}^2\) over \(0\le n<h\); it is asymptotic to \(h^{2\alpha+2}/((\alpha+1)(\alpha!)^2)\). To compare another positive weight with endpoint ratio \(C\), fix \(\epsilon>0\), use \((C-\epsilon)y^{2L}(1-y)^\alpha\le W\) and \(y^{2L}W\le(C+\epsilon)(1-y)^\alpha\) for sufficiently large fixed \(L\). The comparisons near 1 are automatic; away from 1, positivity, regularity and at most power/log growth or decay at zero allow such \(L\). The extremizers compare after shifting the degree by \(L\); send \(\epsilon\) to zero. See [Jacobi norms](https://dlmf.nist.gov/18.3) and [endpoint values](https://dlmf.nist.gov/18.6).

There is a stronger three-slot control. Put \(J_d(x)=d\,g_d(x)\), and use \(J_1-2J_4+J_7\) on the same 28 shift grid. For \(x=e^{-t}\) its sign is that of the second finite difference in \(d\) of \(d/(e^{dt}-1)\). That function is strictly convex: the sign of the second derivative of \(u/(e^u-1)\) is the sign of \((u-2)e^u+u+2\), whose second derivative is \(u e^u>0\) and whose value and first derivative vanish at zero. The \(1/t\) and constant terms cancel; its first term is \(3t/2\) since the second difference of \(1^2,4^2,7^2\) is 18. The transformed weight vanishes to order 7, giving \(h^{-16}\), still polynomial. Its scale coefficient is \(1-2\cdot4^{-6}+7^{-6}>0\). The exact same finite-difference construction uses the divisor triple \(3,5,7\) at shift period 105. Doubling the triple gives \(6,10,14\) at 210; under \(x=e^{-t}\), \(d/(e^{dt}-1)\) rescales as \(H_{2d}(t)=2H_d(2t)\), so the isolated integral rescales by \(2^{-6}\). This is a genuine 105-to-210 dilation, distinct from the [golden packing lift](https://github.com/eliottcassidy2000/math/commit/41a4049c0b8d42c7bab83b5fda30bda8ed8fe844).

## The arithmetic budget still matters

The earlier upper bound \(10.5h^2=(21/2)h^2\) on the logarithm of a sufficient coefficient-clearing multiplier comes from zeta weight 7 times a prime-range area \(1+1/2\). The identity \(10.5=105/10=210/20\) alone adds nothing. Here a real scaling law uses the common exponent step \(L\) in \(x^{Lj}\). For the displayed 28-grid with the \(d=1\) slot, clear fixed prime denominators in the coefficients and use the trivial exponent for primes up to \(Lh\); above \(Lh\) only the \(d=1\) slot contributes any reciprocal prime term, in a corner of size at most \(2h-1-\lceil p/L\rceil\). Its rank bounds the degree in \(p^{-7}\). Summing the two prime ranges yields a sufficient multiplier of log size \((21L/2+o(1))h^2\); for \(L=28\) that coefficient is **294**. This is a sufficient clearing bound, not a lower bound. The better endpoint exponent did not turn this chosen multiplier into a useful irrationality certificate.

## What transfers from planar Jacobian work

The [two-collision-pair result](https://github.com/eliottcassidy2000/math/commit/7bcaa0f953b863c310f47662993546069d1fa2bf) replaces individually moving inverse-square gaps with a trace and a norm (then uses exact differential and étaleness conditions). The transferable step is to remove unstable individual coordinates before estimating. Here the perfect divisor balance removes the pole, and rank one removes all but the single target from the variable matrix. Neither step transports the Jacobian differential identities, nor does isolating one surviving target control its rational denominator. In both settings testing the constraints jointly is stronger than matching their counts.
