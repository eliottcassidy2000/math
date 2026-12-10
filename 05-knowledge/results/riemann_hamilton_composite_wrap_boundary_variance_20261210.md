# The composite-board variance correction: aligned Farey endpoints

2026-12-10. The [growing-depth Haar limit](https://github.com/eliottcassidy2000/math/commit/116c9d3757a018f254aa677cfa95e110acc507f9) holds on composite boards, but the prime-grid critical variance constant need not survive if \(B\) grows slower than the reciprocal divisor sum. Here is an explicit convergent correction which restores a full expansion **for all integers \(q\)** when \(B\to\infty\), \(B=o(q)\). Its leading obstruction is an endpoint alignment and can diverge on primorial boards.

Use the exact maximum \(C_q\) under a uniform **nonzero** wrap, and put
\[
 Z=\zeta(2),\qquad
 c_*=\frac{(3\log2-1)/2-\zeta'(2)/Z}{Z}
                -\left(\frac{8\sqrt2}{\pi^2}\right)^2 .
\]
Define the periodized offset test and reduced-grid average by
\[
 F(x)=\frac{{\bf1}_{|x|\le1}}{(1+|x|)^2},\qquad
 \Psi_B(u)=\sum_{r\in\mathbf Z} F((r-u)/B),\qquad
 E_B(t)=\frac1{\varphi(t)}
      \sum_{a\in(\mathbf Z/t)^*}\Psi_B(a/t)-B.
\]
For \(t=1\) take its single residue to be zero. For fixed \(q,B\) the following series is absolutely convergent:
\[
 \mathcal A_B(q)=\frac1B\sum_{b\ge1}\frac{\varphi(b)}{b^2}\,
                     E_B\!\left(\frac b{\gcd(b,q)}\right).
\]
Then throughout the growing sublinear range,
\[
 \boxed{\frac{\operatorname{Var}(C_q)}{Bq}
      =\frac{\log(q/B)}{2Z}+c_*+\mathcal A_B(q)+o(1).}
\]
In particular, writing \(G(q)=\sum_{b\mid q}\varphi(b)/b^2\),
\[
 \mathcal A_B(q)=\frac{G(q)}{4B}
                  +O\!\left(\frac{\sigma_{-1}(q)}{B^2}\right).
\]
When \(B\gg\sqrt{\sigma_{-1}(q)}\) in the sense that the ratio tends to infinity, retaining the **single** divisor correction \(G(q)/(4B)\) suffices for an additive \(o(1)\) error. It need not tend to zero.

## 1. Separate the seam jump from the smooth error

The mean of \(\Psi_B\) over \([0,1]\) is \(B\int_{-1}^1(1+|x|)^{-2}dx=B\). At a nonintegral shift it is the Riemann sum of \(2B\) interior mesh sites. As the shift approaches an integer, one of the boundary sites is still missing on either side, since both boundary values are \(1/4\). Thus \(\widetilde\Psi_B=\Psi_B-\tfrac14{\bf1}_{u=0\bmod1}\) is continuous at the integer seam and has the same integral mean. On \(0<u<1\),
\[
 \widetilde\Psi'_B(u)=-B^{-1}\sum_r F'((r-u)/B)
\]
where the derivative uses the interior smooth pieces. The integral of this interior derivative of the even weight is zero, and its variation on the closed interval is bounded (including the kink at zero). A one-dimensional shifted Riemann estimate makes the sum \(O(1)\), hence \(\widetilde\Psi_B\) has total variation \(O(1/B)\) over the circle. The value of \(\Psi_B\) at the grid seam, rather than either one-sided limit, is essential.

For periodic bounded-variation tests, averaging over units modulo \(t\) differs from the ordinary mean by at most \(O(\operatorname{Var}(f)\tau(t)/\varphi(t))\), by Möbius expansion into complete grids and the elementary interval discrepancy of each grid. Thus
\[
 E_B(t)=\tfrac14{\bf1}_{t=1}
                         +O\!\left(\frac{\tau(t)}{B\varphi(t)}\right).
\]
Writing \(b=gt,\ g=\gcd(b,q)\), one has \(g\mid q\), and bounding \(\varphi(gt)\le gt\) shows that the total absolute smooth remainder is at most a constant times
\[
 B^{-2}\sum_{g\mid q}\frac1g
             \sum_{t\ge1}\frac{\tau(t)}{t\varphi(t)}.
\]
The latter series converges. This proves absolute convergence and the claimed separation. The only atoms that see the seam value are exactly \(b\mid q\).

## 2. Match the composite tails

Use the [exact shallow sail](https://github.com/eliottcassidy2000/math/tree/5085003e34eddbb950a31791e19b51f7ebd28bf5/05-knowledge/results/hamilton_domino_shallow_wrap_lattice_sail_20261210) and the [continuous-horocycle argument](riemann_hamilton_shallow_wrap_uniform_growing_depth_variance_20261210.md) for the same Haar normalized count and mean. The latter argument needs no primality at growing depth. For fixed large threshold \(T\), put \(H=\sqrt{q/B}/T\). In the high-count tail, distinct reduced fractions with \(b\le H\) have disjoint captures. For each such fraction the squared-moment proxy after averaging is \(1/(Bb^2)\) times the shifted mesh sum of \(F\) with the cutoff \(|x|\le\min(1,H/b-1)\), \(x=(r-qa/b)/B\); a harmless factor \(q/(q-1)\) tends to one. Include the boundary halves \(b=1\) and subtract the zero wrap, costing \(1/B=o(1)\). The deep-wrap exact formula gives the same proxy with error \(O(B)\) in the unnormalized count.

The ordinary replacement of the exact maximum by the proxy costs \(O(T^{-2})\) in normalized squared mean, as the pointwise difference in its square is \(O(1)\) on \(O(q/T^2)\) captures. Cutoff disagreement is likewise negligible: changing the normalized threshold by \(O(1/T)\) changes mesh windows by a band with total continuous count \(O(q/T^4)\), plus \(O(H^2)\) rounding error (one bounded error per fraction). Multiplying its probability by \(O(T^2)\) gives \(O(T^{-2})+O(1/B)\). This bound does not require uniform prime residues or a rate at a discontinuous Haar test.

For \(b\le H/2\) the full window is used. As the reduced numerator varies, \(qa/b\bmod1\) is uniform over reduced residues of denominator \(t=b/\gcd(b,q)\), each repeated \(\varphi(b)/\varphi(t)\) times. Hence the deviation from its continuous contribution is exactly the summand in \(\mathcal A_B(q)\) for this \(b\). For \(H/2<b\le H\), use a simple bounded-variation Riemann error \(O(1)\) per shifted mesh sum, uniform in its cutoff. After the weights are applied this costs \(O(1/B)\), because the harmonic denominator band has bounded mass. Extending the correction series from \(b\le H/2\) to infinity is \(o(1)\):
* If \(B>q^{1/2}\), even the entire absolute correction is \(O(\sigma_{-1}(q)/B)=o(1)\).
* Otherwise \(H\ge q^{1/4}/T\). The endpoint tail is at most \(O(\tau(q)/(BH))\). For the smooth tail split \(g\mid q\) at \(\sqrt{H/2}\). Above it use \(\sum_{g>\sqrt{H/2},\,g\mid q}1/g\ll\tau(q)/\sqrt H\); below it \(t\gg\sqrt H\). The convergent \(t\)-series above has polynomially decaying tails. The ordinary subpower divisor bounds finish the estimate.

The continuum denominator sum is
\[
 \sum_{b\le H}\frac{\varphi(b)}{b^2}\,
   J(b/H),\qquad J(u)=
       \begin{cases}1&0<u\le 1/2,\\2(1-u)&1/2<u\le1.\end{cases}
\]
It has finite part \((\gamma+\log2-1)/Z-\zeta'(2)/Z^2\) after subtracting \(\log H/Z\), by the totient harmonic sum and \(\int_{1/2}^1(J(u)-1)du/u=\log2-1\). Match this above-\(T\) contribution to the [Haar truncated second moment](https://github.com/eliottcassidy2000/math/commit/3d22f80617ee591c868aff2a460c736c8755d45d) below \(T\), and let \(T\to\infty\). The \(\log T\) terms cancel. Subtract the limit of the normalized mean square; the uniform inverse-square tail gives that mean limit without an arithmetic correction. This proves the formula. Conditioning on shallow nonzero wraps instead subtracts one at growing depth, as before.

## 3. Highly divisible boards show the correction is necessary

For primorials \(q=\prod_{p\le x}p\),
\[
 G(q)=\prod_{p\le x}(1+1/p-1/p^2)
 \sim e^\gamma\!\prod_p(1-2/p^2+1/p^3)\log x
 \asymp\log\log q
\]
by the Mertens product theorem; the correction to that product is absolutely convergent. Also \(\sigma_{-1}(q)\asymp G(q)\), directly from the Euler factors. Thus if \(B\to\infty\) with \(B=o(\log\log q)\) on primorials, the deviation from the prime-like constant is asymptotic to \(G(q)/(4B)\) and diverges; it is not a failure of horocycle convergence. The arithmetic contribution records the rare **aligned** endpoint captures.

A finite check uses the identity
\(\sum_{a\in(\mathbf Z/t)^*}\Psi_B(a/t)=\sum_{|k|\le Bt,\,(k,t)=1}(1+|k|/(Bt))^{-2}\)
(including \(k=0\) at \(t=1\)). For \(q=83160\), cutting the denominator series at \(b=2200\) gives corrections \(0.51247,0.16342,0.06092\) at \(B=2,5,12\); the endpoint-only values at that cutoff are \(0.33444,0.13378,0.05574\). This numerical check isolates the claimed direction and scale; the uniform moving-cutoff estimates above justify the limits. As with the [Hadamard marked work/cycle moment](https://github.com/eliottcassidy2000/math/commit/835124c23493fd7aa1d833f7ff305ea2a3d04358), extracting a critical finite part demands separate arithmetic information beyond the Haar chart.
