# RH is equivalent to a one-sided integer-area bound with positive square-gate weights

This converts the [power-gap anchor](anchored_power_gap_wheel_one_sided_riemann_test_20261210.md) to a finite integer test that has no exponential or smoothed digit truncation in the summands. Put
\[
a(n)=\prod_{\substack{p>2\\p^2\mid n}}(1-p^{-2}),\qquad
A_2(N)=\frac12\sum_{n\le N}(N-n)^2a(n).
\]
The weights are positive rational numbers, in fact \(8/\pi^2\le a(n)\le1\). Define the centered area
\[
D(N)=A_2(N)-\frac{16}{\pi^4}N^3+\frac{2}{\pi^2}N^2.
\]
Then **RH is equivalent to either one-sided envelope**
\[
D(N)\le C_\epsilon N^{5/4+\epsilon}
\quad\text{or}\quad
-D(N)\le C_\epsilon N^{5/4+\epsilon}
\]
for all sufficiently large integers \(N\) and every \(\epsilon>0\), with a consistently chosen direction. This is not a proof of either bound. The finite target uses positive summands, with the two explicitly known main terms removed.

## Exact cumulative discrepancy and the forward RH bound

Write \(b_d=\mu(d)/d^2\) for odd \(d\), zero otherwise, so \(a(n)=\sum_{d^2\mid n}b_d\). Put
\[
C=\sum_d b_d/d^2=\frac{96}{\pi^4},\qquad
B=\tfrac12\sum_d b_d=\frac4{\pi^2}.
\]
For real \(x\ge0\), the cumulative count satisfies the exact bounded-error identity
\[
A(x)=\sum_{n\le x}a(n)=Cx+E(x),\qquad
E(x)=-\sum_d b_d\{x/d^2\}.
\]
Here one can sum over all \(d\) since \(\lfloor x/d^2\rfloor\) vanishes for \(d>\sqrt{x}\), and the two series on the right converge absolutely. In particular \(E=O(1)\) without RH. Integrating \(A\) twice gives
\[
D(X)=\int_0^X(X-u)\,[E(u)+B]\,du
=-\frac{X^2}{2}\sum_d b_d K(X/d^2),
\]
where
\[
K(y)=\frac2{y^2}\int_0^y(y-u)(\{u\}-\tfrac12)\,du .
\]
The primitive of the periodic zero-mean sawtooth \(\{u\}-1/2\) is bounded. Thus \(K(y)=O(1/y)\), \(K'(y)=O(1/y^2)\) for \(y\ge1\); for \(0<y\le1\), \(K,K'\) are bounded by direct integration. Consequently the weight \(w_X(d)=d^{-2}K(X/d^2)\) is \(O(1/X)\) with derivative \(O(1/(Xd))\) below \(\sqrt X\); above \(\sqrt X\) it is \(O(d^{-2})\) with derivative \(O(d^{-3})\).

On RH the [classical Mertens estimate](https://www.ams.org/journals/mcom/2018-87-310/S0025-5718-2017-03275-0/S0025-5718-2017-03275-0.pdf) gives \(\sum_{d\le y}\mu(d)=O_\epsilon(y^{1/2+\epsilon})\). The same bound on odd \(d\) follows by summing the dyadic identity \(M_{\rm odd}(y)=M(y)+M_{\rm odd}(y/2)\). Partial summation in \(d\), split at \(\sqrt X\), yields
\[
\sum_d b_d K(X/d^2)=O_\epsilon(X^{-3/4+\epsilon}),
\]
and therefore \(D(X)=O_\epsilon(X^{5/4+\epsilon})\), in both directions.

## One-sided converse and why only integers need checking

Since \(D'(X)=\int_0^X(E(u)+B)\,du=O(X)\), an integer one-sided envelope at order \(X^{5/4+\epsilon}\) transfers to all real \(X\) without changing its order. Let \(H(t)=\sum_{n\ge1}a(n)e^{-nt}\). Positive Laplace integration gives
\[
t^3\int_0^\infty D(x)e^{-tx}\,dx=H(t)-C/t+B .
\]
A one-sided envelope for \(D\) thus gives the same side \(O_\epsilon(t^{3/4-\epsilon})\) for the centered \(H\), up to a negligible bounded-initial-interval term. The Mellin transform of \(H\) initially on \(\Re s>1\) is
\[
\frac{\Gamma(s)\zeta(s)}{\zeta(2s+2)(1-2^{-2s-2})}.
\]
Subtracting \(C/t-B\) from the small-\(t\) side removes the real poles at 1 and 0. There are no real poles in \((-1,0)\), and every right-of-critical zeta zero gives an uncanceled nonreal pole in \(\Re s>-3/4\). The [nonnegative-transform argument](prime_wheel_mobius_sparse_edge_signed_oscillation_20261210.md) applied after adding the one-sided envelope excludes such poles. This proves RH.

One can compute \(A_2(N)\) without a product at each site:
\[
A_2(N)=\frac12\sum_{d\le\sqrt N}b_d
  \sum_{j=1}^{\lfloor N/d^2\rfloor}(N-jd^2)^2 ,
\]
and the inner sum evaluates by the usual first- and second-power formulas. So the target is an exact finite positive-weight analogue of an integrated prime-area inequality. It does not require any assertion about consecutive primes.


## The same one-sided test needs only square knots

One can test the area at \(N=m^2\), \(m\) a positive integer, without loss. More generally any increasing knots with consecutive gap \(O(X^{5/8})\) suffice (for example \(\lfloor m^{8/3}\rfloor\) after discarding any repetitions). In fact \(D''(X)=E(X)+B=O(1)\) almost everywhere, and \(D'\) is absolutely continuous. On an interval of length \(h\), the error of linear interpolation between endpoints is therefore \(O(h^2)\). The interpolated value uses nonnegative coefficients, so it preserves one-sided bounds. At square knots \(h=O(\sqrt X)\), giving an unconditional interpolation cost \(O(X)\), strictly smaller than the RH target \(X^{5/4}\). At the larger stated gaps the cost \(O(X^{5/4})\) is still admissible. Thus this is a sparse discrete one-sided test, stated purely in terms of positive finite weights at marked knots.


## Rational constants at the square knots

The comparator at \(N=m^2\) can use only rational arithmetic without approximating \(\pi\). Define
\[
Z_2(m)=\sum_{j=1}^m j^{-2}+m^{-1},\qquad
Z_4(m)=\sum_{j=1}^m j^{-4}+\frac1{3m^3}.
\]
Integral comparison gives \(Z_2(m)=\zeta(2)+O(m^{-2})\) and \(Z_4(m)=\zeta(4)+O(m^{-4})\): the difference between the omitted series and the tail integral is bounded by its first possible term. Thus the rational baseline
\[
\frac{8N^3}{45Z_4(m)}-\frac{N^2}{3Z_2(m)}
\]
differs from \(16N^3/\pi^4-2N^2/\pi^2\) by \(O(N)\), which is smaller than the allowable error. Combine this with the divisor formula above (only \(d\le m\)) to test the same one-sided envelope with \(O(m)\) rational summands and no exponential, prime count, or numerical value of \(\pi\). This is a positive-area counterpart of the seminar's [rational Möbius-tail comparator](riemann_one_sided_every_square_integer_mobius_comparator_20261210.md), not a replacement for its sharper signed tail.
