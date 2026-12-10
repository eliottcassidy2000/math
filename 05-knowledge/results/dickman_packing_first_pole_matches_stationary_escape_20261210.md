# The first Dickman packing pole matches the stationary escape rate

2026-12-10. From [exact packing fugacity inversion](dickman_continuous_packing_fugacity_fractional_tail_20261210.md) and the [finite real transfer poles](https://github.com/eliottcassidy2000/math/commit/61fdeccf84c28f6cbc2bd03c212ac4a64c764f02). At the original tilt \(\theta=1\), the leading pole has a quantitative limit, not just a root-location theorem.

Write \(z_1(a)\) for the first positive root in the packing variable \(z\) at cutoff \(a\), and \(\rho(a)=P(a,1)\). Then
\[
 z_1(a)-1=e^{-\gamma}a\rho(a)\left(1-\frac1a+O(a^{-2})\right).
\]
In particular the leading survival eigenvalue \(\lambda(a)=1/z_1(a)\) of the killed height chain satisfies
\[
 1-\lambda(a)\ \sim\ e^{-\gamma}a\rho(a)\ \sim\ \Pr\{W>a\},
 \qquad W=1+X_1
\]
for the stationary (not record-tilted) Dickman height. Thus the spectral escape rate is asymptotic to the one-step stationary rare-event probability, despite the dependent successive heights. This identifies an escape rate, not a new assertion of a full first-exit law.

## An exact derivative at unit fugacity

Put \(g(a)=\mathbf1_{\{a\ge1\}}/a\). Its Laplace transform is \(E_1(t)=\int_t^\infty e^{-u}\,du/u\). The solved transform \(L_z(t)=t^{-1}\exp(-zE_1(t))\), together with \(L_1(t)=e^\gamma\mathbb E e^{-tX_1}\), gives
\[
 \partial_z^k P(a,1)=(-1)^k e^\gamma(f_{X_1}*g^{*k})(a),\qquad k\ge1.
\]
Differentiation is justified by the polynomial-in-\(a\) growth bound uniformly on compact fugacity sets; at a fixed cutoff the packing polynomial is finite. The first derivative is consequently
\[
 -\partial_z P(a,1)=e^\gamma\int_0^{a-1}\frac{f_{X_1}(u)}{a-u}\,du
 =\frac{e^\gamma}{a}\left(1+\frac1a+O(a^{-2})\right).
\]
Use \(\mathbb E X_1=1\) and its exponentially small tail density, splitting at \(a/2\); on the upper half the denominator is at least one and on the lower half the geometric expansion has a second-order integrable remainder.

For \(k\ge2\) the absolute derivative is at most \(e^\gamma(\log a)^{k-1}\): keep one \(g\) bounded by one, integrate the others through \(a\), and the Dickman density integrates to one. Thus the Taylor remainder at \(1+\delta\) is \(O(\delta^2\log a\cdot e^{|\delta|\log a})\). The nominal shift \(\delta_0=-P(a,1)/\partial_z P(a,1)\) is exponentially small in \(a\). On shifts of order \(\delta_0\) the remainder relative to \(\rho(a)\) is \(O(a^2\rho(a)\log a)\), smaller than any power \(a^{-1}\). This gives a positive root at the claimed asymptotic position and excludes an earlier one: \(P(a,z)>0\) for \(0\le z\le1\); in the short interval above one the derivative remains strictly negative by the same remainder bound applied to its derivative. The rank-one resolvent formula identifies the pole reciprocal as the leading eigenvalue, and \(\delta_0^2\) is negligible for its first-order shift.

## Convert the tilted tail back to stationary escape

The ordinary Dickman delay equation gives
\[
 \Pr(W>a)=e^{-\gamma}\int_{a-1}^{\infty}\rho(u)\,du
         =e^{-\gamma}\left(a\rho(a)+\int_a^\infty\rho(v)\,dv\right).
\]
The second equality integrates \(-v\rho'(v)=\rho(v-1)\). Also \(v\rho(v)=\int_{v-1}^{v}\rho(u)\,du\), by differentiating and matching at \(v=1\). Hence \(\rho(a+1)\le \rho(a)/(a+1)\), and monotonicity makes the remaining integral \(O(\rho(a))\). This yields the claimed equivalence. The record-biased tail \(\rho(a)\) and the stationary escape tail differ essentially by the factor \(e^{-\gamma}a\); the derivative of the packing polynomial supplies exactly that factor.
