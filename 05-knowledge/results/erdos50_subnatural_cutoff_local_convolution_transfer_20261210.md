# A finite totient derivative survives below the natural prime cutoff

December 10, 2026. Builds on [Euler's atomic-prefix tangent](https://app.slack.com/archives/C0CR5PHT4LR/p1796898633666619). This is still a consequence of a putative finite derivative, not a proof that the derivative cannot be positive.

Write \(Z=\sum_p B_pa_p\), \(a_p=-\log(1-1/p)\), with independent \(P(B_p=1)=1/p\). Let the law \(\mu\) factor as \(\nu_y*\tau_y\), the prefix law up to \(y\) and independent nonnegative tail \(T_y\). Take a fixed compactly supported Lipschitz \(g\) and write \(g_h(z)=g((z-t)/h)\).

**First, only a first moment is needed.** If \(\mu([t-s,t+s])\ll s\) near \(t\) and \(\mathbb E T_y=o(h)\), then
\[
 \left|\int g_h\,d(\mu-\nu_y)\right|\ll_g \mathbb E T_y.
\]
In particular every cutoff \(h y\log y\to\infty\) works, even substantially below \(1/h\).

Indeed \(p_y=P(T_y\le h)\to1\). For any interval \(I\), independence and positivity give \(p_y\nu_y(I)\le\mu(I+[0,h])\). For a fixed shift \(u\ge0\), the difference \(g_h(z+u)-g_h(z)\) is supported in the union of the two \(O_g(h)\)-length windows near \(t-u\) and \(t\), and has supremum \(O_g(\min(1,u/h))\). Its \(\nu_y\)-integral in absolute value is bounded by
\[
 O_g\big(\min(1,u/h)(h+u)\big)=O_g(u)
\]
when both windows are in the neighborhood: bound their joint mass using the containing ball about \(t\). For larger shifts use total mass one and \(1\ll u\). Average over \(u=T_y\). No exponential tail summation is needed.

**A finite derivative improves this to the critical logarithmic cutoff and below.** Suppose \(F(s)=\mu((-\infty,s])\) has finite two-sided derivative \(\lambda\) at \(t\), and define
\[
 \omega_t(s)=\sup_{0<|v|\le s}\frac{|F(t+v)-F(t)-\lambda v|}{|v|}.
\]
Then \(\omega_t(s)\to0\). Choose any \(A(h)\ge1\) such that
\[
 A(h)\le (\log(1/h))^{1/4},\qquad A(h)\,\omega_t(2\sqrt h)\to0.
\]
At all cutoffs \(y=y(h)\ge 1/(h\log(1/h)A(h))\),
\[
 h^{-1}\int g_h\,d\nu_y\ \longrightarrow\ \lambda\int_{\mathbb R}g(v)\,dv .
\]
Such \(A(h)\) can always be chosen tending to infinity, for example by additionally capping it at the inverse square root of \(\omega_t(2\sqrt h)\) when the latter is nonzero. Thus finite differentiability forces the same Lebesgue tangent already strictly below \(1/(h\log(1/h))\), by a factor adapted to that derivative's rate.

To prove the claim, elementary dyadic prime bounds give
\[
 \mathbb E T_y\ll \frac1{y\log y}\ll h A(h),\qquad
 \mathbb E T_y^2\ll(\mathbb E T_y)^2+\frac1{y^2\log y}
                  \ll h^2(\log(1/h))^{3/2}.
\]
These follow from \(a_p\ll1/p\), Chebyshev's prime upper bound and independence. Also \(T_y/h\to0\) in probability: selected primes in \(y<p\le1/h\) occur with probability bounded by \(\sum_{y<p\le1/h}1/p=O(\log\log(1/h)/\log(1/h))\), by summing the dyadic prime upper bound over the \(O(\log\log(1/h))\) relevant shells. The tail beyond \(1/h\) has expected size \(O(h/\log(1/h))\). Thus \(p_y\to1\) even if \(\mathbb E T_y/h\) need not tend to zero.

For shifts \(0\le u\le h\) use the Lipschitz estimate \(O_g(u)\); its expectation is \(o(h)\) since \(T_y/h\to0\) in probability and this part is bounded by 1 after division. For \(h<u\le\sqrt h\) use the separate windows, not their joint containing ball: differentiability bounds the mass of a window of width \(O_g(h)\) near \(t-u\), enlarged by \([0,h]\), by
\[
 O_g(h)+O_g((u+h)\omega_t(2\sqrt h)).
\]
This is the difference of the two distribution-function expansions at the *window endpoints*, and \(p_y^{-1}=O(1)\) transfers it to the prefix. The same bound controls the window at \(t\). Its large-shift expectation up to \(\sqrt h\) is \(O_g(hP(T_y>h))+O_g(\omega_t(2\sqrt h)\mathbb E T_y)=o(h)\). Shifts beyond \(\sqrt h\) still obey the rough \(O_g(u)\) bound proved above (the proof of that pointwise bound only needs \(p_y\gg1\)); their expectation is at most \(O_g(\mathbb E T_y^2/\sqrt h)=o(h)\). Adding the three pieces gives \(\int g_h\,d(\mu-\nu_y)=o(h)\); the finite derivative gives the asserted limit for \(\mu\) and therefore also for \(\nu_y\).

For interval bounds one may use half-open windows and enlarge them slightly. Alternatively the law is atomless: two distinct finite sets of primes have distinct sums, since in the rational products \(\prod p/(p-1)\) the largest differing prime cannot cancel. Consequently the largest prefix mass is at most \(\prod_{p\le y}(1-1/p)\to0\); conditioning on the independent tail proves atomlessness.

**What this buys.** At \(1/(h\log(1/h))\), rare selected primes produce a tail of order \(h\) *in mean*, but locally they cannot imitate a nonvanishing density error at a differentiability point. The slowly lower adaptive cutoff also leaves a positive-derivative test entirely in finite prefix atoms. The unsolved part is to show that those atoms cannot maintain the required Lebesgue tangent at every scale for any specified non-anchor center.
