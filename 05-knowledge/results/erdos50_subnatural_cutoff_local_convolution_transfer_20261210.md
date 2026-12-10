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

## Stronger, rate-free cutoff: sieve the large jumps before placing prefix atoms

No derivative rate is needed: **every cutoff \(y=h^{-1+o(1)}\) has the same atomic tangent**, even when \(1/(hy)\) grows faster than every fixed power of \(\log(1/h)\). More generally, fix \(\alpha>1/2\) and suppose \(y\ge h^{-\alpha}\), and assume just \(\mu([t-s,t+s])\ll s\) near \(t\). Then
\[
 \left|\int g_h\,d(\mu-\nu_y)\right|
  \ll_{g,\alpha} \frac{h}{\log(1/h)}
       \big(1+\log^+(1/(hy))\big).
\]
This improves even a prescribed logarithmic cutoff and applies without assuming a derivative until the tangent conclusion is drawn.

Call a tail jump large if \(p>y\) and \(a_p\ge h\). Their primes lie in \((y,O(1/h)]\); Chebyshev on the dyadic shells yields
\[
 \sum_{\rm large\ p}p^{-1}
   \ll_\alpha \frac{1+\log^+(1/(hy))}{\log(1/h)}.
\]
The probability of no large jumps is bounded below uniformly, since the displayed reciprocal sum is \(O_\alpha(1)\). The tail made up of the remaining jumps has mean \(O(h/\log(1/h))\), so \(\Pr(T_y\le h)\gg_\alpha1\), using independence. Thus \(\nu_y\) has the same \(O_\alpha(h+u)\) support bound for a shifted window at distance \(u\) as in the first-moment proof. On the event with no large jumps, the small tail costs \(O_{g,\alpha}(h/\log(1/h))\) by that proof. The unshifted term on the event of any large jump costs at most \(O_{g,\alpha}(h)\) times the preceding reciprocal sum.

For the shifted term, the union bound over a marked large prime and independence give
\[
 \mathbb E\!\left[|g_h(Z)|\,1_{\{\text{some large jump}\}}\right]
 \le\sum_{\rm large\ p}\frac1p
               \mathbb E |g_h(Z^{(-p)}+a_p)|
 \le\sum_{\rm large\ p}\frac1{p-1}\int |g_h(z+a_p)|\,d\mu(z),
\]
where \(Z^{(-p)}\) omits the \(p\)-coordinate. The second step puts the missing coordinate back through its \(B_p=0\) contribution, using positivity. It is the way to sum over primes *before* pricing local prefix concentration.

Group the last sum into jump shells \(s\le a_p<2s\), \(s=2^j h\), with \(s\le O(1/y)\). For any fixed \(z\) contributing in such a shell, primes with \(z+a_p\) in the \(O_g(h)\)-wide kernel support lie in an interval of length \(O_g(h/s^2)\), since on this shell \(|d[-\log(1-1/x)]/dx|\asymp s^2\). Enlarge the prime interval to a constant multiple of \(h/s^2\) when necessary. Its length is \(\gg_\alpha h^{1-2\alpha}\to\infty\) and its logarithm is \(\gg_\alpha\log(1/h)\). By the [Montgomery–Vaughan Brun–Titchmarsh bound](https://doi.org/10.1112/S0025579300004708) with modulus one, its total \(1/(p-1)\) weight is
\[
 \ll_{g,\alpha} s \cdot \frac{h/s^2}{\log(1/h)}
 = O_{g,\alpha}\!\left(\frac{h}{s\log(1/h)}\right).
\]
The contributing \(z\)'s all lie within \(O_g(s)\) of \(t\), carrying \(\mu\)-mass \(O_g(s)\). Each shell therefore costs \(O_{g,\alpha}(h/\log(1/h))\), and the number of shells is \(O(1+\log^+(1/(hy)))\). This proves the bound.

In particular for e.g. \(y=h^{-1}\exp(-(\log(1/h))^\beta)\), any fixed \(0<\beta<1\), the error is \(O(h(\log(1/h))^{\beta-1})=o(h)\). Mere first-moment control in this range would be much too large. The cancellation relevant here is geometric localization of the **marked prime** in a short interval, not a prime-pair asymptotic. Nothing yet excludes the resulting prefix tangent from being a nonzero Lebesgue measure.
