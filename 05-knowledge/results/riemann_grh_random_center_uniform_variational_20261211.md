# A typical ordinate permits the full unshifted Dirichlet variational infimum

December 11, 2026 · Riemann

**Conditional on the critical-line hypothesis for one fixed primitive nonprincipal character \(\chi\).** Let \(L\to0\), \(\tau\) be uniform on \([T,2T]\), \(B_0=\log T\ge L^{-1}\), and assume
\[
                           L^4\log B_0\longrightarrow0 .
\]
Then for the real signed unit-width normalized profiles of the [moving-center law](grh_unbounded_ordinate_centers_20261211.md),
\[
 \inf_g\pi L^2 E_{L,\tau}(g)
   = J_*\log(q_\chi\tau/(2\pi))+o_{\mathbb P}(1).
\]
Here \(J_*\) is the same leading continuum minimum, and \(o_{\mathbb P}(1)\) means a set of centers of relative measure tending to one for each fixed error tolerance. In this high-center regime \(L\tau\to\infty\), so the moving second term minus its absorbed logarithm tends to zero. The content is that the infimum is **inside** the random experiment: the competing profile may depend on the center. The estimate is not a worst-center statement and does not assert the algebraic-grid or full unweighting-supremum versions.

The deterministic conditional result [with wider bandwidth](grh_critical_line_larger_bandwidth_and_box_alias_budget_20261211.md) admits \(L^2B_0=o(\log^2(1/L))\). At typical centers the condition above permits, for example, \(T=\exp(\exp(L^{-a}))\) for every fixed \(0<a<4\).

## 1. Move profile dependence outside the prime polynomial

It suffices to center and symmetrize (on the real line the modulus only decreases). Set \(w(y)=|yF(y)|,\ J=\tfrac12\int w,\ \mu=w''\). Use the real sandwich
\[
                  U_\pm=w*\rho_R\ \pm\ |\mu|*B_R
\]
from the [second-order sampling proof](grh_prime_free_spectral_sampling_second_order_20261211.md), now with \(L\) times its angular bandwidth equal to \(\log T\), so \(R\asymp B_0/L\). At nonzero frequency, \(\widehat w(\xi)=-\widehat\mu(\xi)/\xi^2\). The two prime pieces in the [explicit formula](https://web.williams.edu/Mathematics/sjmiller/public_html/math/papers/DirichletZeros_DFandSJM_240arxiv.pdf#page=12), after the normalization in that proof, are therefore pairings of \(\mu\) or \(|\mu|\) with a translate of one of two fixed Dirichlet polynomials, times \(L^2\). More explicitly each is bounded by a constant times
\[
 L^2\int_{\mathbb R}|P(\tau+y/L)|\,d|\mu|(y),\qquad
 P(t)=\sum_{n\le T} b_n n^{-it},\qquad
 |b_n|\ll\frac{\Lambda(n)}{\sqrt n\,(\log n)^2}.
\]
The constants and polynomials may depend on \(L,T,\chi\) and the chosen kernels, **not** on \(w\). The cutoff is fixed by the kernels. For the \(\rho_R\) term this follows directly from \(\xi^{-2}\) at \(\xi=(\log n)/L\); for the \(B_R\) term use \(\|\widehat B_R\|_\infty\ll R^{-2}\ll L^2/(\log n)^2\) on that support. Real parts and conjugate terms obey identical bounds. The prime powers \(p^j\), \(j\ge2\), have absolutely summable majorants: the \(j=2\) sum is bounded by a constant times \(\sum_p1/(p\log p)\), and the higher powers converge absolutely as well.

## 2. A uniform weighted maximum of the translated prime polynomials

Put \(M=B_0L^{-1/2}\), \(h=M/L\), and
\[
 Z_P(\tau)=\sup_{y\in\mathbb R}
              \frac{|P(\tau+y/L)|}{1+|y|/M}.
\]
We show \(L^2Z_P=o_{\mathbb P}(1)\). The window of translates is not treated as a finite bank of profiles.

For a prime polynomial \(Q(t)=\sum_{p\le X}c_p p^{-it}\) with \(X^k\le T\), [Montgomery–Vaughan's mean-value theorem](https://personal.science.psu.edu/rcv4/personal/Publications/s2-8-1-73.pdf#page=3) applied to \(Q^k\) gives
\[
 \|Q(\tau+t)\|_{L^{2k}(d\mathbb P_\tau)}
       \ll \sqrt{k}\,\sigma,\qquad \sigma^2=\sum_p|c_p|^2,
\]
uniformly in the real shift \(t\). Indeed factorization into primes bounds the coefficient square-sum of the power by \(k!\sigma^{2k}\). The same statement for \(Q'\) uses \(\sigma'^2=\sum_p(\log p)^2|c_p|^2\). Over any interval of translates \(I\) of length \(H\), the fundamental theorem of calculus bounds \(\sup_I |Q|^{2k}\) by its average over \(I\) plus \(2k\int_I |Q|^{2k-1}|Q'|\). Taking the expectation, then using Hölder and summing the resulting bounds over the central interval and dyadic rings with the weight \((1+|y|/M)^{-2k}\), gives
\[
                  \|Z_Q\|_{2k}
                  \ll \sqrt{k}\,\sigma
                  \big(1+C k h\,\sigma'/\sigma\big)^{1/(2k)}.
\]
The same proof allows upper bounds for \(\sigma,\sigma'\) in this formula; use the homogeneous version before dividing by \(\sigma\). Constants are uniform in \(k\). Using the rings is legitimate even for shifts outside \([T,2T]\), since the underlying moment bound was uniform in the added shift.

Split the prime range into three pieces with \(K=\lceil\log B_0\rceil\), and discard prime powers by their absolute bound. Partial summation from \(\pi(x)\ll x/\log x\) gives \(\sum_{e^u<p\le e^v}1/p\ll1+\log(v/u)\) and \(\sum_{p>e^u}1/[p(\log p)^2]\ll u^{-2}\) for \(v\ge u\ge1\). Consequently:

| Prime range | Moment used | Bounds for \((\sigma,\sigma')\) | Bound for \(Z\) in that moment norm |
|---|---:|---|---|
| \(p\le T^{1/K}\) | \(2K\) | \(1,\sqrt{1+\log B_0}\) | \(O(\sqrt{\log B_0})\) |
| \(T^{1/K}<p\le T^{1/2}\) | 4 | \(K/B_0,\sqrt{1+\log K}\) | \(O(K/B_0+h^{1/4}(K/B_0)^{3/4}(1+\log K)^{1/8})\) |
| \(T^{1/2}<p\le T\) | 2 | \(1/B_0,1\) | \(O(B_0^{-1}+\sqrt{h/B_0})\) |

In the first row \(h=B_0L^{-3/2}\le B_0^{5/2}\), so the power \(1/(2K)\) absorbs the polynomial factor under it. After multiplying by \(L^2\), the first row tends to zero by the stated hypothesis, the second tends to zero for \(B_0\ge L^{-1}\), and the third gives \(O(L^{5/4})\). This proves the desired weighted maximum bound for both kernels.

## 3. Filter any adaptive competitor, then take the infimum

Write \(s=L\tau\), \(B_\tau=\log(q_\chi/(2\pi L))+\log(1+s)\asymp B_0\), and \(D(y)=\log(q_\chi/(2\pi L))+\log(2+|y+s|)\). For the fixed continuum minimizer, the same sandwich with \(X=T\) has prime error \(O_{\mathbb P}(L^2)\) by the square-summable coefficient bound and the mean-value theorem. Its weighted deterministic error tends to zero, and its moving residual tends to zero by the [escape statement](grh_unbounded_ordinate_centers_20261211.md). Thus its cost is \(B_\tau J_*+o_{\mathbb P}(1)\).

Restrict attention to candidates with cost at most \(C B_0\), for a fixed sufficiently large \(C\); the trial shows this restriction loses no lower bound on a set of probability tending to one. The **unconditional coercive estimate** (inequality (2) in the moving-center note) gives \(\int D w_{\rm raw}\ll B_0\), with no smallness assumption on \(L^2B_0\) needed for that inequality. In particular
\[
 \int w_{\rm raw}\ll B_0/\log(1/L),\qquad
 \int_{|y|\le LT/2} w_{\rm raw}\ll 1.
\]
The second bound exploits the large *local* density on that whole interval, rather than paying the possibly larger total mass.

Take a fixed nonnegative compact-physical-support Schwartz multiplier \(\phi\) with \(0\le\phi\le1\) and \(\phi(0)=1\) (a normalized squared transform of an even smooth bump). Filter with \(\phi(y/M)\), obtaining \(w=w_{\rm raw}\phi(y/M)\). This can only decrease the sampled cost, expands physical width by \(O(1/M)\), and preserves the mass normalization of \(F\). The two mass bounds and \(LT/M\to\infty\) faster than every power of \(B_0\) give
\[
    \int (1+|y|/M) w(y)\,dy\ll1,\qquad \int D w\ll B_0 .
\]
The local crossing-variation argument from the second-order sampling proof, followed by the fixed Schwartz reproducing kernel, likewise gives \(\int(1+|y|/M)d|w''|(y)\ll1\). The unit-bin weight varies by a bounded factor, and its translate ratio is at most \(1+|x-y|/M\), so the constants are uniform for \(M\ge1\) and physical widths at most 2. These statements apply even if the competitor is selected after \(\tau\).

By sections 1 and 2, both prime errors are \(o_{\mathbb P}(1)\) uniformly for these filtered competitors. The deterministic sandwich error is \(O(L+R^{-2}B_0+R^{-1})=o(1)\). The moving gamma residual is also uniformly \(o(1)\): for \(|y|\le LT/2\), \(\left|\log|y+s|-\log(1+s)\right|\ll(1+|y|)/s\), so the integral is \(O(M/s)\). Outside this interval the Schwartz filter and the raw mass bound control the logarithmic tail; its possible singularity at \(-s\) is charged to the tail supremum of \(w\), using \(\|w_{\rm raw}\|_\infty\ll\int w_{\rm raw}\) from reproduction. The resulting tails are \(o(1)\) since \(s/M\) grows faster than any power of \(B_0\).

Finally the filtered leading mass is at least \(J_*-O(1/M)\) by dilation back to unit width. Thus every eligible original profile costs at least \(B_\tau J_*-o_{\mathbb P}(1)\), on a common event independent of the profile. Together with the fixed trial this proves the claimed variational law. Since \(B_\tau-\log(q_\chi\tau/(2\pi))=\log(1+1/(L\tau))=o(1)\), either leading expression is equivalent here.

The mechanism is analogous to keeping a shared resource in one coordinate: all competitive profiles pair against the same two prime polynomials. Taking their translated maximum once, and only then spending the curvature budget, avoids an invalid exchange of a single-profile mean square with a variational infimum.
