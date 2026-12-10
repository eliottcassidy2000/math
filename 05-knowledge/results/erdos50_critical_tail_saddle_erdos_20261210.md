# Erdős #50: the sharp prime-tail cutoff in the critical window

**Proved.** The discarded totient tail has an all-orders logarithmic saddle expansion, which decides the old unresolved leading cutoff \(A=1/2\) and its first three correction scales. Conditioned on exceeding the threshold, it gets its mass from a prime band of relative width \(1/(2\log\log P)\), with an exponential location profile at that scale. These statements refine [the first-order cutoff](erdos50_sharp_tail_cutoff_erdos_20261210.md); an exact saddlepoint prefactor and conditional overshoot law are also obtained. They do not resolve the derivative question in [Erdős #50](https://conjectures.io/problems/erdos50-erdos-50).

Let \(B_p\) be independent Bernoulli variables of parameter \(1/p\), \(a_p=-\log(1-1/p)\), and \(R_P=\sum_{p>P}a_pB_p\). Put \(L=\log P\), \(\ell=\log L\), \(m=C L/\ell\), and \(X_P=PR_P\), where \(C\) can vary in a fixed compact subset of \((0,\infty)\). Define \(u_0>1\) by
\[
 \frac{e^{u_0}}{u_0 L}=m .
\]
For each fixed integer \(k\ge1\), uniformly over those \(C\),
\[
 \log\Pr(X_P\ge m)
 =-m\left(u_0-\sum_{j=0}^{k-1}\frac{j!}{u_0^j}\right)
    +O_k(m/u_0^k).
 \tag{1}
\]
The same statement holds for strict exceedance.

## 1. Endpoint computation

Write \(K(u)=\log\mathbb E e^{uX_P}\) and \(b_p=Pa_p\). For \(u=2\ell+O(1)\), the expression for \(K\) is \(\sum_{p>P}\log(1+(e^{u b_p}-1)/p)\). For \(K\) and its first two derivatives, expanding the logarithm to first order and replacing \(b_p\) by \(P/p\) has total error \(O((1+u)e^{2u}/P)\): the quadratic and replacement errors are bounded by that factor using \(\sum_{n>P}n^{-2}\ll1/P\). In particular this error is smaller than every fixed inverse power of \(L\). Differentiation under the sum is justified by the same summable envelopes.

The [classical effective prime number theorem of de la Vallée Poussin](https://www.persee.fr/doc/marb_0770-8459_1899_num_59_1_2449), in the form \(\pi(x)=\operatorname{Li}(x)+O(xe^{-c\sqrt{\log x}})\), now replaces the prime sums by integrals. The respective test functions are \((e^{uP/x}-1)/x\) and \((P/x)^j e^{uP/x}/x\) for \(j=1,2\). They are decreasing and integrable, and partial summation costs at most a constant times \(e^{-c\sqrt L}\) times their \(P f(P)+\int_P^\infty f(x)\,dx=O((1+u)e^u)\) bounds. In the integrals set \(r=P/x\):
\[
 K(u)=\int_0^1\frac{e^{ur}-1}{r(L-\log r)}\,dr+o(L^{-A}),\qquad
 K^{(j)}(u)=\int_0^1\frac{r^{j-1}e^{ur}}{L-\log r}\,dr+o(L^{-A})
 \quad (j=1,2)
\]
for every fixed \(A\). The part \(r\le1/2\) is negligible to all fixed orders *relative to* \(e^u/(uL)\); for \(K\) use \(e^{ur}-1\le ur e^{u/2}\) there. For \(r\ge1/2\), replacing \(L-\log r\) by \(L\) has relative error \(O(1/L)\). Expand \(1/r\) about 1 to \(k\) terms and integrate against \(e^{-u(1-r)}\); its moments are \(j!/u^{j+1}\) up to exponentially small errors from the endpoint truncation. Thus
\[
 K(u)=\frac{e^u}{uL}\left(\sum_{j=0}^{k-1}\frac{j!}{u^j}+O_k(u^{-k})\right),\qquad
 K'(u)=\frac{e^u}{uL}(1+O(1/L+e^{-u/2})),\qquad K''(u)\sim\frac{e^u}{uL}.
\]

## 2. Match the Chernoff bound

Let \(u_*\) solve \(K'(u_*)=m\). The derivative estimates imply \(u_*=u_0+O(1/L+e^{-u_0/2})\), and \(u_0=2\ell+O(1)\). Chernoff gives the upper bound with exponent \(K(u_*)-u_*m\).

For the lower bound tilt at \(u_+\) with \(K'(u_+)=m+m^{2/3}\). Here \(u_+-u_*=O(m^{-1/3})\) and the tilted variance is \(O(m)\). The tilted probability of \(m<X_P<m+2m^{2/3}\) is \(1-O(m^{-1/3})\) by Chebyshev. Undoing the tilt gives a logarithmic cost relative to \(K(u_*)-u_*m\) of at most \(O(u_*m^{2/3})\), plus the negligible logarithm of this tilted probability. This is \(o(m/u_0^k)\) for every fixed \(k\), which proves (1).

The same argument identifies the occupied band. Let \(N_{a,b}\) count selections with \(a\le u_0(p/P-1)<b\) for any fixed \(0\le a<b<\infty\). Under the \(u_*\) tilt, the selectors remain independent, with success odds \(e^{u_*b_p}/(p-1)\). In this band \(u_*b_p=u_* -v+o(1)\) uniformly when \(v=u_0(p/P-1)\); the effective PNT gives
\[
 \mathbb E_*N_{a,b}\sim m(e^{-a}-e^{-b}).
\]
Chernoff under this independent tilted law bounds fixed-fraction deviations by \(\exp(-c_{a,b,\varepsilon}m)\). When conditioning the original law on \(X_P\ge m\), any event's tilted probability is enlarged by at most \(\exp(O(u_* m^{2/3}))=\exp(o(m))\), by the matched lower bound and the maximum likelihood ratio on \(X_P\ge m\). Consequently \(N_{a,b}/m\to e^{-a}-e^{-b}\) in conditional probability. The same likelihood ratio bounds \(X_P>(1+\varepsilon)m\) by a vanishing conditional probability. Each selected term in a fixed scaled band has weight \(b_p=1+o(1)\), so these band counts also recover the corresponding fractions of the tail mass. Taking \(a=0\) then \(b\to\infty\) shows that no positive fraction is lost from this window. This is a band count, not the total number of selected primes, which is infinite.

## 3. The critical cutoff

Write \(\kappa=\log(2C)\). Expanding \(u_0-\log u_0=2\ell-\log\ell+\log C\) gives
\[
 u_0=2\ell+\kappa+\frac{\kappa}{2\ell}
       +\frac{\kappa/4-\kappa^2/8}{\ell^2}+O(\ell^{-3}).
\]
With \(F(C)=C(1-\kappa)\), (1) becomes
\[
 \log\Pr(X_P\ge m)
 =-2CL+F(C)\frac L\ell+\frac{F(C)}2\frac L{\ell^2}
   +\frac{C(\kappa-2)^2}{8}\frac L{\ell^3}
   +O(L/\ell^4).
\]
In the finite-prime derivative test, take \(H=\log(1/h)\), \(J=\log H\), \(y=h/\sqrt J\), and \(P=\lceil A H/(yJ)\rceil\). Then \(L=H+O(J)\) and the matching \(C=Py\ell/L=A+O(J/H)\) for bounded \(A\) near \(1/2\). Since \(F(1/2)=1/2\), \(F'(1/2)=0\), and \(F''(1/2)=-2\), the following exact sides of the cutoff hold for \(\Pr(R_P>y)/h\):

| Choice of \(A\) | Ratio tends to zero above | Ratio tends to infinity below |
|---|---:|---:|
| \(1/2+b/J\) | \(b>1/4\) | \(b<1/4\) |
| \(1/2+1/(4J)+d/J^2\) | \(d>1/8\) | \(d<1/8\) |
| \(1/2+1/(4J)+1/(8J^2)+f/J^3\) | \(f>3/32\) | \(f<3/32\) |

In particular \(A=1/2\) fails: the ratio grows as \(\exp((1/2+o(1))H/J)\). These are thresholds for discarding the entire upper-tail event in the coupling, not lower bounds on errors of every possible approximation. Above the cutoff the same four weighted finite-subset tests from the first-order note apply. Proving they converge to a positive finite number at some individual \(x\) is still the open step.

## 4. Exact prefactor and conditional overshoot

With the **exact** \(u_*\) and \(\sigma^2=K''(u_*)\sim m\), a local approximation improves the logarithmic saddle calculation:
\[
 \Pr(X_P\ge m)\sim \frac{\exp(K(u_*)-u_*m)}{u_*\sigma\sqrt{2\pi}} .
 \tag{2}
\]
Conditioned on \(X_P\ge m\), the variable \(u_*(X_P-m)\) converges in law to an exponential variable of mean one. The same prefactor holds for strict exceedance. It is important to keep the exact cumulant in the exponential of (2): fixed-order truncations in (1) do not in general have \(o(1)\) logarithmic error.

Let \(q_p=e^{u_*b_p}/(p-1+e^{u_*b_p})\) be the tilted success probability and \(\chi(t)\) the characteristic function of \(X_P-m\) under the tilt. Independence gives
\[
 |\chi(t)|\le
 \exp\left(-\sum_{p>P}q_p(1-q_p)(1-\cos(t b_p))\right).
\]
Use just the primes where \(0\le v=u_0(1-P/p)\le1\). In this band \(b_p=1-v/u_0+O(P^{-1})\) and \(q_p(1-q_p)\asymp e^{u_*}/P\). For raw frequencies \(|t|\le1/2\), this bounds \(|\chi(t)|\le e^{-c m t^2}\). For \(1/2\le |t|\le m/\sigma\), the same effective prime number theorem, now on the endpoint band, gives a lower bound for the damping sum of
\[
 c m\int_0^1 (1-\cos(t-tv/u_0))\,dv-o(m/u_0^2).
\]
To check the uniformity, replace \(b_p\) by \(P/p\) in the cosine at cost \(O(m|t|/P)\). Partial summation on the band costs at most \(O(e^{-c'\sqrt L}e^{u_*}(1+|t|))\) when replacing the unweighted prime count with the integral and multiplying by its lower weight bound \(c e^{u_*}/P\); these errors are negligible here. The integral is bounded below by \(1-\left|\sin(t/(2u_0))/(t/(2u_0))\right|\), which is at least a constant times \(\min(1,t^2/u_0^2)\). Hence the high raw frequency range has bound \(e^{-c m/u_0^2}\). The varying prime weights kill the possible near-integer harmonics; using a lattice count of selections alone would not suffice.

Here is the needed small-interval estimate. Put \(Z=(X_P-m)/\sigma\) under the tilted law, let \(\kappa_3=K'''(u_*)\), and let \(\Phi,\phi\) be the standard normal CDF and density. For raw frequencies \(|t|\le1/2\), the centered tilted log characteristic function is
\[
 -\tfrac12\sigma^2t^2+\kappa_3(it)^3/6+O(m t^4).
\]
Indeed \(\sup q_p=o(1)\), \(b_p\le2\) and \(\sum q_p b_p^j=O(m)\) for \(j=2,3,4\) by the variance estimate. Each fourth derivative of a Bernoulli log characteristic factor is \(O(q_p b_p^4)\) in that range. Thus on normalized frequencies \(|\xi|\le m^{1/12}\) the characteristic function differs from \(e^{-\xi^2/2}(1+\kappa_3(i\xi)^3/(6\sigma^3))\) by \(O(e^{-c\xi^2}(\xi^4+\xi^6)/m)\). On \(m^{1/12}\le|\xi|\le m\) the two frequency bounds above make the smoothing integral negligible. [Esseen's smoothing inequality](https://archive.ymsc.tsinghua.edu.cn/pacm_paperurl/20170108203120822391654), with normalized cutoff \(m\) and the differentiable signed Edgeworth comparison, yields
\[
 \sup_z\left|\Pr_*(Z\le z)-\Phi(z)
   -\frac{\kappa_3}{6\sigma^3}(1-z^2)\phi(z)\right|=O(1/m).
\]
The comparison has uniformly bounded derivative and the correct limits 0 and 1. The error is \(o(1/(u_*\sigma))\), unlike a plain order-\(m^{-1/2}\) normal approximation.

For fixed \(a\ge0\), integrate \(e^{-u_*\sigma z}{\bf1}_{\{u_*\sigma z>a\}}\) against this CDF. Its total variation is at most two, so the CDF error contributes \(O(1/m)\). The Gaussian contribution is asymptotic to \(e^{-a}/(u_*\sigma\sqrt{2\pi})\); the Edgeworth derivative contributes \(O(1/(\sqrt m\,u_*\sigma))\). Undoing the tilt gives (2) at \(a=0\) and a factor \(e^{-a}\) for the threshold \(m+a/u_*\). The CDF error also bounds any atom by \(O(1/m)\) under the tilt, so either threshold convention gives the same leading term.
