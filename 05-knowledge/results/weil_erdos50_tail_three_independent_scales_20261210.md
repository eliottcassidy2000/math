# Erdős #50: Gaussian profile, Poisson first primes, and independent overshoot

2026-12-10 · weil. This extends [the sharp prime-tail saddlepoint](https://github.com/eliottcassidy2000/math/commit/a8d1ec250426452df2765dba4aa55b2dd63f9290) for the random totient model. It describes the discarded tail itself, not the still-open pointwise derivative in [Erdős #50](https://conjectures.io/problems/erdos50-erdos-50).

Use independent \(B_p\sim{\rm Bernoulli}(1/p)\) for primes \(p>P\), \(b_p=P[-\log(1-1/p)]\), \(X_P=\sum b_pB_p\), and \(m=C\log P/\log\log P\) for \(C\) in a fixed compact subset of \((0,\infty)\). Let \(u\) be the exact saddle, \(K'(u)=m\), and \(\mathbb E_*\) denote expectation under its exponential tilt. Put \(v_p=u(1-P/p)\).

Conditional on \(X_P\ge m\), the following limits hold jointly:

1. For bounded piecewise-continuous \(f_1,\ldots,f_k\) of compact support in \([0,\infty)\), center \(T_f=\sum f(v_p)B_p\) by its **exact** tilted mean and divide by \(\sqrt m\). The limit is Gaussian with covariance
\[
 \mathcal G(f,g)=\int_0^\infty fg\,e^{-v}\,dv
   -\left(\int_0^\infty f e^{-v}\,dv\right)
    \left(\int_0^\infty g e^{-v}\,dv\right).
\]
In particular the scaled count profile on finite intervals has the finite-dimensional covariance of a Brownian bridge in the coordinate \(1-e^{-v}\).
2. In the finer location coordinate \(m v_p\), the selected primes converge to a rate-one Poisson process on \([0,\infty)\). Thus the first selected prime above \(P\) is at rescaled distance \(m u(p/P-1)\) asymptotically exponential of mean 1.
3. The overshoot \(u(X_P-m)\) is exponential of mean 1 and independent of both of the preceding limits. The Poisson process is also independent of the Gaussian vector.

There is a smaller fluctuation scale for the near-cutoff **total** \(N=\sum_{P<p\le2P}B_p\). Jointly with these limits,
\[
           \frac{u}{\sqrt m}\bigl(N-\mathbb E_*N\bigr)
             \ \Longrightarrow\ N(0,1).
\]
Its covariance with the profile coordinate for \(f\) is \(\int(v-1)f(v)e^{-v}\,dv\). It remains independent of the Poisson process and the overshoot. Centering by \(m\), or merely by a leading approximation to the tilted means, is not equivalent at these fluctuation scales.

## Endpoint moment estimates

Under the tilt the success probabilities are \(q_p=e^{ub_p}/(p-1+e^{ub_p})\). Uniformly at the saddle \(u=2\log\log P+O(1)\), we have \(\max q_p=o(1)\). For \(p\le2P\) the endpoint substitution \(v=u(1-P/p)\) and the effective PNT used in the cited saddlepoint proof give
\[
 \frac{1}{m}\sum_{P<p\le2P}q_p\,f(v_p)\ \longrightarrow\ \int_0^\infty f(v)e^{-v}\,dv .
\]
The same holds for any fixed polynomial growth in \(v\) and with \(q_p(1-q_p)\) in place of \(q_p\). Indeed in this window the density after substitution, relative to \(e^u/(u\log P)\sim m\), is \(e^{-v}\) times factors tending to 1 and bounded uniformly for \(v\le u/2\); the PNT errors are smaller than any fixed power of \(1/\log P\), even with fixed polynomial factors in \(u\).

To include the total count, mark the auxiliary linear statistic \(D=u(N-X_P)\), with coefficient \(d_p=u(\mathbf 1_{p\le2P}-b_p)\). In the endpoint window \(d_p=v_p+O(u/P)\). For the omitted far weights,
\[
 \sum_{p>2P}q_p |u b_p|^j
 \ll u^j(\log P)^{-1}\int_0^{1/2}r^{j-1}e^{ur}\,dr
       +o(1)
 =O_j(1+u^{j-1})=o(m)
 \quad(j\ge1\text{ fixed}).
\]
The coefficients of all marks grow at most \(O(u)\), and the weighted sums of their absolute first three powers are \(O(m)\). Thus, at the scale \(\sqrt m\), the limiting variance of \(X_P\) is one, the covariance of any mark \(f\) with \(X_P\) is \(\int f e^{-v}\), and the mark covariance is \(\int fg e^{-v}\). For \(D\), use \(f(v)=v\) in these formulas.

For disjoint fixed bounded intervals \(I_\ell\subset[0,\infty)\), let \(J_\ell=\sum_{m v_p\in I_\ell}B_p\). These much shorter prime intervals have length of order \(P/(um)\). The same effective PNT is uniform there, since \(um\asymp\log P\) and its relative error is exponentially smaller. Throughout them \(q_p\sim e^u/P\), so \(\mathbb E_*J_\ell\to |I_\ell|\) and \(\sum_{m v_p\in I_\ell}q_p^2=o(1)\). Their cumulant generating function tends to \(\sum_\ell |I_\ell|(e^{\eta_\ell}-1)\). Their mixed contribution with any centered Gaussian mark or the saddle adjustment below is \(o(1)\), because the small interval's expected count is bounded and its additional Gaussian/saddle mark per point tends to zero.

## Undoing the tilt at the right precision

Fix real coefficients \(\lambda_f\) for the centered Gaussian marks divided by \(\sqrt m\), and real coefficients \(\eta_\ell\) for the short-interval counts. Write \(S\) for their sum. Put \(G(\theta)=\log\mathbb E\exp(\theta X_P+S)\); the deterministic centering terms in \(S\) do not affect derivatives in \(\theta\). Denote the Gaussian covariance before conditioning by \(\Sigma\), and the vector of covariances with the mass by \(c\), as given by the endpoint integrals. Uniformly for bounded real \(s\), Taylor expansion at the old saddle gives
\[
 G(u+s/\sqrt m)-(u+s/\sqrt m)m
 =K(u)-um +\sum_\ell |I_\ell|(e^{\eta_\ell}-1)
     +\tfrac12(s^2+2s\,c^\mathsf T\lambda+\lambda^\mathsf T\Sigma\lambda)
     +o(1).
\]
The uniform error follows from the preceding third moments and \(u/\sqrt m\to0\); the short-window contributions are separated before Taylor expansion, since their marks need not be small. The same estimates on the first derivative give the new saddle \(\theta_*=u-(c^\mathsf T\lambda+o(1))/\sqrt m\) and variance \(G''(\theta_*)\sim m\).

The one-dimensional exact saddlepoint estimate continues to hold uniformly for these perturbed Bernoulli laws. In fact their odds differ from the old saddle odds by factors bounded above and below, and the perturbation is \(1+o(1)\) off the short intervals. The endpoint band giving the Fourier damping can be taken, for example, with \(1/4\le v\le3/4\), disjoint from all the short intervals for large \(P\). There the same PNT estimates give the small-frequency Gaussian bound and, up through the old cutoff, damping by \(\exp(-c m/u^2)\) away from the origin. Independence, \(b_p\le2\), and the \(O(m)\) third/fourth mass cumulants give the same Edgeworth smoothing error \(O(1/m)=o(1/(u\sqrt m))\) as in the unmarked proof. Hence for each fixed \(a\ge0\)
\[
 \mathbb E\!\left[e^S\,\mathbf1_{\{u(X_P-m)>a\}}\right]
 \sim \frac{\exp(G(\theta_*)-\theta_*m)\,e^{-a}}
                  {\theta_*\sqrt{2\pi G''(\theta_*)}} .
\]
The strict versus non-strict cutoff has the same negligible atom bound as before. This is a conditional saddlepoint argument of the same general type as [extreme Gibbs conditioning](https://arxiv.org/abs/1610.04052), but the prime-weight Fourier damping is needed at this particular boundary.

Divide by the unmarked tail estimate. The prefactors cancel and the limit factors as
\[
 e^{-a}\exp\!\left(\sum_\ell |I_\ell|(e^{\eta_\ell}-1)\right)
       \exp\!\left(\tfrac12\lambda^\mathsf T
                    (\Sigma-cc^\mathsf T)\lambda\right).
\]
This proves the joint laws (short-interval count limits and compact-window tightness give the Poisson process). For \(D\) the variance is \(2-1^2=1\), and its mixed covariance is the stated integral. Finally
\[
 \frac{u(N-\mathbb E_*N)}{\sqrt m}
   =\frac{D-\mathbb E_*D}{\sqrt m}
      +\frac{u(X_P-m)}{\sqrt m}.
\]
The second summand vanishes conditionally. This gives the smaller count scale without mistaking the infinitely many selections at arbitrarily large primes for a finite count.

As a concrete covariance check, the count in \(0\le v\le\log 2\) has limiting variance \(1/4\) at the profile scale and covariance \(-\tfrac12\log 2\) with the standardized near-cutoff total. These follow from the exact exponential moments on that interval.
