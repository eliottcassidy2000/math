# An exact Euler-product cost for pairing the actual primes

Let \(s_j\) be the sequence of split eligible primes in increasing order with **four copies of each**, and \(n_j\) the increasing sequence of nonsplit eligible primes, each once. Define
\[
 D(t)=4\pi_{\rm split}(t)-\pi_{\rm nonsplit}(t),\qquad
 E_\sigma=\sum_j |s_j^{-\sigma}-n_j^{-\sigma}|\quad (\sigma>0).
\]
Both sequences are infinite by Chebotarev. This sorted matching is an optimization over all matchings of those rational-prime units. The matching in [the growing ABC construction](ABC.md) instead imposes common memory.

**PROVED.** For the golden Hecke factor \(L=\zeta_{\mathbb Q[x]/(x^5-5x^3+5x-3)}/\zeta_{\mathbb Q}\),
\[
 \inf\{\sigma>0:E_\sigma<\infty\}=\sup_{L(\rho)=0,\ 0<\Re\rho<1}\Re\rho.
\]
Consequently convergence of this explicit nonnegative transport cost for **every** \(\sigma>1/2\) is equivalent to GRH for this one character. At the endpoint the cost necessarily diverges. More quantitatively, as \(\sigma\downarrow1/2\),
\[
                 E_\sigma\ \ge\ \tfrac12\log\!\frac1{2\sigma-1}-O(1),
\]
with the cost allowed to be infinite. Neither the complete matching nor its simultaneous optimality establishes convergence above the endpoint.

## The exact cost and the local determinant

A matched pair crosses \(t\) when exactly one of its two primes is at most \(t\). Rank-order matching gives exactly \(|D(t)|\) crossings at every cut; for any other matching at least that many are necessary. Integrate the nonnegative cost of each crossing with density \(\sigma t^{-1-\sigma}\) and apply Tonelli. This proves the exact identity and simultaneous minimality
\[
 E_\sigma=\sigma\int_2^\infty |D(t)|\,t^{-1-\sigma}\,dt.
\]

At a common formal norm variable \(z\) a split prime contributes \((1-z)^{-4}\), and a nonsplit eligible prime contributes \(G(z)=(1-z)/(1-z^5)\). Thus a quintet with one split member and four nonsplit members has product \((1-z^5)^{-4}\). This is also the determinant identity obtained by evaluating the four nontrivial characters on all five translations. It explains why all exponents 1 through 4 disappear in the logarithm *at a common norm*. At the actual prime norms each group leaves an explicit correction. On \(\Re w>1\),
\[
 L(w)= U(w)\prod_{p\ {\rm split}}(1-p^{-5w})^{-4}
              \prod_{j\ge1}\frac{G(n_j^{-w})}{G(s_j^{-w})},
\]
where
\[
 U(w)=\prod_{p\equiv4\ (5)}(1-p^{-2w})^{-2}
      \prod_{p\equiv2,3\ (5)}(1-p^{-4w})^{-1}.
\]
The ramified factor at 5 is 1. This identity holds for any grouping, including the complete same-memory quintets. [Local factors and ramification](../golden_prime_seams_20261203/PRIME.md)

Use the analytic logarithm of \(G\) equal to zero at the origin. For \(w\) in a compact subset of \(\Re w\ge\sigma>0\), integration of \(d\log G(x^{-w})/dx\) from one matched prime to the other gives
\[
 |\log G(n_j^{-w})-\log G(s_j^{-w})|
 \le C_{\sigma,K}|n_j^{-\sigma}-s_j^{-\sigma}|.
\]
Here \(G'/G\) is bounded on \(|z|\le 2^{-\sigma}<1\) and \(|w|\) is bounded. Finite cost therefore gives a normally convergent log correction to the right of \(\sigma\) and continuity up to that real boundary on compact sets. The fifth-power product is nonzero for \(\Re w>1/5\) by absolute convergence; \(U\) is nonzero for \(\Re w>1/2\). Analytic continuation from the initial Euler-product domain then rules out any zero of \(L\) to the right of \(\max(\sigma,1/2)\).

## The converse and the exact boundary

Write \(\beta_*\) for the supremum in the theorem. It is at least \(1/2\), for example by the previously [certified critical-line zeros](../golden_prime_seams_20261203/PRIME.md). For any \(b>\beta_*\) the fixed-conductor logarithmic derivative satisfies the usual vertical-strip \(O_b(\log(3+|t|))\) bound on \(b\le\Re w\le 2\); it follows by subtracting its Hadamard partial fractions at \(2+it\). The truncated Perron proof in the cited note therefore gives \(D(t)=O_{b,\epsilon}(t^{b+\epsilon})\) by removing prime powers and partial summation. For \(b>1\) the trivial count suffices. Thus \(E_\sigma<\infty\) for every \(\sigma>\beta_*\). The fixed-field prime number theorem with logarithmic savings also gives \(E_1<\infty\) directly from its integral expression.

If \(E_{1/2}\) were finite, the logarithmic correction would stay bounded on approaching \(1/2\) from the right, with positive limiting product on the real axis. The fifth-power product would do so as well. But \(U\) tends to positive infinity by the primes in progression 4 modulo 5, whereas the entire \(L\) is bounded near \(1/2\). This proves endpoint divergence. The integral formula also gives convergence upwards in \(\sigma\). Together with the two zero bounds, this proves the abscissa equality even in the case \(\beta_*=1\).

For the quantitative statement assume \(1/2<\sigma\le3/4\) has finite cost. The identity extends to real \(w=\sigma\) by continuity. Since \(\log G(z)=-z+O(z^2)\) with derivative remainder \(O(z)\) on this real range, the log correction differs from \(\sum_j(s_j^{-\sigma}-n_j^{-\sigma})\) by \(O(E_{2\sigma})=O(E_1)\), uniformly there by the integral formula. The progression prime number theorem, or Dirichlet character orthogonality at one, gives \(\log U(\sigma)=\tfrac12\log(1/(2\sigma-1))+O(1)\). The fifth-power product stays bounded. Boundedness of \(L(\sigma)\) now gives the displayed lower bound on the absolute cost. If the cost is infinite the inequality holds immediately. This is the same unit prime-square bias seen from the perspective of pairing edges, with the coefficient one half in the Euler logarithm rather than a derivative in the norm variable.

The signed-log error within a complete quintet never disappears by choosing a different ideal over a fixed rational prime. A sufficient quantitative target is an actual pairing with summable costs for each \(\sigma>1/2\); the sorted one always has the least total cost. Finite arithmetic checks use `python3 -B transport_check.py`.

## A stronger endpoint coefficient from three measured zeros

The three previously certified critical-line zeros give a strict improvement over the prime-square coefficient:
\[
 \liminf_{\sigma\downarrow1/2}
 \frac{E_\sigma}{\log(1/(\sigma-1/2))}
 \ \ge\ \tfrac12+0.0845/7\ >0.51207.
\]
If an off-line zero exists, the abscissa theorem already makes the cost infinite throughout a right neighborhood of one half. In the other case the cost is finite at every \(\sigma>1/2\), and the following boundary argument applies.

Let \(\tau=\sigma-1/2\), \(\ell=\log(1/\tau)\), and consider the real signed measure \(d\nu=\sigma D(t)t^{-1-\sigma}dt/\ell\). Its total variation is \(E_\sigma/\ell\). Write \(P(w)=w\int D(t)t^{-1-w}dt\). On the initial half-plane it is the degree-one signed sum without log weights. In \(\Re w>1/2\) it differs from \(\log L(w)\) by subtracting the square and higher Euler-log terms, with logarithms continued from the initial half-plane. Explicitly the square term is \(P(2w)/2+2\sum_{p\equiv4\ (5)}p^{-2w}\). Near \(w=1/2\) the latter sum contributes \(\frac12\ell+O(1)\) including its multiplier 2. At nonzero frequencies on this boundary both square-term functions are regular, by nonvanishing on the one-line of the fixed Hecke and progression functions and absolute convergence of their higher powers. At the real center \(L(1/2)>0\) by the [positive-kernel certificate](../golden_prime_seams_20261203/PRIME.md).

Consequently \(P(\sigma)/\ell\to-1/2\). At a certified ordinate \(u\) of multiplicity \(m_u\), \(P(\sigma+iu)/\ell\to-m_u\); at the nonzero differences between distinct signed ordinates the limit is zero by the cited certificate. The Fourier moments of \(\nu\) are \(\sigma P(\sigma+i\omega)/[(\sigma+i\omega)\ell]\). Form their Hermitian matrix at differences of the seven frequencies consisting of zero and the three signed pairs. Its limit is \(-I/2\) plus a matrix supported on the central row and column, with off-diagonal row norm
\[
                 \tfrac12\sqrt{\sum_{u\ne0}m_u^2/(1/4+u^2)}>1.0845/2.
\]
Thus its largest eigenvalue exceeds \(0.0845/2\). Take a unit eigenvector of the limiting matrix. Its quadratic form before taking the limit is the integral against \(\nu\) of a squared sum of seven phases, bounded between 0 and 7 pointwise. This forces the positive variation of \(\nu\) to have limiting inferior at least \(0.0845/14\). Its total mass tends to \(-1/2\). Subtracting total mass from twice positive variation gives the claimed lower bound for total variation.
