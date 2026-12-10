# Unconditional Collatz parity-word mixing in power-length dyadic addresses

**PROVED** using classical zero-density and zero-free estimates. This fills the unconditional word-law range left open by the [dyadic GRH result](collatz_balanced_divisor_parity_tv_under_dirichlet_grh_20261210.md). It is not a statement about convergence of individual Collatz trajectories.

Fix \(\alpha>7/12\), \(\varepsilon>0\) with \(\theta=\alpha-7/12-\varepsilon>0\), and let \(X^\alpha\le H\le X\). Choose \(n\) uniformly from the odd integers in \([X,X+H]\) of the marked divisor-balance shape \(p^2qr\) with distinct primes and \(q<r\). For every \(1\le k\) with \(2^k\le X^\theta\), the joint law of \((p,q)\) and the first \(k\) shortcut Collatz parity bits is within \(O_{\alpha,\varepsilon}(1/\log\log X)\) in total variation of the actual marked-pair law times uniform odd-first parity words. In particular on dyadic-sized intervals one may take \(k\le (5/12-\varepsilon)\log_2 X\), without GRH. The stronger near-full exponent from the companion note remains conditional.

## A long factor prime in each marked slice

Retain \(p\le(\log X)^3\), \(q\le X^\delta\), with \(\delta>0\) chosen small in terms of \(\alpha,\varepsilon\). Fix such a marked pair. Write \(y=X/(p^2q)\), \(\lambda=H/X\), \(M=2^k\), and let \(r\) range over primes in \([y,y(1+\lambda)]\); for large \(X\) this forces \(r>p,q\). Let \(W\) be a smooth function supported in \([1,1+\lambda]\), between zero and one, equal to one except within distance \(\lambda(\log X)^{-2}\) of the endpoints. Its Mellin transform satisfies, in a fixed vertical strip,
\[
 |\widehat W(\sigma+it)|\ll_B \lambda\min\{1,\,(\log X)^{2B}
                                     (1+\lambda |t|)^{-B}\}.
\]
This follows by integration by parts, with derivatives controlled by the chosen endpoint scale. The unweighted prime slice will follow by desmoothing, after first using \((\log r)W(r/y)\).

Put \(T=X^{1-\alpha+\varepsilon/4}\); then \(\lambda T\ge X^{\varepsilon/4}\). For \(|\Im\rho|\le T\), all nontrivial zeros of all \(L\)-functions for characters mod \(M\) satisfy
\[
 \Re\rho\le1-\eta,\qquad
 \eta=c(\log X\,\log\log X)^{-3/4}.
\]
For nonprincipal characters this is [Iwaniec's zero-free region](https://gdz.sub.uni-goettingen.de/download/pdf/PPN356556735_0023/PPN356556735_0023.pdf#page=104) with radical of the primitive conductor equal to 2. Its possible real exception is harmless: every primitive real character of dyadic conductor has conductor 4 or 8, and this finite family has a fixed zero-free real neighborhood of 1. See also [Banks–Shparlinski, Lemma 2.1 proof, equation (2.5)](https://arxiv.org/html/2610.19597v1#S2.SS2). For the principal character use the [Vinogradov–Korobov region](https://arxiv.org/abs/1910.08205) for zeta; the omitted Euler factor at 2 has no zeros near 1.

Use the [Huxley density estimate](https://matwbn.icm.edu.pl/ksiazki/aa/aa26/aa2648.pdf), in the summed-modulus form recorded as (3.3) in [Banks–Shparlinski](https://arxiv.org/abs/1605.07553): if \(N_M(u,T)\) is the count of zeros for all characters modulo \(M\) to the right of \(u\) up to height \(T\), then it is bounded by \((MT)^{(12/5)(1-u)}\) times a fixed logarithmic factor for \(1/2\le u\le1\). Since \(MT\le X^{5/12-3\varepsilon/4}\) and \(y\ge X^{1-\delta}/(\log X)^6\), choose \(\delta\) so small that \((MT)^{12/5}/y\le X^{-c_\varepsilon}\). Stieltjes summation of the density estimate now gives
\[
 \frac1y\sum_{\chi\bmod M}\ \sum_{|\Im\rho|\le T} y^{\Re\rho}
 \ll (\log X)^C\left(
       y^{-1/2}MT+
       \int_{1/2}^{1-\eta}(\log y)
           \left(\frac{(MT)^{12/5}}{y}\right)^{1-u}du
       \right)=o(1).
\]
The \(MT\) term uses the total zero count and absorbs the boundary at \(1/2\); the integral decays like \(\exp(-c'(\log X)^{1/4}/(\log\log X)^{3/4})\) up to logarithms.

Apply the smoothed explicit formula to \(W\) for each character. The sum over all characters of the absolute deviations of
\(\sum_{r\ {\rm prime}}\chi(r)(\log r)W(r/y)\)
from their respective principal main terms is \(o(y\lambda)\), uniformly in the retained pair. Indeed the low-zero absolute sum just estimated costs \(o(y\lambda)\). Above \(T\), the total zero count and the displayed Mellin decay give \(O(y\lambda\,MT(\log X)^{C_B}(\lambda T)^{-B})\) for any sufficiently large fixed \(B\), by dyadic summation. The trivial-zero and Euler-factor terms contribute at most \(O(M(\log X)^C)\). Replacing the von Mangoldt sum by primes costs at most \(O(M\sqrt y(\log X)^2)=o(y\lambda)\): here \(\theta+1/2-\alpha+\delta/2<0\) by the choice of \(\delta\). All errors can be made \(o(y\lambda/\log\log X)\) by the same estimates.

Fourier inversion gives the smoothed mass in every reduced class as \(y\widehat W(1)/\varphi(M)\) with **relative** error \(o(1/\log\log X)\): the \(\varphi(M)^{-1}\) factor remains because we bounded the aggregate character error, not each individual error separately. The principal mass is \(\asymp y\lambda\). Desmoothing costs \(O(y\lambda/(\log X)^2)\) in total log-weighted mass by the [Brun–Titchmarsh interval bound](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf) on the two trimmed edges. Relative log weights vary by only \(O(1/\log X)\) across each interval, so the same total-variation result holds with uniform weight on its primes.

## Returning to factors and parity words

The retained family has \(\asymp H\log\log X/\log X\) starts, by summing these prime slice counts; a fixed repeated prime \(p=3\) suffices for the lower bound. The rejected fractions are \(O(1/\log\log X)\) by the same elementary large-\(p\) boundary and large-\(q\) Brun–Titchmarsh estimates in §4 of the [GRH companion](collatz_balanced_divisor_parity_tv_under_dirichlet_grh_20261210.md): those deletion bounds need no hypothesis and apply here since \(\alpha>1/2\). Multiplication by \(p^2q\) permutes the dyadic units, and the shortcut parity bijection transports uniformity to odd-first words. Average the uniform retained-slice error over the actual marks and add the rejected fraction, including the corresponding change in the marginal law.

**Scope:** the exponent here comes from the aggregate density bound, not from the entropy ceiling or any demonstrated sharp threshold. No results for successive time blocks or eventual integer convergence are claimed.
