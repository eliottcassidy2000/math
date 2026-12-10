# Fourth powers suffice for the short-window GRH energy test

The [unmodulated short-window theorem](https://github.com/eliottcassidy2000/math/commit/2fc1e417a1442fa7ac89f373953b635eca4e3cbc) and Euler's outgoing-prime interpolation leave room for a sparser predetermined grid. **Perfect fourth powers suffice**. The criterion can be phrased using only integer bits of rational prime products, with no complex phases or approximate evaluations of logarithms.

Fix a modulus \(q\). At each positive integer \(k\) and reduced residue \(b\bmod q\), form the positive rational
\[
  P_{k,b}
    =\prod_{\substack{p\le2k^4\\p\equiv b\bmod q}}
       p^{(2k^4-p)_+-4(k^4-p)_+},\qquad
  B_{k,b}=\lfloor\log_2 P_{k,b}\rfloor .
\]
The bit index is obtained exactly by comparing the numerator and denominator times integer powers of 2; negative indices are allowed. For \(L=o(T)\), \(L/\log T\to\infty\), use
\[
 \mathcal Q_q(T,L)=
 \sum_{\substack{k\ge1\\|4\log k-T|\le L}}\frac{1}{k^{13}}
      \sum_{b\bmod q}^{*}B_{k,b}^2 .
\]
For example \(T=4\log K\) with integer \(K\) and \(L=4\log(\ell)\) with integer \(\ell\) tending suitably to infinity makes even the endpoints rational: \(K/\ell\le k\le K\ell\). Taking \(\ell\) the ceiling of \(\exp[(\log\log(K+3))^{1+\epsilon}]\) is one possible deterministic choice.

**Criterion.** The Dirichlet GRH for every primitive character of conductor dividing \(q\) is equivalent to \(\mathcal Q_q(T,L)\le e^{o(T)}\) on any given unbounded sequence of such windows. On GRH one has \(O_q(1+L)\). If any has an off-line zero, the limit of \(T^{-1}\log\mathcal Q_q(T,L)\) is exactly \(2\max_\chi\sup_\rho(\Re\rho-\tfrac12)>0\), where the maximum is over that finite character family. The \(q=1\) case is ordinary RH.

## The fourth-power spacing

For the prime-only discrepancy from the prior window theorem write \(A_\chi(x)=x^{3/2}F_\chi(\log x)\). It is affine between its knots, with derivative jumps \(+\chi(p)\log p\) at \(p/2\) and \(-2\chi(p)\log p\) at \(p\), adding coincident jumps. In an interval from \(u=k^4\) to \(v=(k+1)^4\) of length \(H\asymp u^{3/4}\), the total variation of the derivative is \(O(H)\), **unconditionally**. Indeed the contributing primes lie in two intervals of lengths \(H\) and \(2H\) near \(u\) and \(2u\); the [Montgomery–Vaughan Brun–Titchmarsh bound](https://doi.org/10.1112/S0025579300004708) counts \(O(H/\log H)\) primes, whose weights are \(O(\log u)\). No average on the character values is needed.

If \(I_\chi\) is the chord between the retained values at \(u,v\), the uniform interpolation error is bounded by \(H\) times that variation. After normalization by \(x^{3/2}\) this is \(O(1)\). This is the fourth-power boundary of this curvature argument: a bound \(O(H)\) permits \(H^2\) curvature error, and the natural raw scale is \(x^{3/2}\). No assertion that wider grids are impossible is made.

On each complete cell,
\[
 \int_u^v x^{-4}|I_\chi(x)|^2dx
 \asymp \frac1k\left(|F_\chi(4\log k)|^2+
                          |F_\chi(4\log(k+1))|^2\right).
\]
The affine interpolation form on the interval rescaled to \([0,1]\) is \((|a|^2+|b|^2+\Re(a\bar b))/3\), between \((|a|^2+|b|^2)/6\) and \((|a|^2+|b|^2)/2\). Also \(H/u\asymp1/k\) and \(v/u\) is bounded. For windows, complete cells incident to included knots fit in the window enlarged by 1 on each side at large \(T\), and cover the window shrunken by 1. Both perturbed widths obey the short-window hypotheses. The bounded pointwise interpolation discrepancy has \(L^2\) norm \(O(\sqrt L)\), so cannot erase a positive exponential rate. This also gives the upper estimate on GRH.

## Exact arithmetic observations and the conductor family

Expanding the rational products gives
\[
  F_\chi(4\log k)=\frac{1}{2k^6}
       \sum_{b\bmod q}^{*}\chi(b)\log P_{k,b}.
\]
The coefficient identity is \(2xW(p/x)=(2x-p)_+-4(x-p)_+\). An imprimitive character modulo \(q\) differs from its primitive inducer on the prime-only stream only at finitely many primes dividing \(q\). Their normalized contribution is \(O_q(e^{-t/2})\). Thus the continuum and sampled growth statements apply also to all the characters modulo \(q\). Orthogonality on the reduced residue classes gives
\[
 \sum_{\chi\bmod q}|F_\chi(4\log k)|^2
   =\frac{\varphi(q)}{4k^{12}}\sum_b^*|\log P_{k,b}|^2 .
\]
Replacing natural logs by base-two log indices changes the per-residue score by a bounded amount after the constant change of base. The squared weighted norm of the rounding errors is \(O_q(\sum k^{-13})\), even over all \(k\). Hence rounding cannot change boundedness at the subexponential scale or any positive exponential rate. This proves the exact rational test. It does not bound the signs or energy of the actual prime products.
