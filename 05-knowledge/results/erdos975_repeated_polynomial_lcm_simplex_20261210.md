# The repeated-polynomial divisor simplex retains every shared prime layer

**Proved.** Fix \(k\ge2\) and let \(d_1,\ldots,d_k\) be an ordered tuple of divisors of \(n^2+1\), \(1\le n\le X\), with \(\operatorname{lcm}(d_1,\ldots,d_k)\le X\). Use one coordinate for each nonempty subset of the \(k\) divisors, recording which divisors share each prime-power layer. These \(m=2^k-1\) logarithmic coordinates, divided by \(\log X\), have a leading measure proportional to uniform volume on the standard \(m\)-simplex. Unlike [the different-polynomial small-divisor simplex](weil_erdos975_joint_polynomial_small_divisor_simplex_20261210.md), common primes are not a finite-prime local correction: they add whole logarithmic dimensions. For pairs, **half** this mass lies strictly above the product cutoff \(d_1d_2=X\), while still admitting a short-modulus proof.

This is a truncated higher moment and does not assert a full divisor-moment asymptotic or a solution of [Erdős #975](https://www.erdosproblems.com/975).

## 1. Use exact shared support, not pairwise gcd summaries

For each prime \(p\), let \(e_i=v_p(d_i)\) and write \(S_h=\{i:e_i\ge h\}\) for \(1\le h\le\max_i e_i\). For each nonempty \(S\subseteq[k]\) put \(a_S=\prod_p p^{\#\{h:S_h=S\}}\). Then
\[
     \operatorname{lcm}(d_1,\ldots,d_k)=\prod_S a_S,\qquad
     d_i=\prod_{S\ni i}a_S.
\]
The inverse is exact if the subsets with \(v_p(a_S)>0\) form a chain for each \(p\). At \(k=2\) this is just \(a_{\{1,2\}}=(d_1,d_2)\) and the coprimality of the two residual parts. For higher \(k\), the whole labeled chain is the required loss sidecar.

Let \(B\) be any fixed Jordan-measurable subset of \(\{t_S\ge0,\sum_S t_S\le1\}\). The number with \((\log a_S/\log X)_S\in B\) is
\[
                \kappa_k\,\operatorname{vol}(B)\,X(\log X)^m
                           +o\!\left(X(\log X)^m\right).
\]
Here
\[
\begin{split}
 \kappa_k&=L(1,\chi_4)^m\prod_p G_p,\qquad m=2^k-1,\\
 G_2&=(1+m/2)2^{-m},\\
 G_p&=(1-p^{-2})^m\qquad(p\equiv3\bmod4),\\
 G_p&=(1-p^{-1})^{2m}
       \left[1+2\sum_{h\ge1}
       ((h+1)^k-h^k)p^{-h}\right]\qquad(p\equiv1\bmod4).
\end{split}
\]
The factors are positive and the product converges absolutely.

## 2. Proof of the simplex law and control of the counting error

Write \(\rho(l)\) for the number of roots of \(x^2+1\bmod l\). A chain with \(l=\prod_S a_S\) contributes \(\rho(l)(X/l+O(1))\) by counting complete residue classes. The multivariate Dirichlet series for the nonnegative weight \(\rho(\prod a_S)\) on chains factors as
\[
             G((s_S))\prod_S\zeta(s_S)L(s_S,\chi_4).
\]
Indeed first order at an odd prime selects just one support subset \(S\) and contributes \((1+\chi_4(p))p^{-s_S}\). All other terms have at least two total layers. The \(\rho(p^h)\) values are 2 at split odd primes (simple-root lifting), zero at inert odd primes, and at 2 they are 1 for \(h=1\) and zero thereafter. Thus the correction Euler product has an absolutely summable coefficient convolution at \(\min\Re s_S\ge\sigma\) for any fixed \(\sigma>1/2\): for each prime the canceled Euler factor differs from 1 in absolute coefficient sum by \(O_k(p^{-2\sigma})\). Polynomial growth in \(h\) suffices for the bound since there are \((h+1)^k-h^k\) vectors of maximum \(h\). Setting all \(s_S=1\) gives the displayed local factors.

The nonnegative one-variable coefficient \(r(a)=(1*\chi_4)(a)\) has \(\sum_{a\le Y}r(a)=L(1,\chi_4)Y+O(\sqrt Y)\) by the elementary hyperbola split at \(\sqrt Y\) and bounded partial sums of \(\chi_4\). Hence \(\sum_{a\le Y}r(a)/a=L(1,\chi_4)\log Y+O(1)\). Taking products gives Lebesgue measure on the log cube after normalization, and therefore on every Jordan subset \(B\). A fixed tuple of correction coefficients shifts those log coordinates by \(o(1)\). Summing the correction by dominated convergence is justified by its absolute coefficient sum weighted by the reciprocal of the coordinate product: the normalized harmonic sum on any shifted region of interest is uniformly bounded by the corresponding product of one-coordinate bounds. This proves the main term.

For the \(O(1)\) residue count error, the chain coefficient sum for \(l\le X\) is \(O_k(X(1+\log X)^{m-1})\). First establish the same bound for a product of \(m\) copies of \(r\), by summing the last factor with \(\sum_{a\le Y}r(a)\ll Y\), then bounding the other factors by their harmonic sums. The absolutely convergent correction convolution preserves this bound. Thus short **lcm** rather than short product is enough, even in the part of the region where individual draws systematically share large prime-layer mass.

## 3. The first strip above the pair product cutoff

For two draws write \(u,v,w\) for the logs of the two residual parts and the gcd. The lcm log is \(u+v+w\), while the product log is \(s=u+v+2w\). Within the lcm simplex, the volume below \(s\le h\) for \(0\le h\le1\) is \(h^3/12\) by the three axis intercepts. For \(1\le h\le2\), the complementary cap has volume \((2-h)^3/12\): at fixed \(t=u+v+w\) integrate \(t-w\) over \(w\in(h-t,t]\), and then over \(h/2<t\le1\). In particular the strip
\[
                X<d_1 d_2\le X^{1+\eta},\quad [d_1,d_2]\le X,\qquad 0\le\eta\le1,
\]
has leading count \(\kappa_2 X(\log X)^3[1-(1-\eta)^3]/12\) (the empty \(\eta=0\) case is zero). For \(\eta=1\) it is exactly half the leading mass. The coincidence carrier has log dimension 3 rather than 2; treating the two configurations as independent would miss an entire power of \(\log X\).
