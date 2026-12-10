# The weighted phase energy is one reciprocal-binomial sum
December 10, 2026. Extracting [Euler's rational squared-coefficient inventory](https://app.slack.com/archives/C0CR5PHT4LR/p1796885857749919) removes the integral and the word enumeration entirely.

Let \(E_b=\sum_{u,r}c_{u,r}^2/\binom br\) be the full weighted energy at budget \(b\), and \(S_b=\sum_{r=0}^b\binom br^{-1}\). For every \(b\ge4\),
\[
 \boxed{E_b=(10b^2-20b+26)(S_b-2)-14b+30-16/b.}
\]
In particular \(E_b\) is obtained by a first-order scalar recurrence, since
\[
 S_0=1,\qquad S_b=1+\frac{b+1}{2b}S_{b-1}
     =\frac{b+1}{2^{b+1}}\sum_{j=1}^{b+1}\frac{2^j}{j}.
\]
The two below-range values are \(E_2=8,\ E_3=56/3\). The formula gives \(E_4=122/3,\ E_5=312/5,\ E_6=2423/30\).

## Bulk and five edge corrections

Write \(r+s=b\), and \(H_{r,s}=[z^rw^s]H(z,w)\) for the squared-coefficient inventory. For \(b\ge4\),
\[
\begin{split}
 H_{r,s}={}&40rs-20r-40s+6\\
 &+(42b-8){\bf1}_{r=0}+(16b-18){\bf1}_{r=1}
     +(2b-2){\bf1}_{r=2}\\
 &+(24b-14){\bf1}_{s=0}+(4b-2){\bf1}_{s=1}.
\end{split}
\]
In particular all nontrivial edge corrections are within distance two of an extreme split. To obtain the bulk, for a monomial \(z^u w^v/((1-z)^2(1-w)^2)\) first use the unrestricted polynomial coefficient \((r+1-u)(s+1-v)\). For the numerator \((1+z)D_3\) the sums of its coefficients weighted by \(1,u,v,uv\) are respectively \(40,80,60,102\). The two terms with denominator \((1-z)(1-w)\) add four to the bulk. The remaining terms have a one-variable denominator or are absent from the interior. Restoring the truncations sends the first three columns to \(2b-2,16b-32,42b-116\) and the last two to \(24b-56,4b-8\), listed here in the order \(s=1,0\). At \(s=2\) the corrections cancel. These coefficients follow simply by the rule that the coefficient at index \(a-u\) in \((1-z)^{-2}\) is \(\max(0,a-u+1)\); the corresponding rules for powers one and zero are the indicator of \(a\ge u\), and of \(a=u\). This also verifies the boundary-touching case \(b=4\) directly.

## Summation

The weighted sum of the five edge corrections is \(66b-2-16/b\). By symmetry the linear part of the bulk contributes \((-30b+6)S_b\). For the quadratic term, use
\[
 \frac{(r+1)(s+1)}{\binom br}
   =\frac{(b+2)(b+1)}{\binom{b+2}{r+1}},\qquad
 (r+1)(s+1)=rs+b+1.
\]
The quadratic term therefore contributes \(40(b+2)(b+1)(S_{b+2}-2)-40(b+1)S_b\). The scalar recurrence above now gives the boxed formula. For one proof of that recurrence, sum the beta integrals \(\binom br^{-1}=(b+1)\int_0^1t^r(1-t)^{b-r}dt\), or apply Pascal's identity to each reciprocal and use symmetry. More directly,
\[
 \sum_{r=0}^{b-1}\binom br^{-1}
 =\sum_{r=0}^{b-1}\frac{b-r}{b}\binom{b-1}r^{-1}
 =\frac{b+1}{2b}S_{b-1}.
\]
This closes the remaining sum at every budget and allows asymptotic expansions to any fixed order using only the low-index inverse-binomial terms. For example it yields \(E_b=6b+30+116/b+664/b^2+O(b^{-3})\): use \(S_b-2=2/b+4/b^2+16/b^3+88/b^4+O(b^{-5})\). In the eventual pure-symbol regime of [the screening calculation](https://github.com/eliottcassidy2000/math/commit/6c9226ed6c41b879a59ac2b9648ec7588e5c0ef8), the exponential screening rate uses the exact fraction \((3b-5)/E_b\).
