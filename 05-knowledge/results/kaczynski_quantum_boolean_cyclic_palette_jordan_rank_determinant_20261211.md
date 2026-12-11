# All-width cyclic palette ranks from graded quantum Boolean chains

Extend the [five-slot cyclic-palette proof](gauss_oriented_odd_lift_full_integer_smith_palette_20261211.md)
to every number \(n=2k+1\) of slots, with the same sorted
insertion rule. Write \(U\) for multiplication by the sum of
the square-zero generators with parameter \(q\), so insertion
past \(j\) smaller occupied slots has weight \(q^j\).
Signed or plain complement is a monomial unit and has no
effect on the following rank or determinant statements.
Write \([L]_q=1+q+\cdots+q^{L-1}\),
\([L]_q!=\prod_{i=1}^L[i]_q\), and
\(a_{n,j}=\binom nj-\binom n{j-1}\).

**Graded Jordan rule over any field.** Start with a single
chain \((d,L)=(0,1)\). Adding a slot replaces each old chain by
\[
 \begin{cases}
 (d,L+1),\ (d+1,L-1),&[L]_q\ne0,\\
 (d,L),\ (d+1,L),&[L]_q=0.
 \end{cases}
\]
A length-zero chain is omitted. Here \(d\) is starting degree.
In particular this computes ranks of every power of \(U\)
between any two graded pieces, not just the central map.

In fact let \(x_i\) be an old chain, with
\(Ux_i=x_{i+1}\) before adjoining a final generator,
and \(y_i=x_i e_{\rm last}\). On the new space
\(Ux_i=x_{i+1}+q^{d+i}y_i,\ Uy_i=y_{i+1}\).
So \(U^j x_0=x_j+q^d[j]_q y_{j-1}\).
If \([L]_q=0\), use the chains from \(x_0,y_0\);
their leading coordinates show independence at every grade.
Otherwise use the long chain from \(x_0\) and the short one
from \(q^d[L]_q y_0-Ux_0\), which dies at power \(L-1\).
At each overlapping grade its coordinate pairs with the long
chain in a triangular block of determinant \(q^d[L]_q\).
This proves the update regardless of the characteristic.

**Determinant in generic parameter.** Between degrees
\(g\) and \(n-g\), the determinant of \(U^{n-2g}\), up to
a Laurent monomial unit, is
\[
 \prod_{j=0}^{g}
 \left(\frac{[n-g-j]_q!}{[g-j]_q!}\right)^{a_{n,j}}
 \qquad(0\le g\le n/2).
\]
To prove this, use the generic graded chains just constructed.
Their centers are \(n/2\); on them \(U^{n-2g}\) identifies
the two grade bases. The determinant is therefore the ratio
of their basis determinants. The slot update multiplies each
old chain's basis determinant by \([L]_q\) (up to units)
at degrees \(d+1,\ldots,d+L\), and nowhere else: this
includes the top row \(U^Lx_0\).
Thus for \(g<n/2\) the grade ratio \(R_{n,g}\) obeys
\[
 R_{n,g}=R_{n-1,g-1}R_{n-1,g}\,
                   [n-2g]_q^{a_{n-1,g}},
\]
with the \(g=-1\) factor interpreted as 1, and equal-grade
ratio 1. Only chains starting exactly at \(g\) contribute
to the last factor, since every earlier chain factor occurs
in both grades. Substitution of the displayed factorial
product verifies the recurrence by Pascal's identity for
the \(a_{n,j}\), including the \(j=g\) boundary.
In particular the central determinant is
\(\prod_{j=0}^k[k+1-j]_q^{a_{2k+1,j}}\).

**Exact cyclic-palette free rank and unramified torsion.**
At a primitive root of unity of order \(\ell>1\), the
central kernel dimension is exactly
\[
 b_\ell=\sum_{\substack{0\le j\le k\\\ell\mid k+1-j}}a_{2k+1,j}.
\]
Indeed a short chain that has never reached length \(\ell\)
still has center \(n/2\); after reaching length \(\ell\)
the chain lengths are frozen by the second rule above.
A central kernel can only come from a frozen chain of
length \(\ell\) starting at \(k+1-\ell\).
If \(c_d\) counts frozen starts, at all degrees
\(j\le k+1-\ell\) the coefficient of \(x^j\) in
\((1-x)(1+x)^n\) is \(c_j-c_{j-\ell}\), since no short
chain starts that early. Telescoping gives \(b_\ell\).
The argument works over any field with a primitive
\(\ell\)-th root of order \(\ell\). In characteristic zero
\(b_\ell\) also equals the order of vanishing of the
determinant at that root, so every nontrivial local
elementary divisor there has exponent one.

For a cyclic palette of size \(m\), the integer cokernel
therefore has free rank
\[
       \sum_{\ell\mid m,\ \ell>1}\varphi(\ell)b_\ell.
\]
At any prime \(p\nmid m\), all its \(p\)-primary torsion
comes from the **trivial sheet character**, and is just
that of the ordinary Boolean inclusion matrix. Indeed one
can split the characters over an unramified extension of
\(\mathbb Z_p\); nontrivial roots retain their orders,
so their ranks mod \(p\) and in characteristic zero
agree by the chain rule. The ordinary factors are
\(k+1-j\) with multiplicities \(a_{2k+1,j}\) by the
[Wilson inclusion diagonal](https://doi.org/10.1016/S0195-6698(13)80046-7).
Descent of these valuations uses faithful unramified
extension. When \(p\mid m\), simultaneous character
reductions need not split; the free-rank calculation
does not assert their full integral Smith list.
