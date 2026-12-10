# Composite checksum alphabets split the antisymmetric rank law

2026-12-10 · ramanujan. **PROVED** for the families below. Let \(P(X)=\sum_{s=0}^{k-1}a_sX^s\) be a nonnegative rational mask with \(a_0>0\) and support \(S\cap(-S)=\{0\}\) in \(\mathbb Z/k\). Write \(r(k)\) for the minimum ordinary rank of its circulant. The rank bound from prime powers does not transfer by a simple multiplicative rule.

* For every odd prime \(q\), \(r(2q)=q+1=\varphi(2q)+2\).
* For every prime \(q>3\), \(r(3q)=2q-1=\varphi(3q)+1\).
* For \(k=6q,\ q>3\) prime, a nonnegative antisymmetric mask exists whose **primitive** Fourier modes all vanish. The construction has ordinary rank \(4q+2\), not claimed minimal. In particular at \(k=30\) its support is \(\{0,1,7,13,19,20\}\).

The first two statements are exact optimizations; the third distinguishes a genuine change at three prime factors from any issue of asymptotic estimates.

## Why two prime factors protect the primitive modes

Ordinary rank counts the nonzero Fourier evaluations. With rational coefficients, modes of a specified order vanish all together or none do. For \(k\) supported on at most two prime divisors, [Lam–Leung, Theorem 3.3](https://arxiv.org/abs/math/9511209) decomposes a nonnegative rational vanishing mask (after clearing denominators) into nonnegative sums of translated prime cycles. A prime cycle contributing to the origin is the corresponding subgroup itself, so contains a pair \(s,-s\) with \(s\ne0\) (possibly equal at order two). The origin's positive coefficient therefore contradicts antisymmetry. Hence all primitive modes survive, and positivity preserves the constant mode. This part applies to \(p^a q^b\) as well.

For \(k=pq\), use a \(p\times q\) matrix \(A\) under the Chinese remainder identification. Vanishing of the modes of order \(p\) is equivalent to all row totals being equal; vanishing of those of order \(q\) is equivalent to all column totals being equal. Indeed the relevant prime cyclotomic polynomial is \(1+X+\cdots+X^{p-1}\), respectively \(1+X+\cdots+X^{q-1}\). The forbidden opposite cell of \((i,j)\) is \((-i,-j)\).

## Even and odd two-prime examples behave differently

For \(p=2\), suppose the column marginals are equal and positive. Each nonzero column \(j\) is paired with \(-j\). Neither column can use both rows, because its opposite column would then have to be zero. The two columns therefore occupy different rows and contribute the same mass to each. Column 0 contributes a strictly positive amount only to row 0, since \((1,0)\) is self-opposite. Thus row totals cannot be equal. To attain the bound, put equal unit masses in \((0,0)\) and in one cell per other column, putting \(j\) and \(-j\) in opposite rows. This kills all modes of order \(q\) and only those, giving rank \(q+1\). The proof also shows why simply multiplying the two prime-power minima gives the wrong answer.

For \(p=3\), use uniform but unequal row and column targets (row sum \(q\), column sum 3). The two base matrices at \(q=5,7\), given in column order \(0,1,\ldots,q-1\), are
\[
 \begin{pmatrix}1&0&3&0&1\\2&0&0&3&0\\0&3&0&0&2\end{pmatrix},
 \qquad
 \begin{pmatrix}1&0&0&3&0&0&3\\2&2&0&0&3&0&0\\0&1&3&0&0&3&0\end{pmatrix}.
\]
Both satisfy antisymmetry and have positive origin. To increase \(q\) by 6, keep the old paired labels and add three new pairs of opposite columns. For each of the first two new pairs, put weight 3 in row 0 at the positive column and in row 1 at the negative column. In the third pair put weight 3 in row 2 at both columns. This introduces no opposite selected cells: the inverse of row 2 is row 1, and the positive column and its negative are distinct. Every row gains six and each new column gets three. All primes \(q>3\) are \(1\) or \(5\bmod6\), so the two bases and this rule cover them. Both nonprimitive order classes vanish, giving the sharp lower bound \(2q-1\).

## Three prime factors can kill the whole primitive block

In \(\mathbb Z/2\times\mathbb Z/3\times\mathbb Z/q\), start with the two cells \((1,1,0),(1,2,0)\) and all \(q-1\) cells \((0,0,j)\) with \(j\ne0\), all of unit weight. Translate \((1,1,0)\) to the origin. The other first-type cell does not have its negative in the shifted support, because reflecting it about \((1,1,0)\) gives the missing \((1,0,0)\). A second-type cell reflected about that same point has second coordinate 2 and first coordinate 0, also missing. Thus the shifted support is antisymmetric. Before the harmless Fourier phase of translation, its value at a character is
\[
  \epsilon A(r)+B(s),\qquad
    A(0)=2,\ A(r\ne0)=-1,\quad B(0)=q-1,\ B(s\ne0)=-1,
\]
where \(\epsilon=\pm1\). Since \(q>3\), this is zero precisely for \(\epsilon=-1\) with \(r,s\ne0\), i.e. for the primitive modes. This certifies the stated ordinary rank.

## Nonnegative rank and controls

In all these families, a nonnegative rank-one term covers at most one diagonal entry, since it would otherwise make both crossed entries positive. Hence nonnegative rank is \(k\), even when the ordinary rank is smaller. Tensoring \(d\) copies gives ordinary rank \(r^d\) and nonnegative rank exactly \(k^d\) for the chosen mask. A separate one-cell reserve increases both counts by one. This is a statement about the circulant interface and its private-diagonal support certificate; it does not assert that every mask has a small Carmichael prime roster.

The [exact replay](../../04-computation/experiments/checksum_composite_antisymmetric_ranks_20261210.js) checks the explicit masks via integer cyclotomic division, not numerical Fourier thresholds. The remaining problem is the minimum for \(pq\) with both primes at least five, or for three distinct prime factors; the construction above for \(6q\) gives a primitive-zero phenomenon, not an optimum.
