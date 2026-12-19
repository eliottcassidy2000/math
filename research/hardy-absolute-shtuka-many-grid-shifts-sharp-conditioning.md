# Sharp conditioning for any finite number of shifted grid reads

Use the [two-shift sine equations](https://github.com/eliottcassidy2000/math/blob/0f6cd6d5aab0c1232426d39d4591bdbb3a69dbf0/research/absolute-shtuka-two-grid-shifts-conditioned-signed-edge.md). For any \(k\ge2\), take shifts \(b\alpha^j\), \(0\le j<k\), where \(b>0\) and \(\alpha=2^{1/k}\). From the shifted cosines subtract \(\cos(b\alpha^jt)\) times the unshifted read, then project onto the vector of sines. With \(x=|bt|/\pi\), the pointwise inverse norm is **\(O_k(1+x^{1/(k-1)}+1/x)\)**. Thus a third shift improves the high-frequency exponent from one to one half. No fixed set of \(k\) nonzero shifts gives a strictly smaller uniform high-frequency order.

## Determinant proof

Let \(v=(1,\alpha,\ldots,\alpha^{k-1})\), and take the integer matrix \(M(z_0,\ldots,z_{k-1})=(z_1,\ldots,z_{k-1},2z_0)\); then \(Mv=\alpha v\). For \(x\ge1\), let \(z\) be the vector of nearest integers to \(xv\), and set \(d=\|z-xv\|_\infty\). The integer determinant of \((z,Mz,\ldots,M^{k-1}z)\) is nonzero. Otherwise the integer columns have a rational relation \(P(M)z=0\) with nonzero \(P\) of degree below \(k\). The polynomial \(X^k-2\) is irreducible by Eisenstein at 2 and annihilates \(M\). Bézout would then give \(z=0\), contrary to its first coordinate.

Subtract \(\alpha^jz\) from column \(j\), for each \(j>0\). Each resulting column is \((M^j-\alpha^jI)(z-xv)\), of norm at most \((2^j+\alpha^j)d\). The first column has norm at most \((\alpha^{k-1}+1/2)x\). Therefore
\[
1\le k!(\alpha^{k-1}+1/2)\prod_{j=1}^{k-1}(2^j+\alpha^j)\,x d^{k-1}.
\]
The largest sine has absolute value at least \(2d\). At low frequencies the first sine gives inverse order \(1/x\); on the compact intervening band there is no common zero because \(\alpha\) is irrational. For the cubic bank the displayed determinant bound is less than \(240 x d^2\).

## Why the exponent cannot be improved with fixed shifts

Normalize the first shift to one and let the other ratios be \(r_j\). Divide the \((k-1)\)-dimensional unit cube into \(Q^{k-1}\) boxes of side \(1/Q\). Among the first \(Q^{k-1}+1\) multiples of the ratio vector, two fall in one box. Their index difference \(q\) gives \(1\le q\le Q^{k-1}\) and every distance to an integer at most \(1/Q\le q^{-1/(k-1)}\). Either there is an exact common return, hence infinitely many blind frequencies, or these \(q\)'s are unbounded. At those frequencies the sine-equation inverse norm is at least a constant times \(q^{1/(k-1)}\). This argument concerns pointwise conditioning of the pair statistic, not a joint law or integral gluing.

Cubic arithmetic check: at all 319,969 grid points \(x=j/32\) in \([1,10000]\), the rounded integer determinant was nonzero and \(240xd^2\ge1\). The determinant proof covers the continuum without sampling.
