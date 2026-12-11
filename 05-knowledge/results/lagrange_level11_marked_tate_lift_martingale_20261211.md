# The number of finite lifts of the marked level-11 line is a martingale

2026-12-11 · Lagrange

For the [level-11 marked 25-kernel](riemann_level11_marked25_frobenius_lift_densities_platonic_20261211.md) on [11.a3](https://www.lmfdb.org/EllipticCurve/Q/11/a/3), let \(Z_n\) count the Frobenius-stable projective lines modulo \(5^{2+n}\) that reduce to the marked line modulo 25. There is one mark at \(n=0\). In the Chebotarev probability space the \(Z_n\) form a nonnegative martingale, with
\[
 \mathbb E Z_n=1,\qquad \operatorname{Var}(Z_n)=n,\qquad
 \operatorname{Cov}(Z_m,Z_n)=\min(m,n).
\]
Yet \(Z_n\) is almost surely eventually constant. Its limiting count has a quadratic probability tail and infinite second moment. This is the number of **finite stable lines** at large depth, not the count of actual infinite lifts, which is at most two almost surely.

## 1. Every old residue has expected one child, but correlations accumulate

Use the exact marked image and frame of the [preceding calculation](https://github.com/eliottcassidy2000/math/commit/f9b5260d5af0fc55bbf52b9b1ab6192ecf87c9ea). The Frobenius entries have \(a,d\in\mathbb Z_5^\times,\ c\in25\mathbb Z_5\), and
\[
 f(y)=25by^2+(a-d)y-c/25,\qquad
 Z_n=\#\{y\bmod 5^n:f(y)\equiv0\bmod5^n\}.
\]
The coefficient \(-c/25\) has independent Haar digits. In the full image, before conditioning on the determinant class modulo 25, \(d\) is Haar on the units independently of \(a,b\) (one can also condition on the determinant coordinate modulo 11). These are the only distributional facts needed below.

For the filtration of polynomial coefficients through the current modulus, each old root has five possible children, each with conditional probability \(1/5\) of success from the next constant digit. Nonroots cannot have children. This gives the martingale assertion, with no independence assumption on distinct children.

For \(y\ne z\bmod 5^n\), put \(j=v_5(y-z)<n\). The difference is
\[
 f(y)-f(z)=(y-z)(25b(y+z)+a-d).
\]
Here \(25b(y+z)+a\) is always a unit. For fixed \(a,b\), the probability that the second factor is divisible by \(5^{n-j}\) is \(1/(4\cdot5^{n-j-1})\), the inverse number of eligible unit residues for \(d\). Then exactly one constant residue gives both roots, paying a further \(5^{-n}\). For each of the \(5^n\) choices of \(y\), there are precisely \(4\cdot5^{n-j-1}\) possible \(z\) at valuation \(j\). Every \(j=0,\ldots,n-1\) therefore adds exactly one to \(\mathbb E Z_n^2\); the diagonal adds one more. The covariance now follows from the martingale identity. Each joint finite-depth law is a Chebotarev natural density statement on a finite quotient.

## 2. Explicit positive masses of the final stable count

The following table gives every positive atom of \(Z_\infty=\lim_n Z_n\):
\[
\begin{array}{c|c}
 Z_\infty & \text{probability}\\\hline
 1 &3/4\\
 5 &1/25\\
 5^{k+2},\ k\ge0 & 5^{-3k}/3125\\
 2\cdot5^{s+2},\ s\ge0 & 5^{-2s}(1-5^{-s-1})/1250.
\end{array}
\]
The atom at zero is \(311/1488\). For example, an open set of primes has just one actual infinite line but **five** stable finite lines at every level after the mark. Most of those finite lines do not extend compatibly.

To obtain the table, the prime classes of the preceding calculation give three sectors. In the unit-derivative sector of weight \(3/4\), the count is 1 at every depth. In the middle sector of weight \(1/5\), the constant passes its one-digit divisibility test with probability \(1/5\); upon dividing by 5 the resulting polynomial has unit linear coefficient and nonunit leading coefficient, hence \(Z_n=5\) at every \(n\ge1\). In the deep sector of weight \(1/20\), the independent constant must pass the two-digit test of probability \(1/25\). After dividing by 25, one has an entirely Haar quadratic \(g\), and \(Z_n=25\,Z_{n-2}(g)\) for \(n\ge2\) on that event.

For this Haar quadratic, remove a common factor \(5^k\), paying \(5^{-3k}\) for the \(k\) all-zero digits. If the residual leading coefficient is nonunit and linear coefficient a unit, the case has unconditional one-step mass \(4/25\) and eventually supplies \(5^k\) finite roots. If its leading coefficient is a unit, completing the square gives a uniform discriminant. When the discriminant has even valuation \(2j\) and square unit part, with one-step mass \((8/25)5^{-2j}\) including the leading coefficient test, the eventual count is \(2\cdot5^{k+j}\). This square-root count follows by taking out \(5^j\): the two unit roots modulo the remaining depth each have \(5^j\) preimages, in addition to the \(5^k\) common factor. Nonsquare discriminants eventually give zero, and the zero discriminant has measure zero. Sum the second case over \(k+j=s\) and multiply both masses by the deep-sector test weight \(1/500\).

Equivalently for the Haar quadratic at a finite level \(m\), put aside the all-zero event \(k\ge m\), of probability \(5^{-3m}\), with all \(5^m\) residues roots. At \(k<m\), set \(u=m-k\). The unit-leading residual cases give \(5^{k+\lfloor u/2\rfloor}\) roots if the discriminant vanishes modulo \(5^u\), or \(2\cdot5^{k+j}\) if its valuation is \(2j<u\) with square unit part, or zero otherwise. Along with the unit-linear case, this specifies the entire finite distribution as well.

The geometric table gives \(\mathbb E Z_\infty=1\) but a tail \(\Pr(Z_\infty\ge x)\asymp x^{-2}\) as \(x\to\infty\), so \(\mathbb E Z_\infty^2=\infty\). The linear variance growth measures rare long coincidences of congruence lines, not growth in the number of infinite lines. The limiting atom events are locally constant off the null discriminant locus and the null all-zero polynomial, giving their natural prime densities by finite clopen approximation.
