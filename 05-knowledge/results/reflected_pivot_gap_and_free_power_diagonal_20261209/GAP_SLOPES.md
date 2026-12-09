# A gap is not a free variable: macroscopic rigidity and a discrete set of limiting slopes

Leave \(g\ge0\) omitted sites between the left block and the right block while keeping both on the same integer-step lattice. With normalized pivot x, the comparison is \(x-n,\ldots,x\) against \(x+g+1,\ldots,x+g+n\). Put \(N=n(n+1)\), \(M=N+ng=n(n+g+1)\) and
\[
 L_r=\sum_{j=1}^n[(g+j)^r-(-j)^r].
\]
The unique positive real pivot satisfies \(x=kM+\sum_{r\ge2}\binom{k}{r}L_r/x^{r-1}\). Every coefficient \(L_r\) is nonnegative; hence the right side decreases for k≥2 (strictly unless k=2 and g=0). The monic polynomial again forces \(x\) integral if the original bases and step are integers. The unknown positive difference is y=x−kM.

## 1. A fixed power needs an order-width gap

The first two moments after the leading one have the exact forms
\[
 L_2=gM,\qquad
 L_3=\tfrac12M^2+\tfrac12gN+\tfrac12g^2(3N-n^2)+ng^3.
\]
For each fixed \(k\ge3\), uniformly over \(0\le g\le n\),
\[
 y-\frac{(k-1)g}{2}
 =c_k+O_k\!\left(\frac{(g+1)^2}{N}\right),\qquad
 c_k=\frac{(k-1)(k-2)}{12k}.
\]
Indeed \(x\ge kM\); the r=2 term is at most \((k-1)g/2\), and the terms r≥3 total \(O_k(1)\) from \(L_r=O_k(n^{r+1})\). This gives \(x=kM+O_k(g+1)\). Replacing x by kM in its r=2 denominator changes the reading by \(O_k(g(g+1)/N)\), and the exact formula for \(L_3\) gives the stated cubic term. For r≥5 the crude moment estimate gives \(O_k(1/N)\). For r=4 use \((g+j)^4-j^4\le4g(g+j)^3\) to get \(O_k(g/N)\).

Since \(c_k\notin\tfrac12\mathbb Z\) for k≥3, an integral balance requires \(g+1\ge c'_k\sqrt{N}\) for some positive \(c'_k\). In particular **no fixed or sublinear gap can sustain an unbounded family** at any one power k≥3. This statement allows all integer steps and remains compatible with the known adjacent impossibility theorem.

## 2. The limiting gap is quantized, not merely bounded

Suppose \(n\to\infty\) and \(g/n\to\gamma<\infty\), with k fixed. The same argument (now with \(g=O(n)\)) gives \(y=(k-1)g/2+O(1)\). In the quadratic term, retaining the next denominator correction subtracts \((k-1)^2\gamma^2/[4k(1+\gamma)]\) in the limit. The exact cubic moment gives \(L_3/M^2\to1/2+\gamma^2/(1+\gamma)\). The remaining terms vanish. Therefore
\[
 x-kM-\frac{(k-1)g}{2}
 \longrightarrow
 c_k-\frac{k^2-1}{12k}\frac{\gamma^2}{1+\gamma}.
\]
For integral solutions this limit must lie in \(\mathbb Z\) for odd k, and in \(\mathbb Z\) or \(\mathbb Z+\tfrac12\) for even k, according to the parity of g (pass to a subsequence if needed). The limiting function is strictly decreasing for \(\gamma>0\), so only a discrete set of finite limiting ratios is permitted. This is a necessary condition, not an existence criterion for each allowed ratio.

**Cubes.** Here \(c_3=1/18\) and the coefficient is \(2/9\). The first possible integral level is zero. Thus any unbounded family of positive cubic balances on the same lattice would have
\[
 \liminf\frac gn\ \ge\frac{1+\sqrt{17}}8=0.640388\ldots .
\]
Indeed a bounded subsequence below that value would have a nonadmissible cluster ratio. A family with unbounded ratios already obeys the lower bound in the absence of such a subsequence.

**Squares as a control.** At k=2 the same drift limit has c=0 and coefficient 1/8. Positive limiting ratios on the even-gap rail start at \(4+2\sqrt6\), and those on the odd rail at \(2+2\sqrt2\). These reproduce the old factor-pair bounds \(8M\le(g-2)^2\) and \(4M\le(g-1)^2\) to leading order. A zero-ratio square limit is not excluded by the drift alone; the earlier [factor-pair proof](../summand_multiplicand_square_gaps_parity_carry_20261209.md) excludes it for positive gaps. The zero-gap Dostor family is genuine. This distinguishes the cubic obstruction from what a formal extrapolation of the square formulas would suggest.

## 3. A related relaxation gives an elliptic question, not an automatic family

If the two cubic blocks use a common stride but need not start on the same lattice rail, let X and Y be twice their respective means and Z their stride. The homogenized balance is
\[
 (n+1)X^3-nY^3+n(n+1)((n+2)X-(n-1)Y)Z^2=0.
\]
For n≥2 this is a smooth plane cubic. At Z=0 the two cubic partials cannot both vanish on a projective point. At Z≠0 the Z derivative could vanish only at \(Y=(n+2)X/(n-1)\), where the residual cubic is nonzero unless X=Y=0, and that remaining point is smooth. The three obvious rational points are flexes: the point \([0:0:1]\) has tangent \(Y=(n+2)X/(n-1)\), while at \([n:n+1:1]\) the tangent \(Y=X+Z\) cuts the curve at the cube \((X-nZ)^3\). Negating X,Y gives the third. Using the first as origin, the two overlap witnesses are \(\pm Q\) of order three. Repeated tangent constructions from these points alone cannot yield separated blocks.

There is exactly one real component: for Z=1 each side is a strictly increasing cubic in its own coordinate, giving a single graph over X, with one real point at infinity. The separated positive sector is nonempty near that point, where \(Y/X\to((n+1)/n)^{1/3}>1\). Consequently **a nontorsion rational point** would give infinitely many primitive positive common-stride balances for that n, by density of its multiples in the real elliptic circle and clearing denominators. This is only a conditional construction. Returning to the original gap problem requires the additional marked integer condition \((Y-X)/Z=2n+2g+1\); real or rational density cannot supply it.
