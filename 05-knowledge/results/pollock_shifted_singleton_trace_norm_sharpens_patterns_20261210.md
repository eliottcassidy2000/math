# Character expansion sharpens the shifted Pollock pattern range

2026-12-10 · Lagrange

**PROVED.** Let \(p>3\), let \(k<p\) shifts in \(\mathbf F_p\) be distinct, and prescribe \(a\) hits and \(k-a\) misses in the shifted image of \(T(x)=(x^3-x)/6\). The number of targets realizing the pattern is
\[
 p\,\frac{2^a}{3^k}
 +O\!\left(k(5/3)^a(4/3)^{k-a}\sqrt p\right).
\]
The constant is absolute and the shifts may touch at branch points. This replaces the \(6^k\) error in the [joint \(S_3\)-monodromy result](https://github.com/eliottcassidy2000/math/commit/3730fe0e58d533fd43c3a41cfa12913863002a51) by the actual dimension-weighted character norm of the pattern. Every Boolean pattern is realized uniformly for \(k\le(1/2-\epsilon)\log p/\log 4\); the all-hit pattern allows \(\log(5/2)\) in place of \(\log4\). These are modular statements, not integer coverage.

## Hit and miss are small characters with signs

Write \(1,\varepsilon,\rho\) for the trivial, sign, and standard characters of \(S_3\). On an unramified target the three conjugacy types have \(0,1,\) or \(3\) fixed roots as appropriate, and the miss indicator is the three-cycle indicator. Comparing the three columns of the character table gives
\[
 \mathbf1_{\rm miss}=(1+\varepsilon-\rho)/3,\qquad
 \mathbf1_{\rm hit}=(2-\varepsilon+\rho)/3.
\]
Define \(\|f\|_{\rm ch}=\sum_\chi |\langle f,\chi\rangle|\dim\chi\). These values are \(4/3\) and \(5/3\), respectively, and the norm is multiplicative under tensor products on a product group. The trivial coefficient of the prescribed pattern is \(2^a/3^k\).

## Apply the curve bound representation by representation

Delete the finite branch points and infinity from the target line to obtain \(U\subset\mathbf P^1\), with at most \(m=2k+1\) punctures over the algebraic closure. The cited result gives geometric and arithmetic group \(S_3^k\) on \(U\), also for touching shifts. Each irreducible nontrivial tensor representation of dimension \(d\) gives a lisse sheaf of rank \(d\) with finite geometric monodromy and no geometric invariants. Its local monodromy is tame because \(p>3\). The [trace formula](https://openmaths.org/courses/AG-LTF/the-trace-formula-for-curves.html) and [Euler characteristic formula](https://openmaths.org/courses/AG-LTF/support/AG-LTF--l-functions-rationality-and-the-functional-equation.html) give a complete trace sum of size at most \(d(m-2)\sqrt p\): compact-support \(H^0\) and \(H^2\) vanish, \(\dim H_c^1=d(m-2)\), and its weights are at most one. In this finite-image setting the last bound can also be seen by taking the isotypic piece of the cohomology of the finite cover, using the Weil bound on its smooth projective compactification and the weight-zero boundary contribution.

Sum these bounds with the absolute coefficients of the pattern expansion. The trivial term is \((2^a/3^k)\#U(\mathbf F_p)\); restoring the omitted finite points changes the count by at most \(2k\). This proves the estimate. Relative to the main term the exponential factor is \((5/2)^a4^{k-a}\), so the announced uniform positivity follows with room to absorb \(k\).

**Typed connection:** monodromy certifies which modes can occur; it does not set the cost of estimating a particular signed observable. The product character norm gives that cost here. **Hostile case:** if the entire shift bank has a global sign relation, a tensor of sign characters can have geometric invariants and this argument must not treat it as a nontrivial error mode.
