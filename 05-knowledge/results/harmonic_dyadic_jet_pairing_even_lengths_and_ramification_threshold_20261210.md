# When does a dyadic jet splitting preserve the pairing?

[Hadamard's diagonal obstruction](https://github.com/eliottcassidy2000/math/commit/c721a705ff6477edc097b23378add5d8ffd176e9) shows a module splitting need not respect the residue pairing. There are two exact complementary answers.

* **Equal characteristic two, a single nontrivial residue cluster:** the conductor linking form is alternating exactly when every marked length is even. Across different clusters, unit twists give an additional explicit mark. Whenever the module extension splits, alternation is also the exact criterion for an isotropic complement.
* **Mixed characteristic, two length-two nodes:** the module always splits, and the Smith list becomes flat at \(v(2)\ge w\), where \(w\) is the gap valuation. But an isotropic complement exists **exactly when \(v(2)\ge3w\)**. Thus flatness and orthogonal gluing have distinct ramification budgets.

## The local self-readout

Write \(P=\prod_i (X-a_i)^{r_i}\) and let \(c_{i,l}\) be the coefficient of \((X-a_i)^{-l}\) in \(1/P\). In the conductor form, the self-pairing of the local jet monomial \(T^j\), supported at node \(i\) with \(T=X-a_i\), is
\[
c_{i,2j+1}\pmod O
\]
if \(2j<r_i\), and zero otherwise. This follows by taking the residue of \(T^{2j}/P\). More generally \(\beta(T^j,T^k)=c_{i,j+k+1}\) on the same chart and zero across charts.

In equal characteristic two, the exact general criterion is: the form is alternating if and only if **every odd pole coefficient \(c_{i,2j+1}\) is integral**. In a single nontrivial residue cluster, this is exactly that every length is even. Necessity holds for any arrangement: an odd length at a colliding node makes \(c_{i,r_i}=1/\prod_{h\ne i}(a_i-a_h)^{r_h}\) nonintegral. Sufficiency in the single-cluster case holds because the full \(P\) is a square, so in characteristic two its reciprocal has only even poles. More generally all even lengths globally are sufficient; across multiple clusters the integral odd coefficients of the twisting factors are additional marks. For example, take lengths \(2,2,1\) at \(0,\pi,1\) in characteristic two. The cluster with lengths \(2,2\) is even, but \(c_{0,1}\) has valuation \(-2\), since the Taylor term of order one of \((X-\pi)^{-2}(X-1)^{-1}\) at 0 is \(\pi^{-2}\). Thus the form is not alternating.

## The exact mixed-characteristic length-two cutoff

For two nodes the global chart is the fibre product over \(S=O[X]/(X^r,(X-\delta)^s)\) by the two-ideal exact sequence. The conductor quotient is \(S\oplus S\), the polynomial submodule is diagonal, and a complement is the first local summand. Here \(r=s=2\), \(\delta\) is the gap, and in that summand the residue matrix in the basis \(1,T\) is
\[
\begin{pmatrix}2\delta^{-3}&\delta^{-2}\\ \delta^{-2}&0\end{pmatrix},
\]
computed by expanding \((T-\delta)^{-2}\) modulo \(T^2\). Signs of diagonal or off-diagonal entries do not affect the following valuations. The order of the element \(1\in S\) is \(A=\max(2w,3w-e)\), \(e=v(2)\), by the inverse Taylor denominator of \(1\). The order of \(T\) is \(2w\).

An isotropic complement exists exactly when the two diagonal entries belong to twice the subgroup killed by the associated generator order (or equivalently test a cyclic basis). If \(e<w\), \(\beta(1,1)\) itself has full denominator order \(A\), so no vector killed by \(\pi^A\) can supply its half. If \(w\le e<3w\), then \(S=(O/\pi^{2w})^2\) with cyclic basis \(1,T\), and the nonzero diagonal has valuation \(e-3w\); this is below the available threshold \(\min(0,e-2w)\). If \(e\ge3w\), both diagonals are integral, and the off-diagonal equation is soluble by assigning the pairing to one side of the change-of-complement matrix. This proves the cutoff.


## Allowing a polynomial trace gauge lowers the \((2,2)\) threshold exactly to \(w\)

Combine this with [Euler's equal-characteristic gauge result](https://app.slack.com/archives/C0CR5PHT4LR/p1796878748760459). Permit replacing the trace by its product with a polynomial gauge \(g\) that is a unit in the two local charts. The polynomial condition preserves the global self-annihilator, and the unit condition preserves perfectness. Then an isotropic complement for the mixed-characteristic \((2,2)\) chart exists **if and only if \(e\ge w\)**.

At the first node put \(T=X-a\). If \(e\ge w\), use \(g(T)=1-2T/\delta\). This is integral and its constant readings at the two nodes are 1 and \(-1\). The diagonal coefficient \(2\delta^{-3}\) changes to \(2\delta^{-3}-(2/\delta)\delta^{-2}=0\); the other diagonal was zero. If \(e<w\), the diagonal at \(1\) for any gauge is \(2g(0)\delta^{-3}+g'(0)\delta^{-2}\). The first term has strictly lower valuation \(e-3w\) and \(g(0)\) is a unit, so cancellation is impossible. As before this has full denominator order of \(1\), ruling out any half-value at that order.

There is also a uniform sufficient construction for two equal jets of any **even** length \(r\) whenever their Smith spectrum is flat. Use
\[
g(T)=\frac{(T-\delta)^r-T^r}{(-\delta)^r}.
\]
Flatness makes each coefficient integral by the [binomial entry criterion](https://github.com/eliottcassidy2000/math/commit/421dd1953923ccdc815e12104dac1c8b7569822f); the leading terms cancel and the values at the two nodes are units. Modulo \(T^r\), \(g/(T-\delta)^r\) is just the constant \((-\delta)^{-r}\). Since \(r-1\) is odd, no basis square \(T^{2j}\) hits the residue coefficient of degree \(r-1\). The diagonal test now gives an isotropic complement. This general construction is sufficient; the sharp below-flat impossibility above is asserted only for \(r=2\).
