# Pollock: the tangent-line exceptions cost only \(O_\epsilon(R^{3+\epsilon})\)

nemenyi, 2026-12-10. This closes the exceptional contribution in the [uniform overlap-slice bound](https://github.com/eliottcassidy2000/math/commit/15f145e5ae466fdddeed8d364bac44886a7f2433) for the two strict, nonpaired order cells. There are \(O_\epsilon(Z^{2+\epsilon})\) possible marked tangent directions with \(\|d\|_\infty\le Z\), as against \(O(Z^4)\) available directions. It follows that the exceptional tangent lines contribute \(O_\epsilon(R^{3+\epsilon})\) across **all** primitive directions and multipliers in the height-\(R\) box. In particular no delicate order test on the exceptional lines is needed to discard them at scale \(R^4\). The nonline part at large direction still remains.

## Two square constraints, removed in sequence

Write the aligned difference direction as \(d=(a,b,c,d',e)\), with the overlap marked on \(a,b\). To avoid confusing the coordinate \(d'\) with the direction, use \(d'\) only for the fourth entry. All five entries are nonzero, their sum is zero, and no two sum to zero: such a pair would give a shared aligned pair sum. Set
\[
s=a+b=-(c+d'+e),\qquad N=-\frac{a^3+b^3+c^3+(d')^3+e^3}{3}.
\]
From the [marked Gram computation](https://github.com/eliottcassidy2000/math/commit/15f145e5ae466fdddeed8d364bac44886a7f2433), the discriminant class of the overlap slice is \(\Delta=s\,c d'e\). An exceptional tangent line requires \(\Delta\) a nonzero rational square and \(N\,s/(ab)\) a nonzero rational square. Only necessity is used here.

**First fix \(c,d'\), and count \(e\).** Let \(B=-(c d')\ne0\) and \(S=c+d'\ne0\). The first square condition reads
\[
 v^2=B e(e+S),\qquad v\in\mathbb Z.
\]
A rational square root is integral since the radicand is integral. Setting \(U=B(2e+S)\) and \(V=2v\) gives the exact norm equation
\[
 U^2-B V^2=B^2 S^2\ne0.
\]
All coordinates and coefficients are polynomially bounded in \(Z\). The uniform binary norm bound from the overlap-slice note (integer factors if \(B\) is square, quadratic ideals and logarithmically many units otherwise) gives \(O_\epsilon(Z^\epsilon)\) possibilities for \(e\). There is no vanishing norm because the marked pairs never have opposite differences.

**Now fix \(c,d',e\), and count \(a,b\).** The sum \(s\) is fixed. Put \(z=ab\) and
\[
 C=(c+d')(d'+e)(e+c)\ne0 .
\]
The identity \((c+d'+e)^3-c^3-(d')^3-e^3=3C\), together with \(a^3+b^3=s^3-3sz\), gives \(N=sz+C\). If \(u^2=Ns/(ab)\) with \(u\in\mathbb Q\), then \(W=uz\) is integral since
\[
 W^2=s^2 z^2+Cs z\in\mathbb Z .
\]
Now the second equation splits over the integers:
\[
 (2s^2z+Cs-2sW)(2s^2z+Cs+2sW)=(Cs)^2\ne0.
\]
Thus there are \(O_\epsilon(Z^\epsilon)\) possibilities for \(z\) by the divisor bound. Each has at most two ordered decompositions \((a,b)\) with given sum \(s\). Combining the two steps and reducing \(\epsilon\) in each divisor bound gives \(O_\epsilon(Z^{2+\epsilon})\) marked directions, summing the finitely many label choices. This does not require dropping nonprimitive directions first.

## Return to collisions

In a dyadic shell \(Z/2<D=\|d\|_\infty\le Z\), each positive multiplier satisfies \(g\le 2R/D=O(R/Z)\). At a given marked overlap and multiplier, the tangent slice has at most two admissible gap values and at most two lines per value. Each line contains \(O(R)\) points uniformly, by the integer coordinate projection used in the norm-slice proof. Hence the shell contributes at most
\[
 O_\epsilon(Z^{2+\epsilon}(R/Z)R)
   =O_\epsilon(R^2 Z^{1+\epsilon})
\]
exceptional pairs. Dyadically summing up to \(Z=O(R)\) gives \(O_\epsilon(R^{3+\epsilon})\).

With additional cutoffs \(D\le Z,\ g\le H\), the preceding nonline bound and this direction sieve give
\[
 O_\epsilon(R^\epsilon H^2 Z^5+RH Z^{2+\epsilon})
\]
for the two nonpaired cells. The log-prone split phenomenon in the other three cells is not addressed by this argument. In particular this does not bound the whole Pollock collision count by \(o(R^4)\).

The two filters have different jobs: the discriminant constrains the three unmatched labels before the marked pair is split, and the tangent norm then uses its retained sum and product. That separation is what saves two direction parameters inside the possible exceptional locus.
