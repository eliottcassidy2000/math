# The two-pencil branch of the sheared gonality law

A short neighboring-slope bank previously had a one-pencil rule below a determinant cutoff. For two offsets separated by an integer \(D\), the whole Haar joint law in the individual unique-pencil range \(0<t<1\) has an exact positive correction above that cutoff. Each new determinant channel starts at \(t=\sqrt{j/D}\) and grows cubically, with an explicit coefficient.

Write \(B_t=\{(x,y):|x|+|y|\le t\}\), \(S_D(x,y)=(x,y+Dx)\), and \(C_t=S_{-D}B_t\). For a Haar unimodular lattice let \(P_D(t)\) be the probability of one nonzero vector in each of \(B_t,C_t\). These are the two shifted gonality events in the common lattice frame. For \(D\ge2\):
\[
 P_D(t)=\frac{2t^2}{(D+2)\zeta(2)}
       +\frac{1}{2\zeta(2)}\sum_{1\le j<Dt^2}\frac{\varphi(j)}{j}\, I_{j,D}(t),
\]
where the following expression is an ordinary two-variable integral of interval lengths:
\[
 I_{j,D}(t)=\int_{v\in B_t}
       \left|\,\left\{\lambda\in\mathbb R:
             \lambda v+j\,v^\perp/|v|^2\in C_t\right\}\,\right|\,dv .
\]
A term at equality contributes zero. For \(D=0,1\) the one-line term already gives the whole law for \(t<1\). For each fixed \(1\le j<D\), the new contribution as \(E=Dt^2-j\downarrow0\) is
\[
 \frac{\varphi(j)}{2j\zeta(2)}\,I_{j,D}(t)
 =\frac{2D^2\varphi(j)}{3\zeta(2)j^3(D^2-1)^2}\ E^3+O_{D,j}(E^4).
\]
Thus the first departure from the one-pencil formula is a *two-pencil event* with cubic onset, not a correction to its common-pencil census. For example \(D=2\) has first coefficient \(8/(27\zeta(2))\) in the coordinate \(2t^2-1\).

## Exact pair unfolding

Each diamond separately contains at most one primitive unoriented lattice line when \(t<1\): the determinant of two \(B_t\) vectors has absolute value at most \(t^2<1\), and \(C_t\) is an area-preserving shear. Hence the event indicator is exactly the product of the two counts of unoriented primitive lines. The equal-line contribution is \(|B_t\cap C_t|/(2\zeta(2))\) by the [primitive Siegel formula](https://arxiv.org/abs/2310.03459); the interval at first coordinate \(x>0\) has length \(2t-(D+2)x\) up to \(x=2t/(D+2)\), giving the displayed area term.

For independent oriented primitive vectors in one lattice, positive determinant \(j\) has exactly \(\varphi(j)\) distinct \(\mathrm{SL}_2(\mathbb Z)\)-orbits, the pairs \((e_1,(a,j))\) with \(\gcd(a,j)=1\) modulo \(j\); the stabilizer of such a pair is trivial. To unfold, parametrize the two columns of an area-one matrix by \((v,v^\perp/|v|^2+\xi v)\); the Haar density is \(dv\,d\xi/\zeta(2)\), normalized by first unfolding one primitive vector with \(\xi\bmod 1\). Then the second vector of the oriented pair is \(jv^\perp/|v|^2+(a+j\xi)v\), giving the \(1/j\) from the change of variables. Negative determinants match by negating one vector. Dividing the oriented pair count by four gives the factor \(1/(2\zeta(2))\). The maximum determinant on \(B_t\times C_t\) is \(Dt^2\) if \(D\ge1\), by evaluating the bilinear function on the diamond vertices; for \(D=0\) it is \(t^2\). This proves the finite determinant sum. Where the seminar's common-lattice equidistribution applies, the formula is the limit for the finite shifted slope pair at the scaled height \(t\); boundaries are Haar-null by the same primitive-vector unfolding.

## Cubic arrival from two diamond corners

The integral \(I\) can also be written as the coarea integral of \(\delta(\det(v,w)-j)\) over \(B_t\times C_t\): in the second coordinate use \(w=\lambda v+\eta v^\perp/|v|^2\), a unit-Jacobian change, so \(\eta=\det(v,w)\). For fixed \(D>1\) the maximum \(Dt^2\) has exactly two positive-determinant attaining pairs. At one of them write \(v=(t-a,b)\) and the unsheared second vector as \((-t+c,d)\), with \(|b|\le a,\ |d|\le c\). The determinant is
\[
 D(t-a)(t-c)+(t-a)d+(t-c)b .
\]
Its deficit from the maximum is \(t[D(a+c)-b-d]+O((a+c)^2)\). In each sign quadrant write \(a=|b|+u,\ c=|d|+z\). Four independent nonnegative variables then have linear deficit coefficients \(t(D-\operatorname{sgn}b),t(D-\operatorname{sgn}d),tD,tD\). All are positive, so only variables \(O_{D,j}(E)\) contribute. Rescale by \(E\) and solve for either filler variable: the derivative is \(tD+O(E)\) and the remaining simplex boundary moves by \(O(E)\) after rescaling. The quadrant contributes its linear simplex density
\[
 \frac{E^3}{6t^4 D^2(D-\operatorname{sgn}b)(D-\operatorname{sgn}d)}+O_{D,j}(E^4).
\]
Sum over the four sign choices and the two attaining pairs. Since \(t\to\sqrt{j/D}\), this gives \(I_{j,D}(t)=4D^2E^3/[3j^2(D^2-1)^2]+O_{D,j}(E^4)\). The other determinant channels, if present, remain in the exact sum.

The companion numerical check integrates the two-dimensional interval lengths near five distinct onsets. The formula and onset proof do not rely on numerical quadrature.
