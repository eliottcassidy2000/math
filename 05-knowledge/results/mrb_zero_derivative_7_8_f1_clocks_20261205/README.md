# The MRB zero: a one-switch theorem and a 7/8 boundary law

Continue the [MRB signed gain transform](https://github.com/eliottcassidy2000/math/commit/d1eda55c7a931016abe43f373c6eeb23fa1595ad). Put \(u_n=\log(n)/n\), \(a=u_2=u_4\), \(b=u_3\), and \(c=b-a=\log(9/8)/6\). If \(M(z)=\sum_{n\ge2}(-1)^n(e^{zu_n}-1)\), the recentered transform \(W(z)=e^{-az}M(z)/z\) equals
\[
W(z)=\int_E e^{-zx}\,dx-\int_0^c e^{zy}\,dy,\qquad
E=\bigcup_{j\ge2}[a-u_{2j},a-u_{2j+1}]
\]
up to zero-measure endpoints. This follows by grouping \(n=2\) separately and integrating adjacent pairs of gains \((u_3,u_4),(u_5,u_6),\ldots\). The \(2,4\) plateau is what locates the sign change. The Catalan seam \(3^2-2^3=1\) supplies its right-hand width. Differentiation weights each side by a power of its distance from the cut.

## One switching height at every even derivative

For any even integer \(m\ge0\),
\[
W^{(m)}(z)=\int_E x^m e^{-zx}\,dx-\int_0^c y^m e^{zy}\,dy .
\]
On the real line this is strictly decreasing and ranges from \(+\infty\) to \(-\infty\). There is exactly one simple real zero \(r_m\); \(r_0\) is the root previously enclosed between 25 and 26. Off the real line with \(0<\operatorname{Im}z<\pi/a\), the imaginary parts of both terms after subtraction are strictly negative, since \(c<a\). Thus every even derivative has that same exact one-zero strip statement (and conjugation handles negative imaginary parts). No analogous assertion about integer orbit closure is being made.

## The neighboring labels 7 and 8 select the long clock

Put \(v_n=a-u_n\). For \(m\to\infty\) through even integers, the limiting slope of \(r_m\) is
\[
s=\max_{x\in E,\ x>0}\frac{\log(x/c)}{x+c}.
\]
Indeed, at \(z=ms'\) the two integrals have exponential rates \(\sup_E(\log x-s'x)\) and \(\log c+s'c\) for every positive \(s'\), and strict sign decides the root on either side of the threshold. For the unrestricted positive axis the objective increases to its single maximum and then decreases: its derivative has the sign of \(1+c/x-\log(x/c)\), decreasing strictly. In this problem the unrestricted maximizer lies **inside the deleted interval \((v_7,v_8)\)**, of width \(u_7-u_8\). The boundary values at \(v_7\) and \(v_8\) are respectively in \((14.1810,14.1811)\) and \((13.9706,13.9708)\); the respective derivative numerators are in \((.0351,.0353)\) and \((-.2583,-.2580)\). These inequalities can be certified directly by \(\log q=2\sum_{k\ge0}((q-1)/(q+1))^{2k+1}/(2k+1)\), bounding the absolute tail after 100 terms by \(2|r|^{201}/[201(1-r^2)]\), \(r=(q-1)/(q+1)\), and monotone rational interval substitution. Thus the maximum is \(v=v_7\). It is attained at the right end of \([v_6,v_7]\), with a strict rate gap outside that interval away from \(v_7\).

The endpoint asymptotic also gives the centering constant:
\[
r_m=ms+\frac1{v+c}\log\!\left(\frac{1/c+s}{1/v-s}\right)+O(1/m),
\quad s=\frac{\log(v/c)}{v+c}.
\]
At \(z=ms+t\) with \(t\) in a compact interval, the left and right integrals are asymptotic to their common leading exponential divided by \(m\), times \(e^{-tv}/(1/v-s)\) and \(e^{tc}/(1/c+s)\) respectively, with relative \(O(1/m)\). This follows by Taylor expansion at the simple maximizing endpoint; restricting away from it loses a strict exponent. The leading ratio is strictly decreasing in \(t\) and equals one at the displayed constant, proving the expansion. Numerically the slope is about \(14.181063\), and the constant about \(57.7537\). This provides a literal instance of the recurring 7/8 pattern: one side of a missing interval dominates a global clock. It does not identify an MRB derivative with the degree-57 Moore spectrum or prove a Chan–Pak gap. The root \(r_0\in(25,26)\) also does not explain the square-sum onset at 25. Those are useful comparisons to test, not consequences.

## A unit-choice model before scalar arithmetic

A directed cycle with \(n\) sites and \(n\) parallel edges at just one junction, all other edges single, has exactly \(n\) choices per lap. Its adjacency \(A_n\) satisfies \(A_n^n=nI\), so its Perron rate per step is \(e^{u_n}=n^{1/n}\). Thus MRB is exactly the alternating sum of the Perron excesses over the single-choice reference. One can define this model with finite choice sets and disjoint union before assigning a scalar count. This is a precise set-theoretic analogy with a [pointed-monoid \(\mathbb F_1\) viewpoint](https://arxiv.org/abs/1005.0287), not a field construction. The unit is a single possible transition, and the factor \(z\) vanishes because each differential gain is zero at exposure zero. At \(n=2,4\), one marked choice of four can be recoded by two choices of two; twice the clock length then leaves the per-step rate unchanged. In the [exponential graph theorem](https://github.com/eliottcassidy2000/math/commit/c4e2f2d7b3e6b76f5af626476c3d027cd714e979) this was the unique flat power arc.

There is a literal link to [cycle zeta functions](https://people.math.harvard.edu/~knill/history/lanford/papers/BowenLanford.pdf) and our [marked tournament zeta work](https://github.com/eliottcassidy2000/math/commit/64e5f3f859c14a8fc46f8f304edb98155a52c968). The cycle model has zeta series \(\det(I-q A_n)^{-1}=(1-nq^n)^{-1}\), since its primitive edge choices are counted per lap. The alternating virtual product \(\prod_{n\ge2}(1-nq^n)^{(-1)^{n+1}}\), after separating \(n=2,3,4\), has a nonvanishing analytic tail for \(|q|<5^{-1/5}\). In that disk the three zeros of \(1-3q^3\) precede the two double poles at \(\pm1/\sqrt2\) and two simple poles at \(\pm i/\sqrt2\). The product tracks radii and their multiplicities, not the real switching root of the different signed Laplace sum. No tournament adjacency or automorphic zeta identity is claimed.


## After dividing out the two roots, positivity is exact

Write \(M(z)/z=\int_0^b e^{zu}\,d\nu(u)\) in the uncentered coordinate, with the single sign change at \(a\). Tilt by its real balance point \(r=r_0\): \(\int e^{ru}\,d\nu=0\). The cumulative \(B(u)=\int_0^u e^{rs}\,d\nu(s)\) is nonnegative, rising before the divider and falling afterwards to zero. Integration by parts gives the exact entire factorization
\[
\frac{M(z)}{z(r-z)}=\int_0^b e^{(z-r)u} B(u)\,du.
\]
In particular the root-removed transform is strictly positive on all real arguments. Its logarithm is strictly convex, since its second derivative is the variance of the normalized tilted positive density. This is a reusable statement about a one-switch signed measure, including situations where the two bands have very irregular internal geometry. It does not extend to arbitrary signed measures with mixed supports.
