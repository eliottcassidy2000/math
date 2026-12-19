# The exact mixed-91 positivity radius

In the [split-center chart](https://github.com/eliottcassidy2000/math/blob/ad5e57ee3333d303d5bb5567c6992a6733f2dfc1/research/pollock-split-prime-hexagonal-positivity-49-91.md), let \(a>0\) be integral and \(Q=x^2+3y^2>0\) be represented with \(x\equiv y\bmod2\). Suppose \(91\mid Q\). The sharp uniform guarantee for strict positivity of \((a+x,a-x,3a+y,3a-y)\) is
\[
\frac Q{a^2}<27+\left(\frac{11}{179}\right)^2.
\]
Equality can fail even allowing every representation, not only the four produced by factor transfers. It is an exact statement for this chart and does not claim nonzero or distinct tetrahedral summands.

## The four orientations and the two walls

Write \(q=Q/a^2\). In the Eisenstein norm \(Q/4\), transfer one conjugate factor at 7 and one at 13. These transfers independently give four angles on the circle modulo \(\pi/3\). Set \(\delta=\arctan(1/(3\sqrt3))\), \(\varepsilon=\arctan(\sqrt3/7)\). The gaps are \(2\delta,\Delta,2\delta,\Gamma\), with
\[
\Delta=2(\varepsilon-\delta),\quad
\Gamma=\pi/3-2(\varepsilon+\delta),\qquad
(\cos\Delta,\sin\Delta)=\frac{(181,11\sqrt3)}{182},\quad
(\cos\Gamma,\sin\Gamma)=\frac{(179,19\sqrt3)}{182}.
\]
Thus \(0<\Delta<\Gamma<2\delta\). Every candidate has a short neighbor at distance either \(\Delta\) or \(\Gamma\).

Let \(d\) be distance to vertical after the best unit rotation, on that angle circle. The walls are \(\sqrt q\sin d<1\) and \(\sqrt q\cos d<\sqrt{27}\). Below 27, take the nearest angle, at distance at most \(\delta\). For \(27\le q<27+(11/179)^2\), put \(l=\arccos\sqrt{27/q}\). The nearest angle still clears the horizontal wall because \(q<28\) and \(\sin\delta=1/\sqrt{28}\). If its distance is at most \(l\), move to its short neighbor: this neighbor has distance between \(\Delta-l\) and \(\Gamma+l\), without wraparound. Here \(2l<\Delta\): indeed \(\tan l<1/80\), while \(\tan\Delta=11\sqrt3/181>1/10\). The new angle clears the other wall strictly, and the horizontal wall follows from
\[
\sqrt q\sin(\Gamma+l)
=\sqrt{27}\sin\Gamma+\sqrt{q-27}\cos\Gamma
=\frac{171+179\sqrt{q-27}}{182}<1.
\]
So the gap that matters after the vertical wall enters is the longer *short* gap \(\Gamma\), not the ordinary covering gap \(2\delta\).

## Sharp lattice witness

Take \(a=179\) and \(Q=865228=91\cdot9508=27\cdot179^2+11^2\). The shell contains \((11,537)\) on the vertical cut and \((179,527)\) on the horizontal cut. Any strict solution would have \(|x|\le178\) and \(528\le |y|\le536\). The nine possible values of \(Q-3y^2\), in order, are
\[
28876,25705,22528,19345,16156,12961,9760,6553,3340.
\]
None is a square. The first cut alone and second cut alone both have representations; the same representative cannot clear both at equality. This shows the constant is sharp without any assumption on the remaining prime factors of \(Q\).

The packet's first and third sums are unchanged, so the repair preserves both the tetrahedral and octahedral targets in the split-center chart.
