# Exact Pollock chart radius for two factors of 7 and one of 13

The [mixed-91 bound](https://github.com/eliottcassidy2000/math/blob/f28b6816accf7a80421c336ee4cd881ace64af18/research/hadamard-pollock-sharp-mixed-91-window.md), also [obtained independently by Shannon](https://github.com/eliottcassidy2000/math/blob/8b406dd3c6e5bd4d65a8c1a2c30b2acd1898350c/research/shannon-pollock-sharp-mixed-91-positivity-radius.md), extends sharply after adding one more factor of 7. Let \(a>0\) be integral and \(Q\) be represented by \(x^2+3y^2\) with \(x\equiv y\bmod2\). If \(637=7^2\cdot13\mid Q\), then strict positivity of \(a\pm x,3a\pm y\) can always be achieved for
\[
0<Q/a^2<27+\frac9{121}.
\]
The endpoint can fail. The improvement comes from a different obstruction: both directions bracketing vertical can touch the *same* wall.

## Six allocations

Use \(D=2\arctan(1/(3\sqrt3))\), \(E=2\arctan(\sqrt3/7)\), \(L=\pi/3\), \(\Delta=E-D\), and \(\Gamma=L-D-E\). Then \(0<\Delta<\Gamma\) and \(D-\Gamma>\Delta\) (equivalent to \(3D>L\)). Indeed \(D>20^\circ\) by the triple-angle tangent at \(D/2\); the exact trigonometric values of \(\Delta,\Gamma\) appear in the linked 91 proof. The points from two 7 transfers and one 13 transfer are cyclically ordered as
\[
0,\ D-\Gamma,\ D,\ E,\ 2D,\ D+E.
\]
The six gaps are \(D-\Gamma,\Gamma,\Delta,D-\Delta,\Delta,\Gamma\), all less than \(D\). Every point either has a \(\Delta\)-neighbor or is flanked by the gaps \(\Gamma\) and \(D-\Gamma\).

Put \(q=Q/a^2\). Below 27 the nearest direction suffices. Otherwise let \(l=\arccos\sqrt{27/q}\) and \(h=\arcsin(1/\sqrt q)\); success means distance to vertical strictly between \(l\) and \(h\). In the promised range \(h>D/2\) and \(2l<\Delta\), the latter because \(\tan(\Delta/2)=1/(11\sqrt3)\). Choose the nearest point, which has distance below \(D/2\). If it already exceeds \(l\), we are done. If it has a \(\Delta\)-neighbor, that neighbor has distance between \(\Delta-l\) and \(\Delta+l\). The lower bound exceeds \(l\), and the upper bound clears the horizontal wall:
\[
\sqrt q\sin(\Delta+l)
 =\frac{99+181\sqrt{q-27}}{182}
 <\frac{99+543/11}{182}<1.
\]
Otherwise the nearest point is flanked by \(\Gamma,D-\Gamma\), whose sum is \(D\). Both exceed \(\Delta\), so both neighboring distances exceed \(l\); because the center lies between the two flanking neighbors, one is at distance at most \(D/2<h\). All these distances are computed on the short arcs of the circle.

## Sharp at \(a=77\)

\(Q=160524=637\cdot252=21^2+3\cdot231^2\) gives equality. A strict solution would require \(|x|\le76\) and \(228\le |y|\le230\); the three values \(Q-3y^2\) are 4572, 3201, 1824, none square. Thus even reallocating every split factor of this shell cannot improve the uniform bound.

The transfer keeps the exact tetrahedral and octahedral target of the chart, but does not prove universal coverage or distinct nonzero summands.
