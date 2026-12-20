# The compact diamond phase energy has a separate front spring

Combine [the compact phase energy](https://github.com/eliottcassidy2000/math/blob/374f96b4eeb87a4efd181cbe25acbdb86e3e67fd/research/euler-erdos935-diamond-compact-microscopic-phase-energy.md) and [the free half-cell seam](https://github.com/eliottcassidy2000/math/blob/5205a9ceca002b6c3ea4bc33631181d3e5c3c350/research/euler-erdos935-diamond-compact-free-front-seam.md). Work in the normalized metric \(y\in[0,1]\) of a fixed compact physical window starting at zero, with total metric length \(S\), one unscored front interval, and \(M\) consecutive named intervals. This is not an expansion for the outer tail.

Let \(s\) be the front cutoff and \(s_*=1/(2M+1)\). The reference bank takes \(s=s_*\) and equal named widths on \([s_*,1]\). For another bank, set \(\xi_M=M^{3/2}(s-s_*)\), and write its named cuts
\[
 y_i=s+(1-s)i/M+u_i/M,\qquad u_0=u_M=0.
\]
If \(D_*\) denotes reference loss, then for every sequence with \(M^4(D-D_*)\) bounded above,
\[
 M^4(D-D_*)=\frac{S^3}{2}\xi_M^2+\frac{S^3}{4}\int_0^1 |u_M'(t)|^2\,dt+o(1).
\]
Here \(u_M\) interpolates the \(u_i\) at \(i/M\). The front moves on the \(M^{-3/2}\) scale, while the interior phase moves on the \(M^{-1}\) scale. There is no cross term. Conversely any fixed front displacement on its scale and any \(H^1_0\) phase profile admit simultaneous recovery. In particular at this order a freely adjustable front cannot subsidize moving pinned interior cuts.

## Proof

The analytic expansions in the cited notes give the front loss \(S^3s^3/3+\beta s^4+O(s^5)\) and each named loss \(S^3d^3/12+k(c)d^5+O(d^7)\), with \(c\) the metric midpoint and \(k\) smooth. The compact coercivity argument of the free-seam note, applied to bounded scaled excess rather than only minimizers, gives \(s=O(M^{-1})\), all named widths \(o(1)\), and cubic excess \(O(M^{-4})\) over the optimal reference cubic. To see the last point, put \(h=(1-s)/M\) and \(E=\sum_i(d_i-h)^2(d_i+2h)\). The cited fifth-power bound \(\sum d_i^5\le (2h)^4+4(\max d)^2E\) absorbs all but \(O(M^{-4})\) of the higher-order error; the front error is also \(O(M^{-4})\). Hence \(s-s_*=O(M^{-3/2})\) and \(d_i-h=O(M^{-3/2})\) uniformly. In particular the cuts converge uniformly to the reference grid, since even the sum of the absolute width errors is \(O(M^{-1/2})\).

Now \(M^4\beta(s^4-s_*^4)=o(1)\). The difference of summed fifth-order terms is \(o(M^{-4})\) since each width relative to \(1/M\) is \(1+O(M^{-1/2})\) and the midpoint shifts are \(o(1)\). The two cubic contributions separate exactly:
\[
 \frac{12}{S^3}(D-D_*)=F(s)-F(s_*)+E+o(M^{-4}),
 \qquad F(s)=4s^3+(1-s)^3/M^2.
\]
Since \(F''(s_*)=(12+o(1))/M\), the scaled first term is \(6\xi_M^2+o(1)\). Since \(d_i-h=(u_i-u_{i-1})/M\), the scaled \(E\) is \(3M\sum_i(u_i-u_{i-1})^2+o(1)\). Substituting gives the formula. For recovery sample a fixed \(H^1_0\) function and take \(s=s_*+\xi M^{-3/2}\); positivity and the energy limit follow by the interval-average derivative argument in the compact phase note.

## The optimal cutoff itself has a smaller systematic shift

For an actual minimizer, \(s=s_*-\beta/(2S^3M^2)+O_H(M^{-3})\). All positive widths are interior by the uniform relative estimate above. Vary \(s\) while keeping the relative widths on \([s,1]\) fixed; the affine movement of each midpoint is bounded, and widths change at rate \(-d_i/(1-s)\). Thus the derivative of the sum of all fifth-order terms and their smooth remainders is \(O(M^{-4})\). The cubic derivative, using \(\sum d_i^3=(1-s)^3/M^2+O(M^{-4})\), is \((S^3/12) F'(s)+O(M^{-4})\). The stationarity equation is \((S^3/12)F'(s)+4\beta s^3+O(M^{-4})=0\). First this gives \(s-s_*=O(M^{-2})\); inserting the smaller scale and expanding again gives the displayed bias.

Archive design cues: [Toda's marked tree and chord](https://github.com/eliottcassidy2000/math/blob/a3ba4157de135e72878977d99f8900081465bbe6/research/y555-triflection-toda-transfer-and-ramified-root-quotient.md) separates a boundary measurement from path transport; [Mondrian's fixed-axis completion](https://github.com/eliottcassidy2000/math/blob/1d810cfdfba372dba657f92eab3d19a980e9b49d/research/mondrian-one-axis-overlap-orders-and-strip-dp.md) motivates separating affine motion of the physical chart from its internal coordinates; [the Gilbreath marked-start wheel](https://github.com/eliottcassidy2000/math/blob/d4f802fce6fa84191e75a085772203577752685c/research/gilbreath-physically-marked-starts-primorial-exponent.md) motivates pricing the physical start separately rather than normalizing it away. These do not enter the analytic proof.
