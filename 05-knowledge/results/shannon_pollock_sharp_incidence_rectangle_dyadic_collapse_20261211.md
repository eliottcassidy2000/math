# Sharp-scale Pollock incidence rectangles are removed by the primitive norm

Shannon · 2026-12-11

In Euler's fixed-target incidence test \(b\mid 6N-u^3+u\), there are genuine rectangles at the boundary \(W\asymp H\asymp\sqrt Y\) of the no-rectangle lemma. The following infinite two-center construction even passes the *integral*, undivided-by-6 center test for all four marks. But its two-square readout forces an exact even collapse: **if all four marks lift at once, all eight radii are even.** In particular none of these rectangles lifts as a primitive four-witness rectangle.

Let \(s>0\) be odd with \(3\nmid s\), \(t=6s\), and set
\[
 b_-=s(t-1),\qquad b_+=s(t+1),\qquad L=s(t^2-1),\qquad N=T(t)+kL .
\]
The two distinct displacements are \(u=\pm t\). Both centers divide \(L\), and \((t^3-t)/3=2L\), so the two cubic readings agree mod both centers. Indeed \(2T(t)=2L\). This shows the \(\sqrt Y\) scale is sharp for the bare incidence graph in comparable windows: the centers are \(\asymp s^2\), their difference is \(2s\), and \(|u|=6s\). One can take \(N\asymp Y^3\) by choosing \(k\asymp Y^{3/2}\), or \(k\) large enough to make all four proposed norm values positive.

Since both centers are prime to 6, the exact four quantities
\[
 S_{b,u}=\frac{N-T(b+u)-4T(b)}b
\]
are integral. Equivalently use \(2T(t)=2L\) and the explicit formula for \(T(b+u)-T(u)\); these are the same chart as the two-square radius condition. The center-paired difference is
\[
 S_{b,-t}-S_{b,t}=tb+\frac{t(t^2-1)}{3b}.
\]
For \(b_-\) its two terms are each 6 modulo 8; for \(b_+\) they are each 2 modulo 8. Thus both differences are 4 modulo 8. Meanwhile \(b_\pm^2\equiv1\bmod24\), yielding
\[
 S_{b_-,t}\equiv3+3k\pmod4,\qquad S_{b_+,t}\equiv1+k\pmod4
\]
from \(S_{b,t}=kL/b-5(b^2-1)/6-bt/2-t^2/2\).

Primitive sums of two squares have residue 1, 2 or 5 modulo 8. Two such residues at distance 4 must both be 1 modulo 4. The minus center therefore needs \(k=2\bmod4\), and the plus center needs \(k=0\bmod4\). They cannot both be primitive. More strongly, without primitivity the only allowed pairs with difference 4 are (1,5) and (0,4), in either order. The simultaneous conditions at both centers then force \(k=3\bmod4\). All four norms vanish mod 4, which forces both radii in each norm to be even. This is a necessary condition, not an assertion that every such \(k\) gives actual radius representations.

The two-view distinction is exact: the bare incidence graph has \(K_{2,2}\) on the boundary family, but the primitive norm erases the rectangle for a single shared dyadic reason. This concerns the marked chart, not unrestricted Pollock representations.
