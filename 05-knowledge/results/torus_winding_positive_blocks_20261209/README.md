# Marked torus windings as an inverse selector for positive square-sum blocks

This uses the distinction in [the earlier torus-knot winding work](../session171_knots_information_20261103/knots/NOTE.md): an exact primitive winding on a marked torus carries more than its deck-return residue. It extends [the signed interval norm palette](../signed_interval_norm_palette_20261209/README.md) and [the consecutive-square block inverse](../consecutive_powers_polygonal_parity_20261209/README.md). The winding now supplies a candidate absolute product; a separate integer-square test decides whether it lands. No identification of a discrete tournament path with an embedded knot is being made.

## 1. Exact inverse at a prescribed imbalance

Let the two adjacent positive blocks have lengths \(p>q\), imbalance \(r=p-q>1\) and width \(L=p+q\). Set
\[
 D_r=\frac{r^2(r^2-1)}{12}=dW^2,\quad d\text{ squarefree},\qquad
 P=pq.
\]
The preceding signed character dictates \(P^2=V^2+dW^2\). On the marked rational norm conic, every primitive nondegenerate solution has parametrization
\[
 (P_0,V_0,W_0)
 =\frac1g(u^2+dv^2,\ u^2-dv^2,\ 2uv),\qquad
 g=\gcd(u^2+dv^2,u^2-dv^2,2uv),
\]
for positive coprime \(u,v\) with \(u^2>dv^2\). The inverse slope is \(v/u=W_0/(P_0+V_0)\); \((u,v)\) is the marked primitive winding. For \(d=1\) either leg can be marked as the one supplied by \(W\). In the standard opposite-parity Euclid chart one may take the odd leg \(u^2-v^2\) or the even leg \(2uv\); in the general formula a leg swap for the Gaussian norm is encoded by the transformed rational slope. It is not automatically legal to swap axes for \(d\ne1\).

For a fixed \(r\) and marked winding (including the leg choice), the entire decision is:

1. Require \(W_0\mid W\). Fix \(P=P_0W/W_0,\ V=V_0W/W_0\).
2. Test if \(r^2+4P=L^2\). If so, \(L\) has the parity of \(r\), and \((p,q)=((L+r)/2,(L-r)/2)\).
3. Test the normalized first base \(\frac{P+V}{r}-\frac{L-1}{2}\) for positivity and its denominator against the desired stride. It is the sole root yielding an entirely positive progression.

Conversely each actual positive split is recovered by these tests in a winding chart. The winding search can also be bounded by the multiplicand data rather than by guessed block lengths: \(g\mid2d\) for coprime \(u,v\) (a common odd prime must divide \(u\) and \(d\), and has valuation one in the form sum and difference). Hence \(W_0\mid W\) forces \(uv\mid dW\). Enumerating these winding-factor pairs is finite and complete at prescribed \(r\).

## 2. The trefoil and the \((6,7)\) knot choose two different actual splits

At \(r=26\) we have \(d=1,W=195\). Use the odd-leg marking.

| Torus winding | Primitive norm triangle | Scale \(W/W_0\) | \(P\) | \(L\) | \((p,q)\) | Unit-stride ranges |
| --- | --- | ---: | ---: | ---: | --- | --- |
| \((3,2)\) | \((5,12,13)\) | 39 | 507 | 52 | \((39,13)\) | \(12,\ldots,50\) and \(51,\ldots,63\) |
| \((7,6)\) | \((13,84,85)\) | 15 | 1275 | 76 | \((51,25)\) | \(60,\ldots,110\) and \(111,\ldots,135\) |

For example the trefoil fixes \(P/W=13/5\), and \(26^2+4(195)(13/5)=52^2\) fixes the lengths. This is a true inverse read, not selecting a familiar knot after already knowing the lengths. But the axis is indispensable: the other Gaussian slope descriptions of the displayed triangles are \((5,1)\) and \((13,1)\), which are both the unknot once the winding marking is forgotten. An unmarked unknot cannot select the leg chart.

There is also a read using standard knot invariants on **nontrivial positive torus knots**. The [normalized Alexander polynomial](https://arxiv.org/pdf/1407.1795) is a quotient of the same centered characters used in the prior moment work. At \(z=e^t\) it expands as \(1+A_2t^2+\cdots\), where
\[
 A_2=\frac{(u^2-1)(v^2-1)}{24}.
\]
This follows by writing the quotient as \(\sinh(uvt/2)\sinh(t/2)/[\sinh(ut/2)\sinh(vt/2)]\) and using the preceding logarithmic quadratic moment. If \(G=(u-1)(v-1)/2\) is the genus (also half the Alexander span here), then
\[
 u+v=6A_2/G-G,\qquad uv=2G+(u+v)-1.
\]
Thus even these two topological readouts recover the unordered marked slope lengths before the arithmetic leg test. For the trefoil they are \(G=1,A_2=1\); for \((6,7)\) they are \(G=15,A_2=70\). Genus zero is exactly where this reconstruction breaks. An ordering and leg designation are additional input wherever the norm depends on them.

## 3. Inverse at a prescribed winding: congruent-number curves, not an infinite fixed-knot tape

Fix the norm class \(d\ne3\) and the primitive marked triple \(P_0,V_0,W_0\) above. Write \(f=\operatorname{sf}(3d)>1,\ 3d=f\tau^2\). All eligible imbalances have
\[
 r^2-fs^2=1,\qquad W=rs/(2\tau).
\]
The length-square test becomes
\[
 L^2=r(r+Cs),\qquad C=2P_0/(\tau W_0)=A/B
\]
with \(A,B\) coprime positive. Since \(\gcd(r,s)=1\), any prime outside \(AB\) dividing \(r\) has even valuation in \(B L^2=r(Br+As)\). Thus \(r=\delta x^2\) for a squarefree \(\delta\) dividing \(\operatorname{rad}(AB)\). The possible \(\delta\) lie in a finite list determined by the winding.

There is a useful exact elliptic target, not just a reference to Pell:
\[
 \delta^2 x^4-fs^2=1,\qquad
 X=f\delta^2 x^2,\quad Y=f^2\delta^2 xs,\qquad
 Y^2=X^3-(f\delta)^2X.
\]
These are the [congruent-number curves](https://arxiv.org/abs/2004.03331). This mapping is injective on positive candidates in a fixed \(\delta\) chart, since \(X\) recovers \(x\) and \(Y\) recovers \(s\). So to choose all positive blocks for a prescribed norm and winding, restrict the integral points on this finite list to the stated coordinate shape, then apply the remaining length and positivity tests. **Siegel's theorem gives finiteness for each fixed marked winding and norm class.** This is not an enumeration of all its integral points; it is a rigorous obstruction to extrapolating one marked knot to an unbounded tape at a fixed norm.

For the trefoil on the Gaussian rail, \(f=3\). The two possible ratios \(C\) are \(26/5\) and \(13/6\). In the first \(5\nmid r\) because \(-3\) is nonsquare modulo 5; in the second \(3\nmid r\) by the Pell equation. These leave the same squarefree possibilities \(1,2,13,26\). An odd \(r\) in \(r^2-3s^2=1\) must satisfy \(r^2\equiv1\bmod16\), so \(r\equiv\pm1\bmod8\), eliminating \(\delta=13\). In particular the candidates reduce to congruent numbers \(3,6,78\) before the coordinate and remaining length tests. The actual \(r=26\) solution has \(x=1,s=15,\delta=26\), producing
\[
 (X,Y)=(2028,91260)\in E_{78}(\mathbb Z),
\]
hence the rational right triangle \((45,52/15,677/15)\) of area 78. The replay finds only the \(r=26\) hit for each displayed winding in the first 512 positive Gaussian Pell iterates; it does not use this finite observation to claim uniqueness globally.

The selection procedures are distinct: with \(r\) given, a finite winding divisor search finds all positive blocks; with a marked winding and norm given, a finite family of integral elliptic-point problems gives the admissible candidate shapes. The winding supplies the physical product but the square-width and lattice tests still control absolute placement.

Run [the executable replay](replay.js).
