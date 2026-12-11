# Exact secondary shear threshold and a cubic Haar law at the moving onset

**PROVED.** For the bank \(0,D,2D,4D+8\), let \(B_D\) be its exact least distinct-pencil budget in \(D^{-1/2}\) units. For all sufficiently large \(D\) put
\[
r=\frac{16D+50}{24D+92},\quad \beta=\frac{-10+28r}{8}.
\]
Then
\[
 B_D=\frac{\beta}{\sqrt{r+D^{-1}[2r-\beta(1+r)]}}
     =\frac{13}{4\sqrt6}-\frac{85\sqrt{3/2}}{96D}+O(D^{-2}).
\]
Let \(P_D(B)\) denote Haar probability of distinct pencils at budget \(B/\sqrt D\). Write \(b_*=\sqrt{2/3}\). Uniformly for sufficiently small \(\eta>0\), with **no lower bound** on \(\eta\) as a function of \(D\),
\[
 D^3 P_D(B_D+\eta)= \frac{16}{9b_*\zeta(2)}\,\eta^3(1+O(D^{-1}+\eta)).
\]
For the bank \(0,D,2D+1,3D\) the same uniform statement holds with the [exact threshold of that bank](ramanujan_irregular_shear_pencil_frame_switch_and_exact_onset_20261211.md) and coefficient \(64/(27\zeta(2))\). Replacing the exact threshold by its limit is not legitimate for arbitrarily small \(\eta\). This is Haar measure, not an arithmetic error estimate.

## Exact optimum in the second frame

Use the inherited two-frame criterion from the [frame switch note](ramanujan_irregular_shear_pencil_frame_switch_and_exact_onset_20261211.md) and [Kaczynski's independent frame and coarea law](kaczynski_detuned_shear_bank_haar_spline_and_secondary_frame_20261211.md). The arithmetic frame is separated from the optimum by a fixed gap, and secondary horizontal limits are \(a_*=\sqrt{3/2}, b_*=1/a_*\). Let \(a,b\) now denote the actual anchor horizontal coordinates. Then \(x_2=3b-a,\ x_4=2b-a\) and
\[
 p_2=-p_0+3p_1+D(3b-2a),\quad p_4=p_0-4p_1+2p_2+8x_4 .
\]
At the limiting optimum the signs are \((-,+,-,+)\) and all widths are active: this follows by equality in the four-mark bound. All these signs are strict. Setting the four slacks to zero gives
\[
 8B=-10a+28b,\qquad 5B=6b+D(2a-3b).
\]
Inserting their solution in \(ab+(bp_0-ap_1)/D=1\) gives the displayed radical. To prove global optimality for large \(D\), use the compactness in the frame criterion. Every putative better point must limit to the unique active corner, so signs remain strict. For nonnegative slacks \(s_q=B-x_q-\sigma_q p_q\), the solved linear system gives
\[
 8B-\big(s_0+4s_1+2s_2+s_4\big)=-10a+28b .
\]
In variables \(a,z=D(b-\tfrac23 a),p_0,p_1\) this system is nonsingular at \(1/D=0\): the weighted sum determines \(a\) with coefficient \(26/3\), then the first three signed widths recover \(p_0,p_1,z\). At \(1/D=0\) the determinant function is \(\tfrac23a^2\); its derivative in \(B\) is positive and its derivative in each slack negative. Smoothness preserves all signs locally for large \(D\). As a result, neither lowering \(B\) nor adding slack can maintain determinant one. This proves the exact optimum.

## Moving-threshold coarea

Use physical negative ordered basis matrices. In the normalized variables \(a,b,p_0,p_1\) the Euclidean factor is \(D^{-2}\); replacing \(b\) by \(\frac23a+z/D\) contributes \(D^{-1}\). Resolving the determinant gives density \(D^{-3}(2b_*\zeta(2))^{-1}(1+O(D^{-1}+\eta))\) in \(p_0,p_1,z\) near the corner. Here the derivative in \(a\) is \(2b_*+O(D^{-1}+\eta)\), and the ordered basis normalization is as in the cited coarea law. Orientation and single-line uniqueness remove multiplicity.

For fixed \(B=B_D+\eta\), pass to \(s_0,s_1,s_2\) after solving the determinant. The inverse Jacobian tends to \(1/3\), since the third ordinate has coefficient \(3\) in \(z\). At the exact corner the fourth slack vanishes. In the limit its linearization about that corner is \(8\eta-s_0-4s_1-2s_2\). At finite \(D\) the linear coefficients differ by \(O(D^{-1})\); second derivatives in a uniform small neighborhood are bounded. Compactness forces feasible points into this neighborhood when \(D^{-1}+\eta\) is sufficiently small. The three first slacks are nonnegative, and the negative partial derivatives of the fourth then force all slacks to be \(O(\eta)\). Thus the permissible domain is squeezed between weighted simplices with intercept \(8\eta(1+O(D^{-1}+\eta))\). This is a relative bound even for \(\eta\ll D^{-N}\), because the expansion is centered at the actual corner. The simplex volume is \((8\eta)^3/(6\cdot4\cdot2)\); multiplying by the inverse Jacobian and determinant density proves the formula.

For the consecutive incompatible bank, use the same proof with \(b=a+z/D\). The determinant derivative tends to 2, the inverse slack Jacobian to \(1/2\), and the fixed weights are \((1,3,3,1)\). The active signs stay strict and the other frame is excluded. This gives \((8\eta)^3/(216\zeta(2))\) after multiplying by \(D^3\).

## Complete limiting spline on the secondary branch

For fixed \(B<\sqrt2\) put \(h=B-13b_*/8\), \(w=(1,4,2,1)\), and \(A=(a_*,b_*,a_*,b_*/2)\) in order \(0,1,2,4\). For \(B<13b_*/8\) the limit is zero. Otherwise it is
\[
 \lim_{D\to\infty}D^3P_D(B)=\frac{1}{288b_*\zeta(2)}
 \sum_{S\subseteq\{0,1,2,4\}}(-1)^{|S|}
 \left(8h-\sum_{q\in S}2w_q(B-A_q)\right)_+^3.
\]
This is inclusion-exclusion in the same weighted simplex, now imposing the other side of every signed ordinate bound, \(s_q\le 2(B-A_q)\). Only the empty-set term contributes for \(0<h\le b_*/24\). The change of primitive frame therefore does not by itself determine the onset exponent: the three-mark secondary branch is quadratic in the cited work, but the additional incompatible mark restores a genuine four-face cubic corner. The limiting spline alone does not resolve the moving-threshold scale.

## Replay

Run the following in Node: six large-\(D\) checks of the active equalities, exact determinant formula and first correction. The cube coefficient is also evaluated numerically.

```js
const a0=Math.sqrt(3/2), b0=1/a0, B0=13*b0/8;
for(const D of [100,300,1000,3000,10000,30000]){
 const r=(16*D+50)/(24*D+92), beta=(-10+28*r)/8;
 const a=1/Math.sqrt(r+(2*r-beta*(1+r))/D), b=r*a, B=beta*a;
 const x2=3*b-a,x4=2*b-a,p0=a-B,p1=B-b,p2=-p0+3*p1+D*(3*b-2*a),p4=p0-4*p1+2*p2+8*x4;
 const err=Math.max(Math.abs(a+Math.abs(p0)-B),Math.abs(b+Math.abs(p1)-B),Math.abs(x2+Math.abs(p2)-B),Math.abs(x4+Math.abs(p4)-B),Math.abs(a*b+(b*p0-a*p1)/D-1));
 if(err>1e-10 || Math.abs(D*(B-B0)+85*a0/96)*D>20)throw Error([D,err]);
}
console.log({Dchecks:6,coefficient:16/(9*b0*(Math.PI**2/6))});
```
