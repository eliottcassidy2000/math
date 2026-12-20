# Two conic signs read the tournament lag trace modulo 32

Extend [Erdős's mod-16 lag classification](https://github.com/eliottcassidy2000/math/blob/fc63c9d26b381dc45e9252de7a2f707b6c1e7ed2/research/erdos-elliptic-tournament-lag-mod-sixteen-trace-census.md). For odd \(q\equiv3\pmod4\), characteristic at least 5, use \(s=1/h\) on smooth lags and \(u\) the square of the two choices \(\pm s\) in the sense that \(\chi(u)=1,\ u\in\{s,-s\}\). The translated curve is \(E:y^2=z(z+1)(z+u^2)\). If \(\chi(1+u)=-1\) it cannot have order divisible by 32. Otherwise choose \(v,w\) with \(v^2=u,\ w^2=1+u\), and choose the sign of \(v\) so that \(\chi(2v)=1\). Then
\[
 "32\mid\#E(\mathbb F_q)"\quad\Longleftrightarrow\quad
 \chi\big(w(w+v)(1+v)\big)=1.
\]
The sign of \(w\) is immaterial. Together with the mod-16 test this classifies rational two-primary orders below 32 and decides divisibility by 32; it does not claim the whole trace modulo 32 when the order is only \(8\bmod16\).

Indeed the two-primary group has one cyclic factor of order 2 and the other of order at least 4. Thus \(32\mid\#E\) exactly when a rational point of order 8 can be halved. A divisible point of order 4 must have \(z=u\), not \(-u\). The split-cubic halving formula for its next tier uses root differences \(v^2,w^2,(vw)^2\), with signs chosen on all three roots (either sign of the order-four point is allowed). Equivalently the candidate order-eight abscissae are
\[
 z_8=u+vw(1+v+w),\qquad (v,w)\in\{\pm\sqrt u\}\times\{\pm\sqrt{1+u}\}.
\]
Here products of two of the signed roots can be represented by \(vw,v^2w,vw^2\) across the four distinct pair-product sign patterns; flipping all roots adds no abscissa. This is the usual formula \(z(P)+r_1r_2+r_1r_3+r_2r_3\), with \(r_i^2=z(P)-e_i\). Now
\[
 z_8=v(w+v)(1+w),\qquad
 z_8+1=w(w+v)(1+v).
\]
Since \(t=w+v\ne0,\ w-v=t^{-1}\), the first expression is \(v(t+1)^2/2\). The third difference has the same character as the product of the first two since their product with it is the nonzero square \(y_8^2\). So the first difference picks exactly one sign of \(v\); for the second, \(w\mapsto-w\) turns \(w(w+v)=wt\) into \(w/t\), leaving its character unchanged. This proves the test.

## Exact global census from two curves and a finite endpoint correction

Let \(P=t(t^2-1)\), \(Q=t(t^2+1)(t^2+2t-1)\), and exclude the set \(Z\) of roots of \(t(t^2-1)(t^4-6t^2+1)\), corresponding to \(t=0\) or \(v=0,\pm1\). The substitutions \(v=(t-t^{-1})/2,\ w=(t+t^{-1})/2\) make the two signs exactly \(\chi(P),\chi(Q)\). Off \(Z\) neither sign vanishes; here \(t^2+1\ne0\), and \(t^2+2t-1=0\) would give \(v=-1\). Each qualifying \(u\) gives exactly two \(t\)'s (one \(v\) sign, two \(w\) signs), and exactly two lags. Therefore the number \(N_{32}\) of qualifying lags is
\[
 4N_{32}=q-|Z|+\sum_{t\notin Z}\left(\chi(P)+\chi(Q)+\chi(PQ)\right).
\]
The \(P\) sum is zero by reflection. For the last term use \(C=(t^4-1)(t^2+2t-1)\) since \(PQ=t^2 C\). Both \(Q,C\) are squarefree in the stated characteristic. Writing \(a_Q,a_C\) for the traces of their two genus-two curves, including respectively one and two rational points at infinity, this is
\[
 4N_{32}=q-|Z|-1-a_Q-a_C-\sum_{t\in Z}\big(\chi(Q(t))+\chi(C(t))\big).
\]
The endpoint correction stays finite (at most seven inputs); it must not be absorbed into a bulk trace. Direct point counts agreed with the two-sign test on 1,744 smooth lags in prime fields \(7\le p<180\), \(p\equiv3\bmod4\).

When \(q\equiv7\bmod8\), the trace-zero lags counted in [Hadamard's class-number formula](https://github.com/eliottcassidy2000/math/blob/b57acaac197745715aedc03bda0a8b661a3742cf/research/hadamard-elliptic-tournament-zero-lags-class-number-and-descent.md) must pass this strengthened sign test if \(q\equiv31\bmod32\); when \(q\equiv15\bmod32\) they must fail it while still passing the mod-16 test. These are local point-count identities, not a rank test.
