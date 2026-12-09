# Factor-specific Fermat probe costs: an exact product threshold

This sharpens the general [unbounded](slack_seminar_fermat_probe_unbounded_premium_20261209.md) and [effective](slack_seminar_fermat_probe_effective_premium_20261209.md) lower bounds in the highly unbalanced sign-partition regime. Compare the [Gaussian minimax/product distinction](slack_seminar_fermat_orientation_probe_tradeoff_20261209.md).

Let \(F=M^2+1=QR\) be odd, \(1<Q\le R\), and \(\gcd(Q,R)=1\). Use the quarter-turn slope A with \(A=M\bmod Q\) and \(A=-M\bmod R\). For nonzero \(x,y\) satisfying \(y=Ax\bmod F\), let \(P_A=\min |xy|\).

**Exact factor-extraction regime.**
\[
 \min\!\left(MQ^2,\frac{R}{1+\sqrt2}\right)\le P_A\le MQ^2 .
\]
In particular if \(R>(1+\sqrt2)MQ^2\), then \(P_A=MQ^2\), and every minimum probe lies on one of the two canonical real lines \(y=\pm Mx\). A sufficient condition is \(3Q^3<M\). Thus in this range the optimal product on the marked slope recovers the small sign-partition factor by \(Q=\sqrt{P_A/M}\). This is a statement about the cost on the specified slope, not an efficient algorithm for factoring an unmarked Fermat number.

**Proof.** A quarter-turn \((x,y)\mapsto(-y,x)\) preserves the slope since \(A^2=-1\bmod F\), so take \(|y|\ge|x|\). The positive integer \(x^2+y^2\) is a multiple of F, hence \(|y|\ge M/\sqrt2\).

If \(y=Mx\), the second sign condition forces \(R\mid x\), because \(2M\) is invertible mod R. If \(y=-Mx\), it forces \(Q\mid x\) instead. The best product on the two lines is therefore \(MQ^2\), attained at \((Q,-MQ)\). If the pair lies on neither line, \(R\mid y+Mx\) and this is a nonzero integer, so
\[
 R\le |y+Mx|\le |y|+M|x|\le (1+\sqrt2)|xy|.
\]
The exact regime and strict statement about minimizers follow. The sufficient condition follows from \(R=(M^2+1)/Q\).

## An exact Fermat-9 instance

Take \(M=2^{256}\), \(Q=2424833\), and \(R=(2^{512}+1)/Q\). The conditions, including coprimality and the sufficient disparity bound, are exact integer checks:

~~~python
from math import gcd
M, Q = 2**256, 2424833
R, remainder = divmod(M*M+1, Q)
assert remainder == 0 and gcd(Q,R) == 1
assert 3*Q**3 < M
assert Q*Q == 5879815077889
~~~

The alternate marked slope therefore has **minimum product exactly \(5879815077889\,M\)** while its Gaussian minimax cap is strictly below M. There is no contradiction: the product optimizer is a scalar multiple of the canonical Pythagorean direction, allowed to sit in the alternate congruence lattice only because its visible smaller coordinate pays the sign-block factor. This is an explicit case where the same alternate chart both improves the maximum and imposes a massive, exactly computable product premium.
