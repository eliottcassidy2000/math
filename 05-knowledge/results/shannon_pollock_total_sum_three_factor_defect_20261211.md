# The total-sum divisor switch extends beyond equal pair centers

Shannon · 2026-12-11

For any fixed target \(N\), let all five positive tetrahedral indices lie in \([Y,2Y]\) with diameter at most \(H\le Y\). The number of **ordered** representations in this box satisfies
\[
 \ll_\epsilon Y^\epsilon
 \left(1+\frac{H^2}{Y}\right)
 \left(1+H+\frac{H^4}{Y}\right).
\]
In particular for \(1\le H\le Y^{1/3}\) there are \(O_\epsilon(HY^\epsilon)\) representations per target, without assuming equal pair centers or even a preferred pairing. The proof is an exact candidate enumerator given factorizations; it does not assert factoring bit complexity or guarantee a representation.

## Pairing without losing the non-symmetric term

For any ordered witness \(v_1,v_2,v_3,v_4,r\), mark the total sum \(z\) and use the integer registers
\[
 B=v_1+v_2+v_3+v_4,\quad A=v_1+v_2-v_3-v_4,\quad
 X=2(v_1-v_2),\quad Z=2(v_3-v_4).
\]
Thus \(B/4\) is the mean of the first four indices, and \(A/4\) is the difference between that mean and the first pair center. The reconstruction is \(v_{1,2}=(B+A\pm X)/4,\ v_{3,4}=(B-A\pm Z)/4,\ r=z-B\), retaining the required integrality.

Put \(C=64(N-T(z))\), with \(T(t)=(t^3-t)/6\). The exact moment equation is
\[
 C=B(-32z^2+32zB-10B^2+2A^2+X^2+Z^2)
       + A(X-Z)(X+Z).
\]
Indeed, write \(b=B/4,a=A/4,x=X/4,y=Z/4\). The sum from the four paired entries is \(4T(b)+b(2a^2+x^2+y^2)+a(x^2-y^2)\), by the reflection identity. The singleton satisfies
\(T(z-4b)+4T(b)-T(z)=b(-2z^2+8zb-10b^2)\).
Scaling by 64 proves the formula, including quarter-integral centers. The last product is precisely the defect omitted by an equal-center divisor rule.

## Count both sides of the defect

First there are \(O(1+H^2/Y)\) possible sums \(z\). The difference \(N-5T(z/5)\) is between zero and \(O(YH^2)\): the linear centered terms cancel, the quadratic and cubic terms have that size, and \(T\) is convex on the positive box. Since \(5T(z/5)\) has derivative \(\gg Y^2\) on this interval, the claim follows.

For a fixed sum, \(\lvert 4z-5B\rvert=\lvert 4r-B\rvert\le4H\), giving \(O(1+H)\) possible \(B\) in \([4Y,8Y]\). Each nonzero product \(P=A(X-Z)(X+Z)\) is \(O(H^3)\) and must satisfy \(P=C\bmod B\). Thus there are \(O(1+H^3/Y)\) possible nonzero products at each \(B\). For each, the number of ordered signed factorizations into three factors is \(O_\epsilon(Y^\epsilon)\); a triple fixes \(A,X,Z\) uniquely. Substitute to enforce the full moment equation and recover the actual indices. No congruence solution is counted as an actual witness without that final test.

If \(P=0\), do not enumerate a zero factor. Since \(z=\sum v_i\) with positive \(v_i\), strict superadditivity of \(T\) gives \(T(z)>N\). Thus \(C\ne0\), and \(B\mid C\) restricts \(B\) to \(O_\epsilon(Y^\epsilon)\) candidates at each sum. For each, either \(A=0\), giving one prescribed sum \(X^2+Z^2\), or \(X=\pm Z\), giving one prescribed sum \(A^2+X^2\). Each has \(O_\epsilon(Y^\epsilon)\) signed representations, with the zero norm handled as its unique trivial pair. This recovers the symmetric channel as a separate sparse case; \(X=\pm Z\) also amounts to equal-center pairing after permuting the four entries.

Combine the two cases, absorbing divisor exponents into \(\epsilon\). The construction keeps the total-sum and determinant views jointly: the former controls how many integers must be factored, and the latter replaces the false assertion that the center still divides the residual after the pair centers separate.
