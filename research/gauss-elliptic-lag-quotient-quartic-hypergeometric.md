# A quartic period transform makes the lag quotient hypergeometric

[Heraclitus's four universal coefficient series](https://github.com/eliottcassidy2000/math/blob/50da7160e99fa7262a57f155f7d03633cc94b835/research/heraclitus-elliptic-lag-quotient-universal-leading-series.md) can be evaluated without formally inverting the dihedral coordinate. In the affine chart \(z=16/(B+8)\), the generic lag quotient is a terminating \({}_2F_1\).

Write \(p=8m+r\) with \(r\in\{1,3,5,7\}\), and let \(\gamma=3/8,1/8,7/8,5/8\) in those four cases respectively. Then, in \(\mathbb F_p[B]\),
\[
 Q_p(B)=(B+8)^m\sum_{j=0}^m
 \frac{(-m)_j(\gamma)_j}{(j!)^2}
 \left(\frac{16}{B+8}\right)^j .
\]
Here \((x)_j\) is the rising factorial. In particular in the shifted coordinate the \(j+1\) coefficient is obtained from the \(j\) coefficient by a single rational ratio \((j-m)(j+\gamma)/(j+1)^2\), before inserting the powers of 16. This formula defines the polynomial also at \(B=-8\) by clearing the written denominator. Its values at the exceptional unmarked points are
\[
 Q_p(-8)=(-16)^m(\gamma)_m/m!,\qquad
 Q_p(8)=16^m(1-\gamma)_m/m! .
\]
The second is the finite Chu–Vandermonde sum; both are nonzero in the indicated field, as also required by disjointness of the generic and exceptional fibers.

## From the marked period to the affine chart

Put \(X=h^2\), \(F=(1-X)^4+16X^2,\ G=(1-X)^2\), and \(z=16XG/(1+X)^4\). Then \(B+8=(1+X)^4/(XG)\) and
\[
 1-z=\frac{(1-6X+X^2)^2}{(1+X)^4}.
\]
The formal period transformation is
\[
 {}_2F_1(1/2,1/2;1;X)
 =(1+X)^{-1/2}\,{}_2F_1(1/8,3/8;1;z).
\]
It follows directly by the chain rule: the series on the right after substitution satisfies \(X(1-X)y''+(1-2X)y'-y/4=0\), using \(z(1-z)f''+(1-3z/2)f'-3f/64=0\). Both powers use branches with value 1 at 0, and the first equation has a unique formal series with value 1 there. Likewise multiplying the last hypergeometric solution by \((1-z)^{-1/2}\) gives the solution with parameters \(5/8,7/8;1\) by the differential equation.

Use Euclid's factorization \(P_p(X)=E(X)(XG)^m Q_p(B)\), with \(E=(1+X)^e(1-6X+X^2)^f\) and \(r=1+2e+4f\). The order-\(m\) jet of \(P_p(X)\) is the jet of the first formal period mod \(p\). Thus the order-\(m\) jet of
\[
 (B+8)^{-m}Q_p(B)=
 P_p(X)\big/[E(X)(1+X)^{4m}]
\]
is the jet of \((1-z)^{-f/2}{}_2F_1(1/8,3/8;1;z)\). Indeed \(4m=(p-r)/2\) and the powers of \(1+X\) cancel modulo \(p\) at these orders. Since the linear coefficient of \(z(X)\) is 16, jets are equivalent in \(X\) and \(z\), and the expression on the left is already a polynomial of degree at most \(m\) in \(z\). For \(f=0\) keep \(1/8,3/8\); for \(f=1\) use \(5/8,7/8\). The member \(r/8\) of the selected pair equals \(-m\) in the field, and the other is \(\gamma\). This proves the formula. For the endpoint products, the positive integers representing the numerators of the rising factors, before reduction mod \(p\), are all smaller than \(p\) when \(m>0\); \(m=0\) gives 1. This is a local polynomial identity, not a rank statement or a rational-lift test.
