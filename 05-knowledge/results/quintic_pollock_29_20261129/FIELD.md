# The five circuit bits select an elliptic curve or its twist

**PROVED.** Let the core of a six-vertex tournament be the regular pentagon, with arcs from \(i\) to \(i+1,i+2\) in \(\mathbf Z/5\). Give the sixth vertex the outgoing-neighbor mask \(c=(c_0,\ldots,c_4)\) on that pentagon. The number of its Hamiltonian paths determines whether a corresponding field element is the abscissa of a point on the reduction of \(X_1(11)\) or on its twist. There are two useful identifications of the bits with field elements. Their difference matters.

In the [inherited square-sum projection](../square_sum_fano_moore_trades_20261129/README.md), root \(k=2,\ldots,6\) labels the inverse pair \(\pm(k-1)\bmod11\), and parity of root 7 is determined by the odd-root cut. Order the five coordinates by repeated doubling of these inverse pairs. Their square-root labels are **2,3,5,4,6** in this cyclic order. All 32 masks occur on individual simple circuits at order 29.

## The reduction realizes the entire group of 25

The modular elliptic curve \(E=X_1(11):y^2+y=x^3-x^2\) has rational group \(C_5\), growing to \(C_{25}\) over \(K=\mathbf Q(\zeta_{11})^+\). The prime 2 is inert in the real quintic: it has order five modulo 11 up to sign. The residue field is \(k=\mathbf F_{32}\). The model has discriminant \(-11\), so reduction at 2 injects the odd torsion. [Najman, prime-degree fields](https://arxiv.org/abs/1109.6278) · [Prior torsion calculation and field identification](../elliptic_point_tournaments_4_10_11_20261129/README.md)

Over \(\mathbf F_2\) the four affine points and infinity give Frobenius trace \(-2\). The roots of its characteristic polynomial are \(-1\pm i\). Their fifth powers sum to 8. Consequently \(\#E(k)=32+1-8=25\), and reduction identifies the 25 torsion points over \(K\) with **every** point of \(E(k)\). On this cyclic group the arithmetic Frobenius is multiplication by 6. It restricts to the identity on the rational five, so its multiplier is \(1+5s\); substitution in \(r^2+2r+2=0\bmod25\) gives \(s=1\bmod5\). The quadratic twist \(E':y^2+y=x^3+x^2+1\) over \(k\) has 41 points, hence cyclic group of prime order. It has only infinity over \(\mathbf F_2\). [Finite-field Frobenius and point counts, Milne, Chapter 9](https://www.jmilne.org/math/Books/EC2.pdf)

For every odd \(m\ge1\) these point counts satisfy a stronger identity. If \(a_m=(-1+i)^m+(-1-i)^m\), then \(a_m^2=2^{m+1}\), and the two orders are \(2^m+1\mp a_m\). Their product is \(4^m+1\). Only the first group has 5-torsion: it contains the original five, and the orders differ by a power of two. Since \(v_5(4^m+1)=1+v_5(m)\) by lifting the exponent, its entire 5-primary subgroup has order \(5^{1+v_5(m)}\). This subgroup is cyclic, because two independent 5-torsion points would supply a primitive fifth root of unity by the Weil pairing, whereas \(5\nmid2^m-1\) for odd \(m\). The increase from 5 to 25 is the first step of this precise finite-field law.

## The quadratic form and the six-site count

Write \(\operatorname{tr}:k\to\mathbf F_2\) for absolute trace. The map \(y\mapsto y^2+y\) has kernel \(\{0,1\}\) and image exactly the trace-zero hyperplane. For each \(x\) exactly one of the two curves has points above it, and then it has exactly two. The selector is
\[
 Q(x)=\operatorname{tr}(x^3+x).
\]
Thus the 32 field elements split into **12** abscissas on \(E\) and **20** on \(E'\). Moreover \(Q(x+1)=Q(x)\). On either curve the explicit automorphism \((x,y)\mapsto(x+1,y+x)\) squares to elliptic negation \((x,y+1)\). Thus complementary abscissas with their two lifts form actual quartets of points. The rational quartet on \(E\) and five further Frobenius-conjugate quartets account for all of its affine points.

Set \(\theta=\zeta_{11}+\zeta_{11}^{-1}\) reduced modulo 2, with \(\theta_i=\theta^{2^i}\), and set \(z=\sum c_i\theta_i\). These conjugates form a normal basis, and \(\sum\theta_i=1\). Their trace pairing is the identity: the product of two distinct periods has zero trace by the two-period product formula, and the square of a period has trace one. In particular
\[
 Q(z)=\sum_i c_i+\sum_i c_i c_{i+1}\pmod2.
\]
This is the parity of the number of runs of ones in a nonconstant cyclic mask. For the all-ones mask the polynomial gives zero. It is also the obstruction at two to integrality of the **field trace of a tetrahedral value** on an integral lift, as proved in [the quintic trace calculation](QUINTIC.md). The integral lift need not be an ordinary nonnegative index.

To read off \(Q\) from the tournament, let \(b_j(c)\) be the number of pentagon pairs at cyclic distance \(j\) with exactly one selected endpoint. Then
\[
 H(c)=15+5b_1(c)+4b_2(c).
\]
Indeed each permutation contributes a monomial of degree at most two in the contact bits, since the sixth vertex occurs once in the path. Rotation reduces the coefficients to a constant, a common linear term, and two quadratic terms by pair distance. Counting the four masks with support \(\varnothing,\{0\},\{0,1\},\{0,2\}\) gives respectively 15,33,41,43 and uniquely determines the formula. The two boundary counts also show it is invariant under complement. [Exact replay of all 32 masks](field.py)

| Support up to complement | Number of masks | Six-site paths | Curve with abscissa \(z\) | Curve with abscissa \(L(z)\) |
|---|---:|---:|---|---|
| Empty | 2 | 15 | \(E\), rational abscissa | \(E\), rational abscissa |
| One site | 10 | 33 | \(E'\) | \(E\), abscissa of order-25 points |
| Two neighbors | 10 | 41 | \(E'\) | \(E'\) |
| Two nonneighbors | 10 | 43 | \(E\), abscissa of order-25 points | \(E'\) |

The second coordinate choice is the explicit linear map
\[
 L(z)=\operatorname{tr}(z)+z+z^4 .
\]
It commutes with Frobenius and preserves complement. It is invertible: \(L(z)=0\) forces \(\operatorname{tr}(z)=0\) on taking traces, then \(z=z^4\) gives \(z\in\mathbf F_2\), and the odd extension degree forces \(z=0\). The image of a unit bit in normal coordinates is the complement of the two nonneighbors \(i,i+2\), hence has \(Q=0\). Together with the two constants and all complements these give all 12 zeros. This proves the second reading of the table. In this coordinate the 12 possible lower masks of the [ordinary odd-gap Pollock cube](POLLOCK.md) become **exactly** the admissible abscissas over the quintic residue field. The map concerns the actual parity of marked indices; it does not prescribe their sizes.

On the quotient of \(k\) by \(\{0,1\}\), the polar form of \(Q\) is nonsingular. Indeed its radical before quotient is given by \(t^{16}+t^2=0\), hence \(t=0,1\). There are five nonzero singular directions in the quotient of dimension four. In the \(L\)-basis these are the five singleton masks modulo complement; they sum to zero, and any four are independent. Every other nonzero direction is the sum of a unique pair of them. This recovers the five points and ten pairs on which the [Petersen transitions](POLLOCK.md) operate. An orientation rule, a reduced abscissa, an elliptic point, and a six-site isomorphism class have different fibers; retaining the chosen difference ordering and the two possible ordinates makes those distinctions explicit.

## Where the 3–4–5 triangle enters

For the choice \(\pi=-1+i\), the fifth power is \(4-4i\). The two point counts are the Gaussian norms
\[
 \#E(\mathbf F_{32})=N(1-\pi^5)=N(-3+4i)=25,\qquad
 \#E'(\mathbf F_{32})=N(1+\pi^5)=N(5-4i)=41.
\]
The legs 3 and 4 thus occur in the Frobenius calculation itself. In fact \(-3+4i=(1+2i)^2\), a square of a Gaussian prime of norm five. Multiplying the two elements gives \(1+32i\), so \(25\cdot41=32^2+1=105^2-100^2\). This recovers the earlier 1024 identity after subtracting one. The first equality has the odd-degree generalization above; the second uses the particular factorization \((105-100)(105+100)=5\cdot205\).

The six-edge circuits make the distinction between rational and newly acquired points visible at a later threshold. In the untransformed period marking the ten abscissas of order-25 points constitute exactly the nonconstant integral-trace class (the eleven-vertex circulant of height 93,467). The first individual square-sum hexagon representing any of these abscissas occurs at 52, with consecutive vertices 1,3,13,12,52,48. All ten are represented by 181. In the inherited root-bit order their exact first (size, mask) pairs are (52,13), (61,9), (61,24), (66,22), (73,18), (78,5), (81,26), (85,6), (134,25), (181,7). General simple circuits already represent them all at 29. [Global hexagon census](CIRCUITS.md)
