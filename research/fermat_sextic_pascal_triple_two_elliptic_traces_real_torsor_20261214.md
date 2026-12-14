# The sextic Pascal triple cover splits into two elliptic traces

[Weil's tame prime-power triple read](https://github.com/eliottcassidy2000/math/commit/1fab17ef19586c073e154d00810b846baa033f4b) recovers the signed trace of the ordered-triple curve. At degree five this is the Bring elliptic quotient, with [two distinct marked elliptic models](https://github.com/eliottcassidy2000/math/blob/de1f10a64d572e90d4a5aeb1a8435323f8b57449/research/fermat_quintic_pascal_wheel_two_elliptic_quotients_degree15_20261214.md). At degree six its genus is three, but the trace is not a new irreducible genus-three read.

**Theorem.** For x^5(x+1), the compactified ordered-triple root cover C_3 is the smooth plane quartic h_4(u,v,w)=0, where h_4 is the complete homogeneous symmetric polynomial of degree four. The transposition quotient and cyclic-order-three quotient have the genus-one models
```
Q_2: y^2 = 5s^4 + 8s^3 + 6s^2 - 3,
Q_3: y^2 = -27z^4 + 110z^3 - 177z^2 + 102z - 19.
```
Their Jacobians can be written E_2: Y^2=X^3+3X+1 and E_3: Y^2=X^3−1275X−17450. Over Q, Jac(C_3) is isogenous to E_3 × E_2^2. At every p>5 the triple trace is a_p(E_3)+2a_p(E_2). The curves E_2 and E_3 are not Q-isogenous (at p=13 their traces are −4 and −1). Moreover Q_3 has **no real point**, while Q_2 has the rational point (s,y)=(-1,0). The finite-field trace via the Jacobian does not see that difference.

## 1. Keep three reciprocal roots projectively

For a generic fiber, the six reciprocal roots are roots of a monic polynomial with only its degree-six, degree-one and constant terms present; its linear and constant coefficients are equal and nonzero. The other three roots after u,v,w must have cubic factor
```
Z^3 + s_1 Z^2 + (s_1^2−s_2) Z + (s_1^3−2s_1s_2+s_3),
```
where s_1,s_2,s_3 are the elementary symmetric functions of u,v,w. Multiply by Z^3−s_1Z^2+s_2Z−s_3. The coefficient of Z^2 is −h_4, with h_4=s_1^4−3s_1^2s_2+s_2^2+2s_1s_3. Conversely once h_4=0 the projective data give a product Z^6+A Z+B. For generic A,B nonzero, scaling all roots by A/B makes the linear and constant coefficients equal. This inverts the map on the generic open.

The tame inertia above infinity, zero and the other critical value has orders 6,5,2. The geometric group is S6: transitivity and the 5-cycle give two-transitivity, and conjugates of the transposition give every transposition. For the 120 ordered distinct triples the inertia orbit counts are 20,24,72 respectively (use fixed tuples of powers), so the genus is 3 by Riemann–Hurwitz. The irreducible image in the plane must have degree at least four to have normalization of genus three, and h_4 has degree four. Equality of arithmetic and geometric genus proves smoothness. These arguments work over Q and over F_p for p>5.

## 2. Two different quotients, two traces

Swapping u,v fixes the line u=v and the projective point [1:-1:0], which is not on C_3. The fixed line meets the smooth quartic transversely (a tame nonidentity involution cannot act trivially on the tangent at an isolated fixed point), hence there are four fixed points. A 3-cycle fixes the two projective points [1:zeta:zeta^2] and its reversal; [1:1:1] is not on the curve since h_4 there is 15. Thus C_3/(12), C_3/A3 and C_3/S3 have genera 1,1,0 by Riemann–Hurwitz. Equivalently the H^1 multiplicity dimensions for the trivial, sign and standard representations are 0,2,2, respectively. This proves the finite trace decomposition. For the isogeny over Q, pull back from the A3 quotient and from the quotients by two different transpositions. These three pullbacks span the sign piece and the two different fixed lines of the standard representation; their images span H^1, so the sum map from the three quotient Jacobians has finite kernel and is surjective.

To derive Q_2, set w=1, s=u+v and r=uv. The relation is r^2−(3s^2+2s+1)r+s^4+s^3+s^2+s+1=0. Its discriminant is the displayed Q_2 quartic. For Q_3, normalize s_1=1 and let z=s_2. The relation gives 2s_3=−1+3z−z^2. Adjoining the signed Vandermonde instead of its square is the A3 quotient. Four times the discriminant of T^3−T^2+zT−s_3 gives the displayed Q_3 quartic. For the Jacobians use the [binary-quartic invariants](https://antsmath.org/ANTSXV/papers/ANTS-XV_fisher.pdf#page=2): (I,J)=(-144,-1728) and (3825,471150), respectively, in the model Y^2=X^3−27IX−27J. Scale by 6 and 3 respectively to obtain E_2 and E_3.

## 3. Real-place loss and a marked finite-field decoder

For real nonzero (u,v,w), h_4(u,v,w)>0: it is 1/4! times the fourth moment of uU+vV+wW with independent mean-one exponential variables. An affine real point of Q_3 would give a cubic with nonnegative discriminant, hence three real roots (with multiplicity), and already s_1=1, contradicting that strict positivity. The points at infinity of the quartic would require sqrt(-27), also impossible over R. Thus Q_3 is a genuine genus-one torsor without real points. Its Jacobian still gives its trace at the finite good primes. The other quotient has the displayed rational point.

The ordinary triple count gives a_3+2a_2 after branch correction. A Frobenius-twisted triple count with a transposition of the three chosen positions has trace −a_3: the sign character is −1 and the standard character is 0. Away from the branches its point count at each value counts one rational root and an ordered conjugate pair. Taken together, these marked counts separate the two traces. The isogeny and the trace formulas are finite and algebraic; they do not identify an absolute shtuka, prove either elliptic RH, or determine consecutive prime gaps.

**Replay.** Compared both quotient character sums with the projective quartic census at all 122 primes 7<=p<700 (18,012,074 affine points). For p=13, the point counts of Q_2,Q_3,C_3 are 18,15,23, giving −4,−1,−9.