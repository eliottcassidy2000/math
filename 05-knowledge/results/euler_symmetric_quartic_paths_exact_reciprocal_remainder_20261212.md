# Every irreducible quartic has Q(Q-1)^2 weighted symmetric paths

The [reciprocal trace flags](shannon_irreducible_weighted_path_reciprocal_trace_flags_20261212.md) give a lower bound by intersecting two parts of the flag. In degree four they give an exact count, not a bound: over every even field of size Q, each irreducible quartic has exactly **Q(Q-1)^2** weighted symmetric tridiagonal realizations with nonzero contacts on a fixed ordered path. With arbitrary labeled path support the count is 12Q(Q-1)^2. This follows the cubic path count, and over F2 recovers the two reverse words.

Let f=x^4+A x^3+B x²+C x+D and theta a root. Work projectively with the derivative-normalized trace form Tr(t x y/f'(theta)), t in F_(Q^4)^*. By the exact Hankel count, Q³-Q² projective weights pass the first two leading minors. The only remaining test is that the first minor of t^(-1) be nonzero, by reciprocity. Its failure means the unique representative polynomial for t^(-1) has degree at most two.

## Read the failed reciprocal through its denominator

Take the monic representative g of that inverse line. For constant g the first test of t fails. For linear g the two-by-two Hankel prefix has rank at most one. For quadratic g let r be the inverse of f modulo g, of degree below two. Bezout gives
    t_poly/f = r/g + 1/(fg),
where t_poly represents g(theta)^(-1). The first three Laurent coefficients at infinity are therefore those of r/g. The general moment identity says they are precisely the first three derivative-normalized trace moments. When deg g=2 and gcd(r,g)=1, their two-by-two Hankel matrix is nonsingular: a singular sequence with nonzero first moment would, by the recurrence from g, be geometric throughout and make r/g have denominator degree at most one; when the first moment is zero the second must be nonzero, giving a nonzero Hankel determinant directly.

Hence a quadratic g contributes a failed reciprocal among the good first-two weights iff the first moment, the leading coefficient of r/g, is nonzero. This is exactly when r is not constant, equivalently when f mod g is not constant. Thus the excluded count is Q² minus the number of monic quadratics modulo which f has constant remainder.

## The constant-remainder count is always Q

For g=x²+s x+t, the coefficient of x in the remainder of f is
    s³+A(s²+t)+Bs+C.
If A!=0, each s gives exactly one t, hence Q. If A=0, irreducibility makes C!=0 and the polynomial x^4+Bx²+Cx is additive and separable. The four roots of f form an affine copy of its two-dimensional binary kernel. The Q-Frobenius on those four roots is a 4-cycle. Its induced linear action on differences has order two and is not identity (an affine translation in characteristic two has order at most two). Therefore it fixes exactly one nonzero difference. These nonzero differences solve s³+Bs+C=0, so this equation has exactly one root in F_Q. It gives Q choices of t again.

Subtracting Q²-Q failed reciprocal lines from the first-two count Q³-Q² gives Q(Q-1)^2. The trace-to-path bijection is the ordered-basis construction; for arbitrary labels there are 4!/2 path supports. No independence of the two flag readings is used.
