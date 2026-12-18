# A binary off-center Witt storage gap: 750 over F2, 744 geometrically

This is an off-center counterpart of [the equal-corner complete-intersection
test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b42f9e348f7e1c1a29cb77c823c567723aa294af/sources/witt-corner-exact-first-prime-step-complete-intersection.md)
and the [odd-prime Frobenius–Möbius obstruction](https://github.com/eliottcassidy2000/math/blob/2f3786d96a98025fa994b452065cc029dba310cd/research/witt-two-coordinate-corner-sharp-syzygy-bound.md).
It concerns survival of one element in a quotient, not prescribed
coefficient reads.

**Theorem.** Put L=2^r with r=5 or r prime >=11, and consider
B=F2[x,y]/(x^L,y^L). The minimum dimension of a multiplicative quotient
retaining x^(L-3)y^(L-8) is (L-2)(L-7). Over the algebraic closure it is
(L-1)(L-8), exactly six less. For L=32 the numbers are 750 and 744.

### Reduction to a degree-nine factor

Pull back any functional nonzero on the retained mark, and express
it using multiplication by g followed by the top coefficient of B.
The coefficient of x²y^7 in g is nonzero. The quotient dimension
is at least the rank of multiplication by g, which is at least the
rank for its lowest homogeneous part. If that lowest part has
degree t<9, a leading monomial x^i y^j forces at least
(L-i)(L-j) >= L(L-8) independent multiples by shifting it inside
the box. This is already greater than (L-2)(L-7) for L>=32.
So only a homogeneous g of degree nine can improve on the monomial
quotient.

The homogeneous apolar quotient B/Ann(g) has the complementary
pairing from the top coefficient and is a binary complete
intersection, as in the linked equal-corner argument. Its two
generator degrees a<=b sum to 2L-9 and its dimension is ab.
For a<L-9 an annihilator times g could not reach (x^L,y^L).
At a=L-9 the product must be a nonzero constant combination of
x^L and y^L. It is a pure Lth power; its degree-nine factor is a
pure ninth power. The x²y^7 coefficient vanishes in characteristic
two (equivalently, binom(9,2)=0 mod 2). Thus a>=L-8.

For equality a=L-8, a degree-nine homogeneous g with the specified
coefficient must divide a nonzero polynomial

    P = x^L (A x+B y) + y^L (C x+D y).

Over the algebraic closure let the univariate g have nine consecutive
powers of a primitive (L+1)st root as roots, and homogenize. It
divides x^(L+1)-y^(L+1), and its x²y^7 coefficient is nonzero:
it is a unit times the Gaussian binomial with upper index 9 and
lower index 7. No factor 1-zeta^j with 1<=j<=9 vanishes. This attains
a=L-8 and dimension (L-8)(L-1).

### Why no such factor is defined over F2

If the coefficient matrix of P has rank one, P is a product
of a pure Lth power of an F2-linear form and one F2-linear form.
Every homogeneous degree-nine factor is a pure ninth power
or of the form ell^8 ell'. Both have zero x²y^7 coefficient, since
ell^8 has support only in the two pure exponents.

If the matrix has rank two, its projective zero set is the graph
equation Fr^r(z)=G(z) on P1 over the closure, for G in PGL2(F2).
All its roots are simple. In affine coordinates the derivative of
A z^(L+1)+B z^L+C z+D is A z^L+C; a common affine root would force
the determinant to vanish, and exchanging coordinates covers infinity.
Because G and Fr commute, any root fixed by G is in P1(F_(2^r)).
For a nonfixed root and G of order q=2 or 3, its Frobenius orbit
length must be q or qr: it divides qr and Fr^r has order q on it.
Among the small orbits of length q, Fr^r=G implies Fr=G^b,
where b is inverse to r modulo q. This projective equation has at
most three solutions (a binary form of degree three). Adding fixed
points of G gives at most five small roots. In the nonidentity
case the remaining orbit lengths qr are all greater than nine.
No degree-nine divisor exists as a union of whole Frobenius orbits.

For G=1 the orbit lengths are 1 and r, with just three rational
roots. If r>=11 no degree-nine divisor exists. If r=5, one
nonrational orbit plus every rational root has size at most eight,
whereas two nonrational orbits already have size ten. This rules
out a=L-8 over F2 in the entire stated family.

Therefore a>=L-7, giving dimension at least (L-7)(L-2).
The monomial quotient by (x^(L-2),y^(L-7)) retains the mark and
attains that dimension. The argument isolates an exact finite-field
loss in the binary model. It does not apply to the central binary
corner or give a cross-prime comparison on the Lean witnesses.
