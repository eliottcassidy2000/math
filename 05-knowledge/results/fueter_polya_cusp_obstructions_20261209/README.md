# Two cusp tests for the Fueter–Pólya statements

The [public statement archive](https://www.math.uwaterloo.ca/~mrubinst/alpoge_41_statements/#fueterpolya)
describes Alpöge's two conclusions, \(\mathbb Q^2\not\stackrel P\cong\mathbb Q\)
and no \(\mathbb Z^2\)-range exactly \(\mathbb N\), plus other claims.
The released Lean files contain statements, not the proofs; the arguments
below are unconditional partial results, not a reconstruction of his full
proof. The historical quadrant packing question concerns bijections
\(\mathbb N^2\to\mathbb N\), which is a different domain and condition.
The nearest archive comparisons are [marked modular cusps](../mazur_overlap_modular_surface_ledger_20261209/README.md)
and [gluing integral frames](../absolute_shtuka_hurwitz_42_frame_20261209/README.md).

## 1. Rational exhaustion needs a branch at infinity

Let \(P\) have total degree \(d>1\) and top homogeneous form \(F_d\).
At any prime p of good coefficient reduction at which \(F_d\) has no
projective zero, its rational image omits every number of negative
p-adic valuation not divisible by d. Indeed write
\((x,y)=p^m(u,v)\), \(m=\min(v_p(x),v_p(y))\), with at least one unit
among u,v. If m<0 the leading term has valuation dm, whereas all
lower terms have strictly larger valuation. If m>=0 the value is
integral. The projective directions at infinity are the zeros of
the top homogeneous form; absence of a direction blocks all
valuation phases except the one given by scaling.

In particular an irreducible top form of degree >1 is impossible
for a polynomial surjection onto Q. Its Galois group acts transitively
on its projective roots and has a derangement, since average fixed-point
count is 1 but identity fixes more than 1. By
[Chebotarev and the Frobenius factorization rule](https://websites.math.leidenuniv.nl/algebra/chebotarev.pdf)
there are good primes of this type. More generally each element of the
Galois group must fix at least one top-form branch. That weaker condition
does not force a single rational branch: the product
\((x^2-2y^2)(x^2-3y^2)(x^2-6y^2)\) has a direction at every good
prime because one of 2,3,6 is a square there, even though none of its
branches is rational. This is the same local-vs-shared-mark distinction
as at the modular cusps, not a proof of surjectivity for the product.

**An exact control on the other claim in the statement packet:**
\(x^d+3y^d\) omits 9 for every \(d\ge3\).
At 3 the two terms have valuations in the disjoint classes 0 and 1
mod d; they cannot cancel at the lowest valuation.
Thus even if the asserted injection holds at sufficiently large odd d,
that same example cannot be the forbidden bijection. For odd d prime
to 3 this is the whole 3-adic image test: the dth power map is an
automorphism of the unit group (sign and Hensel lifting), and a term
with any of the allowed valuations can be realized by setting the
other variable to zero.

## 2. Many rational points can return from a marked fiber

Assume geometrically integral generic fiber over \(\mathbb Q(t)\).
If its genus is zero, any rational point in a smooth affine fiber
gives infinitely many projective rational points and only finitely
many lie on its boundary. Such fibers with a rational affine point
exist because the rational points of the plane are Zariski dense.

If its genus is one, there is a cusp-independent return. Choose a
rational divisor D of degree e>0 on the smooth projective generic
curve, e.g. a hyperplane section transported to its smooth model.
For a varying point \(R\), take the degree-one class \((e+1)R-D\).
Over a field containing R it has a unique effective divisor,
a rational point by Riemann–Roch. Over the algebraic closure the
resulting morphism differs from multiplication by \(e+1\) only by
translation, so it is nonconstant and not the identity. It supplies
a rational self-map of the plane over the P-coordinate, defined on a
dense open where neither point is a boundary point and they are
distinct. This gives rational collisions after specialization, even
when no cusp itself is rational. The same dense-open proof works
for a geometrically hyperelliptic generic fiber of genus at least
two by its unique, hence rational, hyperelliptic involution.

In the other direction a rational generic section cannot exist in a
bijection: its image would have to exhaust the rational points of an
open subset of the plane, impossible for a curve. Compare
[Bresciani's conditional proof](https://arxiv.org/abs/2101.01090),
which derives such a section in the hyperbolic setting under weak
Bombieri–Lang using his higher-dimensional Hilbert irreducibility
theorem. The local tests here do not replace that global step.

## 3. A full integral result when one coordinate enters quadratically

**Theorem.** A rational polynomial of degree at most two in y,
bounded below on \(\mathbb Z^2\), cannot have range \(\mathbb N\).
If \(P=a(x)y^2+b(x)y+c(x)\) with a nonconstant a, then the number
of distinct values of absolute value at most N is
\(O_P(\sqrt N\log(2N))\), even if infinitely many input points
can map to a single output.

For any fixed integral x, \(a(x)\ge0\), and if \(a(x)=0\) then
\(b(x)=0\). If a is nonconstant, its degree is even and at least 2,
it has positive leading coefficient, and its integral zeros cause
only finitely many values. For other rows, write the exact center
\(-b/(2a)=u(x)+v(x)\) by polynomial division with \(u\in\mathbb Q[x]\)
and \(v(x)=O(1/x)\). On residue classes modulo a common denominator,
u has a fixed fractional part. Thus on either end of each class the
nearest integer \(y_0(x)\) is u(x) minus a fixed rational constant:
at a half-integer tie the sign of the rational tail is eventually
fixed (or identically zero). That formula is integer-valued on
the **entire** progression, not just the chosen end.

For \(j=y-y_0(x)\) and \(|j|\ge2\), rounding gives
\(P(x,y)-P(x,y_0(x))\ge a(x)j^2/2\).
With a global lower bound, a sublevel set to N therefore has at most
\(O(\sqrt{N/a(x)})\) such entries on row x and none when \(a(x)\)
is too large. Summing the reciprocal square root over admissible
rows is logarithmic when \(\deg a=2\), bounded for larger degree.
For \(j=0,\pm1\), each of the finitely many marked progressions
gives a polynomial bounded below on the **whole** progression;
it is constant or has even degree at least 2, with \(O(\sqrt N)\)
distinct values. The finitely many omitted rows each have the same
bound or are constant. This proves the count without assuming that
the naive lattice-point count is finite. For example \(x^2y^2\)
has infinitely many preimages of zero and is covered.

If a is a positive constant, complete the square and write
\(P=a(y+b/(2a))^2+R(x)\) with R a rational polynomial. R is
bounded below on the integers by rounding y to within 1/2.
If R is constant, on finitely many congruence classes complete
the square and count \(O(\sqrt N)\) values. If \(\deg R\ge4\),
the sublevel set has \(O(N^{1/2+1/\deg R})\) points.
If R is positive quadratic, clearing denominators and completing
a second square represents a fixed affine transform \(Kn+C\)
of every attained integer n as \(A X^2+B Y^2\) with A,B positive
integers. At any sufficiently good prime with \((-AB/p)=-1\)
the valuation of this form is even (scale by the common valuation
of X and Y). A residue class of n modulo \(p^2\) instead makes
\(Kn+C\) have valuation one. Such primes exist since \(-AB<0\)
is not a rational square. This rules out exhaustion. If a is zero
identically, boundedness on each row forces b=0 identically,
leaving a bounded-below univariate polynomial.

The two sides now have an explicit shared principle: an escaping
input only matters if a **marked branch** admits the needed valuation
or integer rounding phase. For degree four or higher in both
coordinates, cancellation near real branches can involve several
Puiseux scales and genuinely nonpolynomial centers. The proof above
does not bound those cusps, and no full resolution is claimed here.
