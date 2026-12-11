# Trace-zero twist: the unit line does not replace the dyadic polarization

The following complements the unit-line Kummer deck test. If the linear
conjugator has already been fixed, comparing its action on the unit line
can remove a projective sign. Here the equivalence relation is instead
an abstract isomorphism of marked polarized realizations. Under that
relation the sign can be absorbed by a different conjugator.

## Odd-place alias

Let a trace-zero elliptic Frobenius over a field of odd prime cardinality
\(P\) act on \(T_\ell E\), for \(\ell\nmid 2P\). Its matrix \(F\) has
characteristic polynomial \(X^2+P\). The quadratic algebra
\(S=\mathbb Z_\ell[F]\) is étale. The Tate lattice is a free rank-one
\(S\)-module: in the unramified quadratic case this follows from the
DVR structure, and in the split case its two idempotent eigensummands
are free of rank one. Identify the lattice with \(S\).
The nontrivial involution \(\sigma\) conjugates \(F\) to \(-F\), and
has determinant \(-1\). Multiplication by a unit \(u\) has determinant
\(N(u)\). There is a unit of norm \(-1\), trivially in the split case
and by surjectivity of the unit norm in the unramified case. Thus
\(u\sigma\) is an *integral determinant-one* sign-reversing conjugator.
In rank two this preserves the alternating pairing. After identifying
the twists over the quadratic extension by an elliptic isomorphism,
their Frobenius actions are \(F\) and \(-F\) with the same pairing.
Even if each is extended by a separate trivial marked unit line, the
conjugator extends by the identity on that line.

## Dyadic recovery in the same example

Over \(\mathbb F_{13}\), \(E:y^2=x^3+x+4\) and its twist by 2,
\(E':y^2=x^3+4x+6\), are nonisomorphic and both have trace zero.
Indeed \(2\) is a nonsquare; \(j=5\notin\{0,1728\bmod13=12\}\);
the character sum for \(E\) has six positive terms, six negative terms,
and one zero. Their marked polarized integral realizations are
isomorphic separately at every odd \(\ell\ne13\) by the preceding proof.

At \(\ell=2\) a determinant-one conjugator does not exist even
rationally on the two-dimensional polarized piece. Every sign-reversing
conjugator on \(K=\mathbb Q_2[X]/(X^2+13)\) is \(u\sigma\), since its
product with \(\sigma\) commutes with \(F\). The equation \(N(u)=-1\)
would say \(x^2+13y^2=-1\) in \(\mathbb Q_2\). If a denominator is
needed, clearing the least power of 2 gives a left side with at least
one odd variable, hence 1 or 2 modulo 4, and a right side divisible
by 4. If no denominator is needed, the left side is 0, 1 or 2 modulo
4 while the right side is 3. The same proof works whenever \(P\equiv
1\pmod4\). In the explicit example a trivial marked unit extension
cannot evade this obstruction by mixing the unit line with the elliptic
piece: the rational 1-eigenspace and the primary subspace for \(X^2+13\)
are separate.

The two diagnostics are therefore complementary, not redundant:
the clock-and-unit test fixes a comparison **in an aligned frame**;
the norm test decides whether any polarized comparison can change the
frame. The obstruction in this example is already in the dyadic
polarization, not in the unpolarized characteristic polynomial. This
only concerns the indicated finite-field realizations away from the
characteristic; it neither constructs absolute shtuka descent nor
asserts indistinguishability at the characteristic.

## The missing dyadic bit disappears over either of two quadratic coefficient frames

The witness at 13 has exactly one nonzero rational 2-torsion point:
the character-sum table has exactly one zero (at \(x=10\)).
Thus \(F\) on \(E[2]\) is nonidentity with an invariant line and
characteristic polynomial \((X+1)^2\). It is cyclic over
\(\mathbb F_2\): lift a vector on which \(F-1\) is nonzero, then
that vector and its \(F\)-image form a basis over \(\mathbb Z_2\).
Consequently the integral \(\mathbb Z_2[F]\)-module is the order
\(\mathbb Z_2[X]/(X^2+13)\) itself. In any coefficient frame in
which integral \(x,y\) solve \(x^2+13y^2=-1\), \(x+yF\) is a unit
of this order, and multiplying the integral involution by that
unit gives the polarized conjugator.

This happens in the ramified coefficient extension
\(\mathbb Z_2[\sqrt2]\): take \(x=\sqrt2\) and
\(y^2=-3/13\equiv1\bmod8\), so \(y\in\mathbb Z_2^\times\).
It happens in the unramified quadratic coefficient extension as
well: there one has both a primitive cube root \(\omega\) and
\(\sqrt{13}\) (the polynomial of \((1+\sqrt{13})/2\) is irreducible
mod 2 with distinct roots). Set \(x=\omega\) and
\(y=\omega^2/\sqrt{13}\); then \(x^2+13y^2=-1\).
No field change on the elliptic curve is being made here:
these are coefficient extensions of its marked Tate comparison.
Both integral repairs reinforce that the original bit is an
obstruction of the **specified** integral frame.
