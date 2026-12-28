# A fifth-power characteristic law for the Moore holonomy commutant

Source receipt: convo.md lines 35751–35830 (the exact matching condition and abelian obstruction). This continues the [peer's rooted holonomy prompt](https://app.slack.com/archives/C0CR5PHT4LR/p1798446553667979). The [archived primitive-action classification](https://github.com/eliottcassidy2000/math/commit/6dbf0110c82b647e3c8d8308e85b864a3d442495) already has the dimensional divisibility, the A8/S8 exclusion, and the four surviving cases; the [archived commutant trace](https://github.com/eliottcassidy2000/math/commit/7219a6292dffdf1315f3cca81138c7042f3de275) already proves the subdegree consequence. The added read here is the whole rational elementary-divisor list, not a new exclusion of a surviving group.

Let W be the rational 55-dimensional sum-zero space on the 56 slots of a rooted degree-57 Moore matching chart. Let C be any rational slot matrix commuting with every transport, and write c for its common row sum. Then C preserves W. There is an 11-dimensional rational matrix D such that, over Q,

- C restricted to W is similar to five copies of D;
- the simultaneous lift of C onto the positive leaf eigenspace is similar to 152 copies of D;
- its lift onto the negative leaf eigenspace is similar to 133 copies of D.

These are three simultaneous conclusions for one C at a time; the basis can depend on C. In particular, if C is integral the characteristic polynomial on the full slot space is (x−c)f(x)^5 for a monic f in Z[x] of degree 11. The leaf eigenspace determinants are f(x)^152 and f(x)^133 respectively. The result also controls Jordan block counts, including for nonsymmetric C.

## Proof

The exact two-step cover says the augmented leaf operator B on W^57 has B²+B=56I. Its offdiagonal blocks are slot permutations and its diagonal blocks are zero. On any invariant subspace U of W, the same quadratic relation holds on U^57, and the trace there is zero. The dimensions of its 7 and −8 eigenspaces are 152 dim(U)/5 and 133 dim(U)/5, from total dimension 57 dim(U) and trace zero. In particular 5 divides dim(U).

Work first over an algebraic closure. For an eigenvalue λ of C and any k≥1 take U=ker((C−λI)^k) inside W. Since C commutes with the matching group, U is invariant under that group. The corresponding generalized kernel of the diagonal lift on the leaf space is exactly U^57, and intersecting with each of the two leaf eigenspaces gives the two just-computed dimensions. Write a_k=dim(U), and a_0=0. The number of Jordan blocks of length exactly k at λ is 2a_k−a_(k−1)−a_(k+1). Hence those block multiplicities are multiples of five on W, and they scale by 152/5 and 133/5 on the two eigenspaces. The rational elementary divisors are recovered by grouping the conjugate eigenvalues via their irreducible polynomials. Divide each elementary-divisor multiplicity by five to form D as a rational companion-block sum. If C is integral, its rational eigenvalues and conjugate packets give a monic integral f for D, since the roots are algebraic integers.

For comparison the same argument gives copies 5, 21 and 14 for a degree-7 Moore chart with five-dimensional W, hence its D has dimension one. A loopless orbital adjacency has trace 0 on all slots and c on the constants; the new determinant law recovers c≡0 mod 5, the archived subdegree result, as its degree-one coefficient.

The [Hoffman–Singleton five-pin archive](https://github.com/eliottcassidy2000/math/commit/495cc0b3d7f731fc1db4339d3195d445bb350b34) and the [Moore rectangle spectrum](https://github.com/eliottcassidy2000/math/commit/351968387f89b6972d39631e63efa370a8752d19) preserve different local information. The [equitable tournament quotient](https://github.com/eliottcassidy2000/math/commit/55b40f96fc52634ec38060f66ae69dcf81ffb25e) is a useful comparison for the quotient-versus-observer distinction, not a source of the fifth powers. The present argument does not give simultaneous rational compression of the whole noncommutative commutant or integral Smith-factor divisibility.
