# The first extension field that breaks a marked Markoff–Hurwitz comparison

This continues [Abdón–Oliveira–Capaverde–Pérez–Privitelli, §5](https://arxiv.org/html/2612.27711v1#S5) and the two earlier session tests: [fixed-field local diagonalization](https://github.com/eliottcassidy2000/math/blob/553ec735d872d8d06c7339087536220bd51d9f95/research/triangular-markoff-exact-local-torus-diagonalization.md) and [integral principal-unit thickness](https://github.com/eliottcassidy2000/math/blob/ea42f9a199ffae8cda0e0a9ba50e8fe57d4cc58a/research/markoff-hurwitz-star-equivalence-integral-lift-thickness.md). The new axis is extension degree at fixed characteristic, not integral precision.

## Exact clock

Use two integer exponent matrices A,B with the same n source variables and m *named* monomial coordinates. Let L_A,L_B be their row lattices in Z^m. At N=p^r−1, taking exponents relative to a common generator identifies each image with (L+NZ^m)/NZ^m. Every nonempty fiber has the same size, namely N^n divided by the image size. Thus a bijection preserving all named values exists exactly when the reduced row lattices coincide. This is a torus assertion, stronger than equal point counts for a single coefficient vector.

For each generating row a of A, write its class in Z^m/L_B in Smith coordinates (cyclic and free). Do the reverse for rows of B. For each nonzero coordinate c in a cyclic factor Z/d, include a gate ell^(v_ell(c)+1) for every prime ell≠p with v_ell(c)<v_ell(d), using any integer representative of c. For each nonzero free coordinate c include ell^(v_ell(c)+1) for every ell≠p. Then:
* The pair fails at r iff r is a multiple of ord_g(p) for at least one gate g.
* The first failure is the least such order. The free-coordinate rule can be made finite for this computation: any one gate gives an upper bound R, and any gate with order at most R divides one of p^j−1 for j≤R. If there are no free nonzero coordinates, the list is finite already.
* There is no failing extension iff L_A⊗Z[1/p]=L_B⊗Z[1/p].

Indeed a row reduces into the other row span iff its class belongs to N times the other quotient. In Z/d this says gcd(d,N)|c, and in Z it says N|c. These are exactly the gate tests. In particular, passing every extension is not a claim of equality of the original integral lattices. If the localized lattices agree, there is even a compatible monomial transport on all perfect fields of characteristic p: the two surjections Z[1/p]^n onto the common free lattice split, their kernels are free of the same rank, and identifications of the splittings give an invertible row change. Negative powers are allowed on the torus, and denominators p^j mean the unique p^j-th root.

## An arbitrarily late failure with the mixed monomial intact

Let the three named monomials be (x^(2d), y^3, x^d y), the shape of a two-variable generalized Markoff–Hurwitz equation. Compare d=ell^(e−1) with d=ell^e. The two unscaled rows (2,0,1),(0,3,1) span a primitive lattice: their two-by-two minors have gcd 1. The images modulo N therefore differ exactly when ell^e divides N. Over F_2 with ell=3 the first failure is 2·3^(e−1), by the elementary identity v_3(2^(2s)−1)=1+v_3(s); odd degrees do not contribute. If instead one scales by p, *every* finite extension in characteristic p hides the change, and the monomial transport is simply Frobenius on that variable. None of this says the affine boundary or nonreduced characteristic-p schemes agree.

## The old Collatz clocks at 144 and 1440

The [earlier signed chord compiler](https://github.com/eliottcassidy2000/math/blob/153649f52479951b6f14822ea4c3daea2b20a1ab/research/heraclitus-pell-chord-exact-phase-descent-denominator.md) takes a first crossing in the real comparison of powers of 2 and 3. Here the same bases yield a different, exactly computable *modular* crossing. At degrees 144 and 1440, v_3(2^r−1)=3 both times: the 81 gate passes unnoticed at both, even though degree 54 detects it. In the opposite rail v_2(3^144−1)=6 and v_2(3^1440−1)=7: the 128 gate is silent at 144 and detected at 1440. Its first degree is 32. The valuation identities for even r are respectively 1+v_3(r) and 2+v_2(r); these prove the comparison without orbit sampling. This is a bridge between first-hit readouts, not evidence of Collatz descent.

Direct replay: for N=1,...,65, ell in {2,3,5}, e=1,...,4, enumerate the two sets of reduced value-exponent triples (2dx,3y,dx+y) over x,y=0,...,N−1, with d=ell^(e−1),ell^e. All 780 comparisons agree with the stated gate, including tests away from finite-field moduli.
