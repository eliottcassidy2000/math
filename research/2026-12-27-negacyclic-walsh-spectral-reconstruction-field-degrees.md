# Exact information content of the prime circulant Walsh negacyclic spectrum

The [signed scalar theorem](https://github.com/eliottcassidy2000/each-problem/commit/935850314229708bc05e683c2e85e747c4289a5e)
diagonalizes the quadratic Walsh matrix of Hamilton count on prime
circulant tournaments by odd Fourier modes. The next question is which
algebraic spectral reads reconstruct the *marked rational row*, as
opposed to merely giving a real relaxation objective.

Let m=(p-1)/2=2^a u, u odd. Let U be the signed scalar shift on the m
axes, U^m=-I. Let R_m be the rational symmetric matrices commuting
with U, and R_m^0 the zero-diagonal subspace (the quadratic Walsh
matrices). For each divisor d of u let

    q_d=2^(a+1)d,   K_d=Q(zeta_{q_d}+zeta_{q_d}^-1).

The case q_d=2 has K_d=Q. Then the exact marked spectral decomposition is

    R_m  =  product_{d|u} K_d       as rational algebras,

and R_m^0 corresponds precisely to the single rational linear equation

    sum_{d|u} Tr_{Q(zeta_qd)/Q}(lambda_d)=0.

Consequently one exact algebraic read at a fixed primitive root of
each order q_d recovers the whole row, independently of any numerical
spectral separation. A read from only one order is in general
insufficient when there are several factors.

## Proof

Since U has distinct eigenvalues, its commutant over Q is the
polynomial algebra Q[U]=Q[X]/(X^m+1); one can also see this directly
from the signed cyclic rows. Transposition corresponds to X->X^-1.
The factorization

    X^m+1 = product_{d|u} Phi_{2^(a+1)d}(X)

is squarefree. The rational Chinese remainder theorem splits this
algebra into the cyclotomic fields Q(zeta_qd). On each factor
transposition is complex conjugation, so its fixed subalgebra is
exactly K_d. The trace of f(U) is the sum of the values f(zeta)
over all roots, i.e. the indicated sum of full-field traces. Its
diagonal entries are equal by the signed scalar symmetry, thus zero
diagonal iff trace zero.

Every selected eigenvalue lambda_d lies in the real field, so its
exact symbolic value at one chosen primitive root determines all
Galois-conjugate values of that order. Polynomial CRT followed by
symmetrization reconstructs the row. This conclusion keeps both
the *order* and the chosen embedding; an unlabeled real eigenvalue
does not identify its named axis orientation.

## Exact missing-dimension formula

Let a bank S contain the read orders, omitting T. Within R_m^0 the
linear reconstruction kernel has dimension

    0                                    if T is empty,
    sum_{d in T} [K_d:Q] - 1             otherwise.

Indeed the omitted field coordinates are freely variable except
for the one trace equation, which is nontrivial on any omitted
factor (evaluate a rational constant). For q_d>2 the dimension is
phi(q_d)/2, for q_d=2 it is 1. Thus omitting exactly one rational
line (or a rational doublet) costs no read: the trace determines it.
Omitting a real degree>=2 order leaves genuine rational row freedom.
This is a statement about the whole allowed rational quadratic
algebra; the specific Hamilton rows may satisfy additional relations.

Examples:
* p=2l+1 a safe prime with l an odd prime: u=l,a=0. The Legendre
  line is K_1=Q and the primitive order-2l field has degree (l-1)/2.
  A SINGLE primitive non-Legendre exact eigenvalue reconstructs the
  entire zero-diagonal rational row. The omitted Legendre eigenvalue
  is the negative full-field trace, or minus twice the real trace.
  If the non-Legendre eigenvalue is given without its Galois
  embedding, the remaining ambiguity is precisely the possible
  odd-unit Fourier relabelings, not physical scalar shifts.
* p=19, m=9: orders 2,6,18 have real degrees 1,1,3.
  The order-18 eigenvalue alone leaves one rational dimension of
  ambiguity (redistribute trace between the two rational sectors).
  Add either the Legendre line or the order-6 doublet, and the
  entire rational row is known exactly.
* p=17, m=8: there is only order 16, real degree 4.
  R_m^0 has dimension 3; one exact eigenvalue determines the row,
  with its field-trace constrained to zero.
* p=13, m=6: orders 4 and12, real degrees 1,2.
  The order-12 read determines the missing order-4 doublet by the
  trace. Knowing only order4 leaves one rational dimension free.

## Degeneracies within an order

Within a fixed order q_d>2 the real modes occur initially in conjugate
doublets. Let L=Q(lambda_d) subset K_d. The *additional* repetitions
among doublets are exactly the Galois stabilizer of lambda_d: each
distinct value of that order occurs 2[K_d:L] times among complex
modes. This follows from the Galois group of the cyclotomic real
field and orbit-stabilizer. Cross-order accidental equality is
possible only in the intersection of the relevant real fields;
the full algebraic order labels therefore cannot be discarded.

This gives a precise reconstruction analogue of the
[fixed-lag finite frequency bank](https://github.com/eliottcassidy2000/math/commit/c3bc7a21):
the visible field degree controls how many independent read
coordinates remain. The prime circulant adjacency case can have
a single sufficient read because it lives in one irreducible
cyclotomic sector; the signed Walsh interaction at composite m
instead splits into several labeled sectors. Nothing here asserts
spectral maximization of actual Hamilton count or injectivity of
the Hamilton scalar on all isotypes.
