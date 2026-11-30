# Collatz edges as multiplication-table rows: exact recovery and two-step mixing

**Status:** exact residue and spatial-distribution results. This neither
asserts temporal mixing along a fixed positive integer orbit nor proves
Collatz convergence, a Chan–Pak realization, or a tournament spectrum claim.

## 1. One seeded row and its actual halving weights

Fix an odd modulus q>=3, and fix the sign eps=+1 or -1 for the map
(3x+eps)/2^k, where k is its exact 2-adic valuation for positive odd x.
On residues write L(x)=3x+eps and D(x)=x/2. Then every marked step
is D^k L(x). Thus the possible successors in the multiplication table
are exactly one doubling orbit, that of 3x+eps. This applies to zero
and zero divisors, not only to units. Its length is

    ell(x)=ord_(q/gcd(q,3x+eps))(2),

with order 1 at modulus 1. Indeed a return of a nonzero table entry
means (2^ell-1)(3x+eps)=0 modulo q; cancel its gcd with q first.
For fixed q and x, if kappa is the first positive exponent arriving
at y in that orbit, the exact spatial weight is

    P[x,y]=2^(-kappa)/(1-2^(-ell(x))).

No other y has positive weight. The inherited [mod-9 valve](../collatz_guards_20260921_valves.md)
already gave this geometric law for its six-unit row; the
[modular multiplication wedge](../ramanujan_collatz_eighth_wedge_20261130/README.md)
and the [primitive-root blue gate](../blue_gate_collatz_octant_20261130/README.md)
used the same rows with their halving information marked. Here we
keep the full weighted operator, including its recovery and its loss.

For a prescribed positive word k_1,...,k_r, choose any final odd
2-adic input class and work backwards: one inverse step is
x=(2^k y-eps)/3, determining an odd class two-adically and
raising its precision from 2^j to 2^(j+k). Starting with the
unit class modulo 2 determines exactly one start residue modulo
2^(1+sum k_i); forward use of this residue has exactly the specified
valuations. Intersect that residue with any input class mod q by CRT.
Consequently every finite marked modular walk lifts to infinitely
many positive odd inputs, of relative density 2^(-sum k_i) inside
its odd input progression. This also proves independence of the
halving exponents in the spatial Haar model, by the factorization
of every finite-prefix weight. Compare
[Bernstein–Lagarias's 2-adic conjugacy](https://websites.umich.edu/~lagarias/doc/bernstein.pdf).
There is no assertion that one fixed starting integer samples
those frequencies. Even a repeated modular loop lifts only
as a finite prescribed prefix, not as a positive integer cycle.

For gcd(3,q)=1 the number of support arrows, including loops,
is exactly sum_(d|q) phi(d) ord_d(2), since L is bijective and
there are phi(d) residues of additive order d. At q=7 it is
1+6*3=19, and at q=11 it is 1+10*10=101. The two size-three
unit rows at 7 are the two cosets of <2>, whereas the ten
nonzero labels at 11 are in one orbit. A modular self-loop
has the exact guard x(2^k-3)=eps in Z/q; for a prime p it gives
ord_p(2) possible loop sites except that the exponent with 2^k=3,
if there is one, gives none. The sole positive fixed point of
the plus integer rule is 1 by the same equation over Z.
These are tests of a row, not of whether the row is a tournament.

## 2. The whole table of averages has a two-term inverse

For a permutation g of the residues put U_g f(x)=f(g(x)).
If gcd(3,q)=1, L and D are permutations and the transition
operator is exactly

    P=U_L K,        K=U_D(2I-U_D)^(-1),

by the absolutely convergent geometric series. Hence P is doubly
stochastic and **invertible**, and if h=Pf then

    f(y) = 2 h(L^(-1)(2y)) - h(L^(-1)(y)).

This is a two-entry reconstruction of a residue observable from
the entire vector of row averages. It does not reconstruct the
hidden halving exponent of one step. Replacing the weighted row by
its support erases the unequal coefficients needed for this inverse:
the support matrix has rank exactly the number of doubling orbits,
since its distinct rows are the disjoint orbit indicators. The weighted
matrix instead has full rank q.

On a doubling orbit of length ell the eigenvalues of K are
z/(2-z) for z^ell=1. Because U_L is unitary, the singular values
of P are exactly

    (5-4 cos(2*pi*j/ell))^(-1/2),   0<=j<ell,

over all doubling orbits, with multiplicity. In particular
the smallest singular value is at least 1/3, and the unit
singular space is precisely the doubling-orbit-constant
observables. Its dimension exceeds one because 0 and nonzero
residues are distinct orbits. The absolute determinant is

    product_(doubling orbits O) (2^|O|-1)^(-1).

For instance it is 1/49 at 7 and 1/1023 at 11. This is a
different readout from the earlier
[twisted transfer factorization](../../../01-canon/theorems/THM-4631-level-factorisation-of-the-compressed-twisted-transfer-operator-of-the-px-plus-1-maps-fast-modes-are-the-doubling-cycles-on-the-units-mod-p-i.md):
the underlying doubling cycles agree, but here the operator is the
one for exact odd-to-odd exponents averaged by their spatial weights.

## 3. Two steps break the one-step obstruction

Use the uniform l2 norm, and write Delta(f)=||f||^2-||Kf||^2.
The single-root formulas above give exactly

    ||(K-I)f||^2=2 Delta(f),   ||(U_D-I)f||^2 <= (9/2) Delta(f).

Let g=Pf and let E=L D L^(-1), so E(x)=(x+eps)/2. Conjugating
the norm for U_E-I gives ||(U_D-I)U_L f||. Replacing U_L f by g
costs at most 2||U_L f-g||, so

    ||(U_E-I)f|| <= (3/sqrt(2))sqrt(Delta(g))+2sqrt(2 Delta(f)).

Since E differs from D by the unit translation T by eps/2,
||f-U_T f|| <= ||(U_D-I)f||+||(U_E-I)f||. Squaring the combined
bound by Cauchy–Schwarz yields

    ||f-U_T f||^2 <= 29 (Delta(f)+Delta(g))
                   =29 (||f||^2-||P^2 f||^2).

On mean-zero functions a unit translation has smallest
difference singular value 2 sin(pi/q), by the cyclic Fourier basis.
Therefore for gcd(3,q)=1,

    ||P^2 f||^2 <= (1 - (4/29)sin^2(pi/q)) ||f||^2.

In particular the stationary distribution is uniquely uniform.
One step preserves a large space of norms even though two steps
contract every nonconstant observable. This is a quantitative
description of how the additive intercept couples the chambers
from a multiplicative table. It is a finite Markov statement
about the spatial model, not an integer stopping-time estimate.

## 4. The nonunit at 3 produces a genuinely different mechanism

For q divisible by 3, U_L is now a pullback with rank q/3, while
K is still invertible; hence rank(P)=q/3, and rows indexed by
sources equal mod q/3 coincide. More generally write q=3^a m
with gcd(3,m)=1. If two inputs use the same halving word, their
difference modulo 3^a is multiplied by 3/2^k at each step.
After a steps the ternary coordinate is independent of its initial
value. Its stationary distribution is exactly the law obtained
after a steps from zero. Modulo 3, for sign +, weights at 1 and 2
are respectively 1/3 and 2/3, from the parity of k; sign - interchanges
them. Thus this distribution is not uniform.

On the m-coordinate each step for a fixed word is a permutation.
Start it uniform, independently of the ternary coordinate. It remains
uniform even conditioned on the exponent word, and the product with
the just-described ternary law is stationary. This product is
unique: use the last a exponents, independent of the earlier chain,
to determine the ternary coordinate, while the law of the earlier
m-coordinate tends to uniform by the contraction above (or is trivial
for m=1). Applying the last permutations preserves uniformity and
does not enlarge its error. The exact common-word collapse at 3 is
therefore different from the two-step norm contraction away from 3.

Replay: python3 replay.py. The standard-library check tests 8100
explicit CRT prefixes and exact rational weights, determinant/inverse
identities and the finite ternary stationary laws.
