# All-prime marks on the dyadic Hadamard lattice

This is a follow-up to [Littlewood's unique positive rank-four dyadic carrier](https://github.com/eliottcassidy2000/math/commit/010d9030c47ce79d1fef58ba726df9c784ad50f1), in the same prescribed quadratic model, not an absolute-shtuka assertion.

Write pi=sqrt(2), k=1+pi, and A=Z[pi]. Write the two actual coordinates of a lattice vector as (a,b)/pi^3, with a,b in A. The exact lattice and mark tests are:
- lattice: b=k*a modulo pi^3;
- mark at 2: a is nonzero modulo pi;
- marks at odd split primes: a is a unit at both primes above each such prime;
- marks at odd inert primes: b is a unit there.

Indeed the original coefficient pair (s,t) gives a=s-k*t and b=k*s+t. Subtracting k*a gives (1+k^2)t=pi^3*k*t, with k a unit. Thus the displayed congruence is sufficient too. In the ramified Frobenius quotient further reduced by the left maximal ideal, the original basis coefficients read s+t modulo pi, which is a modulo pi. At odd primes the lattice is the normalization and the Frobenius quotient reads the identity sheet at split primes and the conjugate sheet at inert primes. The rational primes in the two norm tests are respectively split (p=1,7 mod 8) and inert (p=3,5 mod 8).

## Isometries without enumeration

An equivariant rational isometry preserves the two rational sheets, because their joint characters differ. Commuting with the left K-action makes it multiplication by an element on each K-sheet. The nondegenerate trace pairing implies that each multiplier squares to one, hence it is ±1 independently. The mixed signs fail the integral congruence, using a vector with a a pi-unit and v_pi(2)=2<3. Thus the stabilizer is exactly simultaneous ±1, so the marked counts below divide by two to give pointed classes.

## Norm counts and thinness

In Littlewood's integral orthonormal basis let the four coordinates be (i,j,l,h). Then
```
a = (i-j-l-h) + (j-l)*pi
b = (i+j+l-h) + (i+h)*pi.
```
The squared norm is i²+j²+l²+h² (also Tr((a²+b²)/8)). Reduction a mod pi is the parity of this norm; in particular no even norm can mark at all primes. For odd norms 1,3,5,...,25, enumerating the four coordinates in [-5,5] gives respectively
```
8, 16, 24, 24, 40, 32, 20, 52, 36, 36, 52, 28, 40
```
all-prime vectors. Check by computing N(a), N(b) as x²−2y² and rejecting split divisors of N(a) and inert divisors of N(b). A zero sheet cannot pass.

The all-prime mark count of squared norm at most X is O(X^(3/2)), compared with order X² for all lattice vectors. Indeed the first-sheet factor a can have only odd inert prime divisors (no ramified factor). Each such prime generates its sole prime ideal, so a=u*n with n a positive rational integer and u a unit. In Z[sqrt 2] the units are ±k^j, j integral. Both embeddings of a have size O(sqrt X), so n≤C sqrt X, and for each n there are O(1+log(C sqrt X/n)) possible unit exponents. Summing even over all positive n gives O(sqrt X) first-sheet choices. There are O(X) choices of b in the embedding box, since this is a fixed planar lattice. These are upper bounds only; the odd norm census does not establish that every odd norm occurs.
