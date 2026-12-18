# Most primitive hexagonal rays have no square-sum Farey partner

**PROVED.** Among primitive integer rays of hexagonal norm at most X, only O(X/sqrt(log X)) can have a determinant-one neighbor whose norm completes a square total. This counts possible **starting rays**, not the [possible square-total roots](https://github.com/eliottcassidy2000/math/blob/d7f88b76b0e2163c59cdbd111023665195fe84f2/research/erdos-hexagonal-farey-square-totals-half-dimensional-wheel.md) and not the number of partners. The two half-dimensional sieves remove different local events. The bound is compatible with infinitely many partners at particular rays, such as [the four unit orbits at norm 57](https://github.com/eliottcassidy2000/math/blob/8766a4c299670d28a72ab022ae160701164d7a8b/research/hexagonal-square-sum-fixed-ray-pell-four-orbits-at-57.md).

## The marked norm obstruction

If A=Q(u)=u_1²+u_1u_2+u_2² has such a neighbor, a doubled cross term S and the square root k satisfy
```
S²−A(2k)²=−(4A²+3).
```
For p≥5, if A is a nonsquare mod p and p divides 4A²+3, then p divides both S and 2k. Thus valuation exactly one of 4A²+3 at that prime is forbidden. This is an obstruction to the norm equation itself, stronger than testing the marked residue of S on a single candidate.

The possible root classes of 4A²+3 mod p occur exactly for p≡1 mod 3, with two simple roots. Let b_p count which of those two are nonsquares. For p≡7 mod 12, exactly one is nonsquare, since the roots are negatives of each other. For p≡1 mod 12, both or neither are nonsquares. To distinguish these two cases, the roots can be squares precisely when x^4+12 has a root mod p (substitute x=2 sqrt(A)). The splitting field L of x^4+12 has degree eight: it contains K=Q(i,sqrt(−3)), over which one fourth root generates L quadratically. That fourth root cannot lie in K, since the automorphism fixing i and reversing sqrt(−3) would multiply it by ±i and could not then have order two. Among primes splitting K, the nonidentity element of Gal(L/K) is central and fixes none of the fourth roots. Those primes have density 1/8 among all primes and are exactly the p≡1 mod 12 case with b_p=2 (away from the finite ramified set). The p≡7 mod 12 case has density 1/4 and b_p=1. Thus the averaged sieve degree is 1/4+2/8=1/2, not the 1/4 obtained by keeping only the easiest progression.

## Two-coordinate sieve, not a count of norm labels

Each bad root mod p has exactly p−1 lifts to a norm class modulo p² with valuation exactly one. For each such lifted class, Q(x,y) takes that value in exactly p(p−1) residue pairs modulo p²: since p splits the hexagonal norm, an invertible change of variables writes Q as a product, and one can choose either unit factor freely. Hence the forbidden density on pairs is
```
g(p)=b_p · p(p−1)² / p^4 = b_p/p + O(p^−2).
```
The [Mertens theorem for Chebotarev sets](https://arxiv.org/abs/2103.14747) now gives ∏_(p≤z)(1−g(p)) of order (log z)^−1/2, including the required quotient bound for an upper sieve. The p≡7 mod 12 part is also a singleton Frobenius class in K. No distribution conjecture for polynomial values is needed.

Every pair with Q≤X lies in the box |x|,|y|≤sqrt(2X). For squarefree d, CRT gives ρ(d)=∏_(p|d)b_p p(p−1)² forbidden residues of pairs modulo d². Their count in the box is its exact integer cardinality times ρ(d)/d^4 plus O(ρ(d)(sqrt(X)/d²+1)). Since ρ(d)≤d^(3+o(1)), the summed remainder up to level D is O(sqrt(X) D^(2+o(1))+D^(4+o(1))). Choose D=X^(1/10), and z=D^(1/s) for a sufficiently large fixed s in the [upper-bound fundamental lemma](https://www.cambridge.org/core/books/abs/higherdimensional-sieve-method/fundamental-lemma/ADA0817360576D0B04B600E5A64DBE33). The main term is O(X/sqrt(log X)); the remainder is smaller. The same upper bound applies after restricting to primitive rays and identifying orientations. There are Θ(X) primitive directions up to that norm cap by elementary lattice counting with Möbius inversion, so the partner-bearing directions have density zero.

This is a necessary sieve only: passing every listed small cut does not establish an integer Pell seed. It does not bound the number of partners at a ray with an actual seed, and it does not imply that the known hexagon is the only cycle.
