# The one-axis Padé root floor has Bessel Galois group and density 1/r!

The [one-axis Padé classification](https://github.com/eliottcassidy2000/math/blob/eb03273855b7409b98678e23642de1968863ab61/research/roth-integral-euler-mark-root-gate-binomial-extremizers.md) finds the cheapest entire-torus polynomial when f=tQ and all r unit roots split. It does not require splitting over Q. For a **fixed rational extremizer** of that family, the good primes with complete splitting, and hence maximal full-split refund, have density **1/r!**. For r≥2 it never splits completely over the reals. Thus the same family has different archimedean and finite arithmetic gates. This is a statement about all slopes, not the selected nonroot mark.

## Equal fields: the square-root mark already belongs to the root field

Normalize the parameter λ² to 1 by rescaling t: for rational nonzero w=λ², the unit-root factor is w^r Q_1(t/w). No square root of w is needed to compare splitting fields. Put
```
P_r(y)=sum_(j=0)^r binom(r,j)(2r−j)!/(2r)! y^j
A(z)=z^r P_r(−1/z), B(z)=z^r P_r(1/z), S=AB=Q_1(z²).
```
The classification's Wronskian identity gives, at each A-root b, b³ Q_1'(b²)=c for the single nonzero rational constant c=−S(0)/2. If a=b², then b=c/(a Q_1'(a)), so the root fields ℚ(a) and ℚ(b) coincide. This is an equivariant bijection of the two root sets, not just a finite-to-one squaring map. Simplicity and disjointness from the opposite factor follow from the same nonzero Wronskian at the roots.

Now let y_r denote the ordinary Bessel polynomial (coefficient of x^j equal to (r+j)!/(2^j(r−j)!j!)). Writing α_r=r!/(2r)!, coefficient reversal gives
```
A(z)=(-1)^r α_r y_r(−2z).
```
By [Grosswald's Galois theorem](https://link.springer.com/book/10.1007/BFb0063135) conditional on irreducibility, and [Filaseta–Trifonov's irreducibility theorem](https://people.math.sc.edu/filaseta/papers/besselconj0701.pdf), this group is S_r. The same holds for Q_1, and Q_1 is irreducible over the rationals. At good primes the Frobenius action on the roots therefore has the cycle-type distribution of a uniform permutation of r objects, by [Chebotarev](https://math.mit.edu/classes/18.785/2018fa/LectureNotes28.pdf). Complete splitting is the identity, with density 1/r!. This concerns the maximal refund **with r unit roots**; primes with fewer roots may have other refunds.

## Real gate and exact discriminant

There is an elementary real control independent of the Galois theorem:
```
P_r(y)=1/(2r)! integral_0^infty e^(−x) x^r (x+y)^r dx.
```
For r even this is positive for every real y. For r odd its derivative is positive everywhere and its leading term has odd degree, so it has exactly one real zero. Therefore Q_1 has zero real roots for r even and one for r odd. Positive roots correspond to real roots of A; a negative root would give a purely imaginary root of A, whose complex conjugate would be a root of A and B together, impossible. Rescaling by a nonzero rational w preserves the real root count.

The Wronskian also gives a closed discriminant: each a obeys a³ Q_1'(a)²=c²; the product of the roots is α_r², and |c|=α_r²/2. Taking the product and using the sign from the real root count gives
```
disc(Q_1)=(-1)^floor(r/2) α_r^(2r−3) / 2^r.
```
Its square class is (-1)^floor(r/2)(2r−1)!! (odd double factorial), unchanged by rational rescaling. For r=2 this is −3; for r=3 it is −15; for r=4 it is 105. At r≥2 it is nonsquare also directly: Bertrand gives an odd prime strictly between r and 2r, with multiplicity one.

## Holding a congruence lane fixed

Let F be the splitting field and let d be the fundamental discriminant of its quadratic sign field. Its intersection with Q(ζ_m) is abelian over Q. Since the abelianization of S_r (r≥2) is C₂, that intersection is either Q or the sign field, and the latter occurs exactly when |d| divides m by the conductor of a quadratic character. Thus the primes satisfying both p≡1 mod m and complete splitting of Q_1 have density
```
1/(r! φ(m))   if |d| does not divide m,
2/(r! φ(m))   if |d| divides m.
```
For a general reduced class b mod m, the same counts hold, except that in the sign-field case the density is zero if the quadratic character at b is negative. More generally the factorization type is uniform in the selected parity of S_r in the sign-field case and unconstrained in the disjoint case. For example the r=3 extremizer has sign field of discriminant −15. Imposing p≡1 mod 15 raises the conditional full-split density from 1/6 to 1/3; a class of negative character rules it out. This follows by counting pairs of automorphisms in the compositum agreeing on the intersection, not by treating the two prime tests as independent.

A fixed rational Q that is not a member of this Padé family can meet the maximal fully split refund at only finitely many primes of good reduction: the classification recovers w from the next-to-leading coefficient, and consequently all other coefficient relations are fixed rational equalities that would have to hold mod p. Neither the density calculation nor this converse constructs a single cross-prime terminal witness.

## No intermediate cancellation at partial splitting (outside finitely many primes)

For r≥2 let w_a=a³Q_1'(a), so the first root moment of f=tQ_1 on a subset R is Σ_(a∈R)w_a. Every w_a is nonzero, and the full sum is zero by maximal refund. No proper nonempty subset can have sum zero in characteristic zero. Indeed apply a Galois transposition which swaps an inside root with an outside root and fixes the rest. Subtracting the two zero sums forces the corresponding weights equal. All cross pairs are available in S_r, so all the weights would be equal, contradicting their nonzero values and their full sum zero. The product of all proper nonempty subset sums is a nonzero symmetric rational number. Exclude its finite set of bad prime divisors and all original bad primes. Now no proper nonempty fixed-point set of Frobenius has zero first root moment modulo p.

Consequently the entire-torus correction has **only three behaviors** for a fixed rational Padé extremizer outside that finite set: it is zero when Frobenius has no fixed points; its exact degree is p−2 if the fixed-point set is nonempty and proper; its degree is p−1−r if Frobenius is the identity. These occur with densities D_r/r!, 1−(D_r+1)/r!, and 1/r!, where D_r counts derangements. The statement holds after rational rescaling, since each weight changes by the same nonzero factor. It requires the bounded nonroot polynomial to have degree below the floor if one wants the same degree conclusion for the whole reporting function, not just its root correction.

If the congruence lane forces an even or odd permutation, denoted by sign ε, the conditional no-root proportion is (D_r+ε(−1)^(r−1)(r−1))/r!, and the full-root proportion is 2/r! on the even lane and zero on the odd lane. For the signed derangement count, expand det(J−I), where J is the all-ones r×r matrix: exactly the derangements occur, signed. Its eigenvalues are r−1 and −1 with multiplicity r−1. In particular for r=3 a sign-even congruence lane has no intermediate behavior: all its primes either have no roots or have the maximal refund; the sign-odd lane has one root and always pays degree p−2.

## Archive reuse

- The [root-gate Fourier atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/09f78024feb860c4532b4a2072b5941c3a153a4b/abstract-concepts/root-gate-fourier-moments-and-binomial-rigidity.md) isolates the root moments. The rational inverse to squaring preserves their Frobenius labels.
- The [marked Hermite puncture](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/heraclitus_split_budget_to_hermite_puncture_20261215.md) motivates retaining the derivative in that inverse instead of throwing it away when the roots are squared.
- The [absolute-shtuka docket](https://github.com/eliottcassidy2000/each-problem/tree/main/absolute-shtuka) keeps archimedean and good-prime observations in separate slots, and asks for a comparison only once the marks have actually been identified.
