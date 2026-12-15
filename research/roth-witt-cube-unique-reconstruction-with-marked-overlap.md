# The first marked Witt cube needs exactly one top donor

In the [distinct-prime shift comparison](https://github.com/eliottcassidy2000/absolute-shtuka/blob/60552a039b119bdbc555cd0e7e36342c511be47d/notes/roth-distinct-prime-shift-fixed-mixed-donor-and-weighted-bound.md), a normalized divided difference and the actual mixed coordinate differ by a polynomial in earlier coordinates. At three distinct primes this gives a literal integral cube. All six orders share a top coordinate with unit coefficient, even where a bare shift fails to read it.

Let A be the universal big-Witt coordinate ring, with independent variables X_j, commuting Frobenius lifts Φ_p and δ_p(a)=(Φ_p(a)−a^p)/p. Let S be a finite set of distinct primes, n its product, and pick any order of S. Write D_S=δ_(p_m)...δ_(p_1) X_1, so the operator on the left is applied last. Then
```
D_S = X_n + P_S(X_j : j proper divisor of n)
```
for a weighted homogeneous integer polynomial, where X_j is of weight j. Different orders give differences depending only on proper faces. More generally the same triangular statement starts from X_i if i is coprime to n, using coordinates on divisors of in. No inverse of a prime is needed to reconstruct the named top coordinate from D_S and the proper faces.

To prove the basic step, use the ghost formula to solve Φ_p(X_i). If p does not divide i, then the new variable X_(pi) comes only from the top term of the shifted i-th ghost, with coefficient pi before dividing by i. All other variables have indices proper divisors of pi. Thus δ_p(X_i)=X_(pi)+L for integral L (integrality follows from the Frobenius congruence). If P depends only on proper divisors of i, Φ_p(P) depends only on proper divisors of pi. For A=X_i and B=P,
```
δ_p(A+B)=δ_p(A)+δ_p(B)+(A^p+B^p−(A+B)^p)/p.
```
The last two terms cannot contain X_(pi). Induction proves the coefficient-one statement. The same proof with products need not replace the normalized differences by ordinary derivations.

For a cube on p,q,r: take all proper faces and any one of the six ordered top reads; keep the five remaining readings as checks, each differing by a known integral polynomial from that first read. This is both necessary and sufficient: recovering X_(pqr) by subtracting P sets the unique top coordinate that realizes all six, over any target ring. If the top is omitted, specialize all proper faces to zero and vary X_(pqr); no lower read can distinguish the possibilities. Over a ring in which p,q,r vanish selectively, this coefficient-one statement is about the normalized marked reads, not taking differences of already reduced unmarked ghosts.

[Common ghost height at repeated primes](https://github.com/eliottcassidy2000/math/blob/e639b2dae9e555dd9a822beac512e9a3f372b0bd/research/roth-carry-all-indices-ghost-height.md) carries a different invariant. The [coherence/cost atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/coherence-vs-cost), [shifted grid translation](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/witt-affine-congruence-grid-filtered-rank.md) and [problem frontier](https://github.com/eliottcassidy2000/each-problem/tree/main/absolute-shtuka) separate coordinate gluing from selection. The [tetrahedral overlap](https://github.com/eliottcassidy2000/absolute-shtuka/blob/cafc7b4dc1fbb77b28dc15a6bb666a74229b8d47/notes/tetrahedral-carry-disclosure-exact-dual-and-obstruction.md) prompted testing if a shared top slot suffices, not supplying a proof. The [16 ledger](https://github.com/eliottcassidy2000/numerology/tree/main/16) is a numeral cross-reference only. This cube is for the standard Witt coordinate carrier; it does not identify terminal rows selected independently at different primes.
