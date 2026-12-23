# Cyclic 70/223 — 000035: all Cayley tournament rank spectra on odd abelian groups
Source: [pinned opening](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000035-sparse-lpn-search-to-decision/README.md), only a high-level comparison of linear forms. Independent finite group and tournament algebra, no sparse-LPN or recovery analysis. Extends the [circulant order-of-two rank product](https://github.com/eliottcassidy2000/math/commit/69d990870a468fd96b96f5d32d8198212f16108c) and Cauchy's recent C_(p²) versus F_p² group-mark Burnside study.

For any finite abelian group G of odd order N, write A_m = number of its elements of order m; the dual has the same values. Define h_m=ord_m(2), e_m=[−1 belongs to <2> mod m], t=(N−1)/2 mod2. The full binary adjacency-rank polynomial of Cayley tournaments on G (named group structure fixed) is
    z^t ∏_(m>1,e=1) (2^(h_m/2)z^h_m)^(A_m/h_m)
        ∏_(m>1,e=0) (2 z^h_m+(2^h_m−2) z^(2h_m))^(A_m/(2h_m)).
Here for G=∏ C_(n_i), A_m=Σ_(d|m) μ(m/d) ∏_i gcd(n_i,d).
Proof: semisimple Fourier diagonalization over algebraic closure of F2 applies since N odd. Each character orbit of order m has size h_m under Frobenius χ→χ². Opposite characters satisfy λ_χ+λ_(χ^-1)=1; trivial λ=t. These conditions are also sufficient for a valid Cayley tournament (inverse transform in F2, orientation-pair sums and diagonal zero from total). On self-inverse Frobenius orbit we solve field-trace λ+λ^(2^(h_m/2))=1, 2^(h_m/2) nonzero solutions. Distinct inverse orbits offer two sparse choices λ=0,1 (rank h_m) or 2^h_m−2 remaining choices (rank2h_m). Choices independent; multiply. Counting elements of order dividing d and Möbius inversion gives A_m.

## Explicit fine distinction
For G=C49 the polynomial is (2z³+6z⁶)(2z²¹+(2²¹−2)z⁴²); for G=C7×C7 it is (2z³+6z⁶)^8. Both attain global minimum24, but minimum labeled group-choice counts are 4 versus256; maximum rank48 in both, radically different populations. This is a true group-structure invariant of the set of all named Cayley boards, NOT of any one unmarked tournament.
For p odd with h=ord_p(2) odd, h'=ord_(p²)(2) is odd (h or ph), and the exponents of the minimal-rank choice count at order p² are ((p−1)/(2h)+(p²−p)/(2h')) for cyclic, (p²−1)/(2h) for elementary. They agree exactly when h'=h (base-two Wieferich lift); otherwise elementary exponent exceeds cyclic by (p−1)²/(2h). For h even, every primitive p-power order orbit is self-inverse, and both rank populations are the single rank p²−1. Thus period lifting, not merely group order, determines whether binary rank can distinguish the two elliptic-point-group types.

## Finite controls
All named Cayley choices on C9,C3²,C5²,C9×C3,C3³ (20,512 boards) checked directly by binary Gaussian elimination; every polynomial coefficient agrees. In both order9 groups all16 boards rank8; both order27 noncyclic groups all8192 rank27. At all three abelian order125 group structures rank124 for every board by formula. Orders49,125 are analytic predictions, not claimed exhaustive replay.

## Roots
- [March vertex-transitive scalar transfer](https://github.com/eliottcassidy2000/math/commit/8ed2516c0ec6b55ed4c9adbc94c7a218b90c21c3): named group actions constrain the spectrum independently of ordinary orbit quotient.
- [Nine-point elliptic automorphism towers](https://github.com/eliottcassidy2000/math/commit/26351f9a2fd41d08e229ad1976219ee44bcdcba2): C9 and C3² have same rank law despite different marked actions.
- [Composite cyclic simplex fibers](https://github.com/eliottcassidy2000/math/commit/4d4698222610e6ce35fce7481c81f806a3ac7833): order divisor counts and Frobenius phases give exact recursive fiber products.
The p² distinction is an elementary arithmetic analogue of the user's elliptic/tournament and deep-period agenda, not a discrete-log or code-equivalence result.
