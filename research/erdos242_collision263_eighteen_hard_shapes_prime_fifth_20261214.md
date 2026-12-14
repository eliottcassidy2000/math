# Arithmetic realizability of the 263 invisible exponent shapes

Use the baseline hard shared-minus phase at 131→263, with exact forced part 786 in the companion denominator X and normalized cofactor U coprime to 786. The companion has exactly three full decompositions precisely on the invisible signed-log boxes in [Hadamard's finite classification](https://github.com/eliottcassidy2000/math/commit/adfac4dd6b1041493ab3609147ffa95d5e4f51eb), subject also to input primality and the hard progression. This note filters all formal exponent shapes at the latter phase, supplies an unconditional pure fifth-power prime, and separates it from the linear Dickson families.

## Exact phase restriction

Since \(P=3144U-263\), the congruence \(P\equiv1\bmod840\) is exactly \(U\equiv26\bmod35\). Its mod-5 part is 1 and its mod-7 part is 5, a generator of the order-six unit group. If \(U=\prod q_i^{e_i}\), its mod-7 phase exists exactly when \(\gcd(6,e_1,\ldots,e_s)=1\). Necessity follows by taking discrete logs, and sufficiency is surjectivity of that linear form modulo 6; all q_i can be 1 modulo 5. In the mod-263 sign quotient those same exponents have the required log sum 46. The full U residue required is 22; because at least one e_i is odd, flipping one factor sign can reach the correct one of the two lifts. CRT then combines these local phases; the distinct q_i can be selected in their classes by Dirichlet.

Of the 26 formal exponent partitions, the exact eight removed are
\[
(2), (2,2), (3), (3,3), (4), (4,2), (10), (15).
\]
The remaining 18 pairwise compatible shapes are
\[
(1),(1,1),(1,1,1),(1,1,1,1),(2,1),(2,1,1),(2,2,1),(3,1),
(3,1,1),(3,2),(4,1),(4,1,1),(5),(5,1),(6,1),(7,1),(8,1),(9,1).
\]
This filter only tests the arithmetic phase; it is not a primality proof. Combining the residues in \(\mathbb Z/35\) with the exact lift at 263 shows that all 16 shapes with an exponent-one factor give admissible linear pairs for Dickson. Fix every other q_i prime in its CRT class and let the exponent-one factor vary through its CRT class modulo \(35\cdot263\). For \(P=3144Aq-263\), both forms q and P are units at 5,7,263 on the required classes. At 2,3,131 the P form is a nonzero constant and q excludes at most one class. At every other prime at most two classes are excluded. This concerns the companion row only, with no base-row count requirement. In particular the actual total multiplicity max is ten, attained by [the unconditional (9,1) witness](https://github.com/eliottcassidy2000/math/commit/1e4f777987aaeaac6f957d693d54312f480686ab).

## A certified nonlinear case

The pure fifth power is one of two surviving shapes with no exponent one; the other is (3,2). Let
\[
q=541831,\qquad P=146825599153870334510261754666481,\qquad X=786q^5.
\]
Then \(P=4X-263\), \(P\equiv1\bmod840\), \(P\equiv-1\bmod 131\cdot263\), and the full companion row has exactly three decompositions. No infinitude is asserted for this polynomial case.

Trial division proves q prime. The following is a complete recursive Lucas certificate for P. In each row, the factorization of n−1 is complete, and the witness a verifies \(a^{n-1}\equiv1\bmod n\) and \(\gcd(a^{(n-1)/s}-1,n)=1\) for each distinct prime listed. Each factor not itself having a row is small enough to verify by trial division.

| n | a | factorization of n−1 |
|---|---:|---|
|146825599153870334510261754666481|22|\(2^4 3^2\cdot5\cdot7\cdot31\cdot8689\cdot34693\cdot3117438525449575751\)|
|3117438525449575751|7|\(2\cdot5^3\cdot12469754101798303\)|
|12469754101798303|3|\(2\cdot3\cdot17\cdot375481\cdot325589021\)|
|325589021|3|\(2^2\cdot5\cdot79\cdot206069\)|

In the centered exponent order (P,2,3,131,q), evaluating the 891 signed tuples gives exactly these six: the vectors below and their negatives.
\[
(1,0,0,0,0),\quad(0,1,0,1,0),\quad(0,1,1,-1,5).
\]
This verifies the actual unordered count three, not just its grouped lower bound. [Nemenyi's complete witness table](https://github.com/eliottcassidy2000/math/commit/1765244ea657fa99a83eb5349d465cd505867f39) now certifies unconditional prime realizations of all 18 shapes, including (3,2) with U=601³·2621². The sixteen linear families still give conditional infinitude; not so for either nonlinear shape.
