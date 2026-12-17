# First live cooling square: an infinite fresh-join family and its Pell obstruction

Use the positive Collatz shortcut. A raw-square mark means that the current height y plus the original seed n is a square. A live mark here has a fresh incoming edge from a smaller positive seed, and none of the main path has dropped below n. This is stronger than seeing a square and a different incoming edge separately.

The [third-cooling Pell family](https://github.com/eliottcassidy2000/math/blob/1879b7075c18679141eacf634d87860b56ae0e6f/research/collatz-shifted-square-third-cooling-live-square-dead-join.md) has no fresh edge at its square. At the earliest possible live cooling rung, the unmarked seed family instead gives infinitely many witnesses, but it has **no overlap** with the shifted-square starting rail.

## An exact first-hit family

Take any positive even q≡±50 (mod 145), and put
```
u=(4q²+5)/145,   n=16u−1,   y=(81u−1)/4,   z=(27u−1)/2.
```
The first four shortcuts are odd: their endpoints are 24u−1, 36u−1, 54u−1, 81u−1. Since q is even and 145≡1 mod 16, u≡5 mod 16; in particular 81u−1 has valuation exactly two at 2. The next two shortcuts are even and the sixth endpoint is y. The cooling is still above the seed, since y−n=(17u+3)/4>0. The competing incoming edge is odd: z≡1 mod 2, T(z)=y and n−z=(5u−1)/2>0. The main path entered from 2y, so the two incoming edges differ. The rival first meets the recorded main path at y, since until then the rival is just z<n. The mark is n+y=q².

There is no earlier raw square. Against n, the four odd-step sums are 40u−2, 52u−2, 70u−2, 97u−2, whose residues mod 16 are respectively 6, 2, 12, 3. At the first cooling step the sum is (113u−3)/2. Since 5 divides q, the defining equation gives 29u≡1 (mod 5), or u≡4. The first-cooling sum is 2 mod 5. This proves the first-square and first-meeting claims for the entire arithmetic progression of q.

Conversely, all seeds with exactly four initial odd and exactly two cooling shortcuts and a raw square at step six are in this family. Write n=16u−1 with u odd. With exactly two cooling steps y is odd, so q is even. The square equation is 145u=4q²+5. Modulo 5 it forces q≡0, and modulo 29 it forces q≡±8, equivalently q≡±50 modulo 145. The least positive allowed q is 50, giving n=1103, y=1397, z=931, and 1103+1397=50². The second cooling is the earliest possible live cooling index because odd indices have no fresh incoming edge. Two or fewer initial odd steps cannot reach the second cooling above the seed, and with three odd steps the cooling has length one (3³u−1≡2 mod 4 for u odd). Thus four odd steps is the earliest ascent length admitting this kind of live mark.

## Why requiring a square initial parameter loses every witness

If u=t², then x=2q would solve x²−145t²=−5. Write ζ=x+t√145; after possibly negating both coordinates, ζ>0. The norm-one unit ε=(12+√145)² preserves integral coordinates, in both directions. Scale by a power of ε into the interval [√(5/ε),√(5ε)). The new integer coefficient t' satisfies
```
0 < t'=(ζ+5/ζ)/(2√145)
      ≤ √5(√ε+1/√ε)/(2√145) = √5.
```
The only possibilities t'=1,2 give x'²=140 or 575, neither square. Thus there is no integral solution, even though the unrestricted progression has arbitrarily large seeds. This is an obstruction to transferring the live join to this square-seed rail, not an obstruction to global Collatz descent.
