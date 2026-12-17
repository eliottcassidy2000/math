# A height census of primitive optimal hexagon friezes

The [triangle/hexagon classification](https://github.com/eliottcassidy2000/each-problem/blob/28679c9dabc5232115242c8294815fc8331a3fb2/mondrian/integer-optimal-tournament-friezes-only-three-and-six-rays.md) gives the real-optimal rational profiles at six rays: successive bracket magnitudes Q, opposite 2Q, and alternate short diagonals Q a and 3Q/a, with 3/2<=a<=2. Fix the circular order and which parity uses a. A primitive profile has gcd 1 among all bracket labels.

**Census.** For a=r/s in lowest positive terms, the primitive labels occur at exactly
```
Q = rs/gcd(r,3).
```
Every such profile has an integral two-row realization. The first interior choice, up to interchanging parity, has Q=15 and short diagonals 25 and 27. The number of ordered primitive profiles of maximum bracket at most H is
```
[9/(4*pi^2)] log(4/3) H + O(sqrt(H) log H).
```
Unmarking which parity uses a divides the answer by two because a=3/a is irrational.

## Clearing the profile

Integrality is equivalent to s dividing Q and r/gcd(r,3) dividing Q, two coprime requirements. Their product is the smallest Q and the resulting bracket list is primitive: a common divisor could be divided out to make a smaller integer profile. A rationally decomposable primitive integral 2-vector has integral representatives: intersect its rational row plane with Z^6 to get a saturated rank-two lattice. The wedge of its basis is primitive (extend that basis to a basis of Z^6), hence is the given bracket vector up to sign. Swap the two rows if needed. Thus the exact denominator price is not merely a rational constraint.

The first interior scale is certified by the very small divisor test: for Q=1,...,14, the only admissible pairs are (3Q/2,2Q) and the reverse when Q is even, and none when Q is odd. This follows by listing divisors x of 3Q² in [3Q/2,2Q]. At Q=15 the divisors in the interval are 25 and 27. In particular the first interior primitive chart has maximum 30, versus 4 for the endpoint chart.

## Counting primitive profiles

Put X=H/2. Count lattice points in the fixed ratio sector 3/2<=r/s<=2 with rs<=X if 3 does not divide r, and with rs<=3X if 3 divides r, always requiring gcd(r,s)=1. The area in the sector rs<=Y is (Y/2)log(4/3), by integrating over t=r/s. Among coprime pairs the relative density of 3|r is 1/4: of the eight allowable residue pairs mod 3, two have r=0. The density of coprime pairs itself is 6/pi². These densities follow directly by Möbius inversion over divisors coprime to 3 and the residue counts at 3. In each such residue class the lattice-area estimate for this bounded dilate is area/9+O(sqrt(Y)+1); after scaling by a common divisor d and summing through O(sqrt(Y)), the boundary error is O(sqrt(Y) log Y) and the truncated area tail is O(sqrt(Y)). Thus the weighted main term is
```
(6/pi²) * (log(4/3)/2) * ((3/4)X + (1/4)3X).
```
This simplifies to the claimed coefficient in H. The alternating scale is a genuine one-rational-parameter register, but how much it costs depends on both numerator and denominator. This is a profile count, not a count of physical Mondrian hexagons, and it does not imply a layout gadget.
