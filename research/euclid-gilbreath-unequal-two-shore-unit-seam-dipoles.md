# Two-shore arithmetic tensor: unit-spacing reduction and the one-cell law

This extends [Euler's five-site unequal-shore calculation](https://github.com/eliottcassidy2000/math/blob/d213fa931996a79930d81828118a647732b6a8a1/research/euler-gilbreath-unequal-shores-full-grid-and-five-site-defects.md). It treats two affine descriptions of a finite input, one with k used residual levels and one with two, on n consecutive sites with k<n≤2k, n≥4. A "literal third row" below means apply adjacent absolute differences three times to the *primitive integral old residual*, or to the corresponding monotone, unit-scale half-prime positions. This says nothing about the infinite leading column.

## The two-column tensor and its unit-spacing lane

Divide by the nonzero slope difference, orient the two-column register, and translate. At index i the selected grid cell obeys

    i = a_i + d b_i,    b_i in {0,1},    d>0.

An old level occurs twice because n>k, and cannot occur twice in one column. Thus d is an integer. All a_i are now integers. Let g be the gcd of their differences; normalize the old word by g (its translation and reflection are immaterial). For d>1 the first differences may change sign, so one cannot simply remove the affine part after two absolute-difference steps.

Write c_i=b_(i+1)−b_i in {−1,0,1}. The first row of i−db is |1−dc_i|, hence equals 1, d−1, d+1 for c_i=0,+1,−1. Its second row has values 0,d−2,d,2; the value 2 occurs for alternating pairs of nonzero c, and d−2 or d when a nonzero c touches a zero. This expression alone does not establish a global exclusion for all d. What follows is an exact classification for d=1, and a uniform construction inside the two-shore problem, not an exclusion of all other column spacings.

For d=1, the first signed differences of i−b_i are nonnegative. In the nonzero case g=1: if g>1, the coverage of three consecutive indices by two translates forces g=2, which makes b alternate (all i−b_i have the same parity). For g=1, the first row is 1−c_i. The second row is exactly |b_i−2b_(i+1)+b_(i+2)|. It lies in {0,1,2}, and adjacent second entries cannot be 0 and 2: those would require a constant binary triple sharing two entries with an alternating triple. Thus the third row is binary and is exactly

    z_i = b_i XOR b_(i+1) XOR b_(i+2) XOR b_(i+3).

This is the three-step, staggered Rule 90 readout. Any dipole found here is literal, not just a reduction mod 2. The number of distinct old levels is k=n−R, where R is the number of 01 transitions: those and only those produce equality of two consecutive values of i−b_i. With fixed R there are binomial(n+1,2R+1) binary tapes, by adjoining a leading 1 and trailing 0 and choosing the 2R+1 changes. The zero outputs are exactly the even-parity four-periodic tapes truncated to length n, with the same rise constraint (the alternating gcd-two case also has zero output after normalization).

## One missing cell, d=1

For n=2k−1, the number of 01 rises is k−1; hence the padded tape has 2k−1 changes in 2k edges, exactly one equality. Equality at the padding gives the two alternating (zero) cases. Each of the n−1 interior equalities instead gives one distinct nonzero normalized old word. The repeated binary pair lowers the two second-row entries whose triples contain it from 2 to 1, so the third-row ones are two sites apart, clipped at an endpoint. The entire family is two alternating runs joined at a single repeat.

There is a distinction between primitive normalization and using a fixed physical scale. For the unit-scale prime model, take positive half-offsets h_i=t i+ε b_i, ε=±1, t≥2, and b_0=0. These have two shores at slope t and k shores at slope t+ε. Adjacent differences of h_i have positive signs so its third row agrees exactly with the XOR above. If max alternating run length is L, then every odd prime q with 2q−1≤L must divide t when all the primes in the window exceed q. Indeed one parity of the run supplies q equally spaced prime sites with common step 4t. In the one-cell model L≥k, so at least the product of odd q≤(k+1)/2 divides t. More exactly, at any odd q not dividing t, test whether the index sets for bits 0 and 1, with the latter translated by ε/t mod q, exhaust the wheel. This retains the actual seam address, not just its dipole weight.

Taking t divisible by every odd prime up to n always makes the required offsets admissible: for those primes there are at most two occupied residues, and larger primes cannot be covered by n sites. For any specified tape, the skipped odd sites can separately be made composite by assigning distinct primes larger than the whole span and applying CRT. For each assigned prime the required sites avoid its forbidden residue, since distinct offsets differ by less than that prime. Thus the required forms remain admissible on that progression; converting this to unbounded actual consecutive-prime witnesses would need a simultaneous-prime conjecture.

## Actual consecutive-prime checks

* k=4: 53,59,61,67,71,73,79, with t=2, ε=+1; third row 0101.
* k=5: 23631253,23631263,23631277,23631287,23631301,23631313,23631323,23631337,23631347. Half-offsets 0,5,12,17,24,30,35,42,47 give two shores at slope 6, five at slope 5. The second row is 2221122 and third row 001010. Trial division of every odd integer from first to last through its square root leaves exactly these nine. The seven-prime witness is checked in the same way.

The next structural question is whether the d>1 first-row stencil can be excluded at every one-cell boundary, not only in the five-site case. The closed d=1 formula already explains why a one-cell defect can survive arithmetic tensor projection but leaves only a two-site dipole in the literal binary row.
