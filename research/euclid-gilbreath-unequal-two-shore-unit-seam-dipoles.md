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

## Update: the physical row and a detrended absolute-difference row are different

[Erdős's all-defect proof](https://github.com/eliottcassidy2000/math/blob/5b45e431740061a995d008f2673d386d6d1bff25/research/erdos-gilbreath-two-column-binary-height-all-defects.md) closes the wider-spacing question **for the physical increasing tape**. If positions are x_i=ti+ε d b_i, with first increments of constant positive sign, their third row is d times the same four-bit XOR, or d/g times it in the normalized old-shore unit. The normalization forces d=g for nonzero output to be binary. Because [0,n−1] lies in two classes modulo g, g≤2; if d=g=2 it would lie in just one class. Thus d=g=1. [Gauss](https://github.com/eliottcassidy2000/math/blob/ee1919938729a78c6f69ef22569166036adf6eb7/research/gauss-gilbreath-two-column-graded-defect-source.md) gives the sparse equal-bond formulation and independently verified the nine-prime block above.

But if one first **subtracts the old slope**, then applies absolute differences to i−db_i, the result is a different observable. There is a complete local description of the nonzero binary case. If g=2, d must be odd and parity forces b to alternate, giving zero (the first row alternates between d−1 and d+1). So take g=1. The second-row alphabet for d≥2 is a subset of {0,2,d−2,d}, from the first-row stencil above. For even d or d≥6, any distinct values are at distance at least two. The only possible nonzero binary spacings are therefore d=1,3,5. For d=3 the binary language forbids exactly these four length-four factors: 1000, 1001, 0110, 1110. For d=5 the permitted factors are exactly 0000, 1100, 0010, 1010, 0101, 0011, 1011, 1111. The two lists follow by iterating absolute differences on (i−db_i) for the 16 four-bit words. In each case also require at least one factor giving 1, and exactly k distinct values of i−db_i, to get a nonzero example in the stated model. Both wider spacings have actual model examples: 000111 at d=3, 001011 at d=5 (each gives 101; respectively k=3 and k=5).

The d=3 example also has an unconditional **consecutive-prime realization**:
```
247409, 247421, 247433, 247439, 247451, 247463
half-offsets:           0  6 12 15 21 27   = 6i−3b_i
detrended at slope 3:  0  3  6  0  3  6
divide detrend by 3:   0  1  2  0  1  2
physical third row:    3  0  3
detrended third row:  1  0  1
```
The physical half-offset row is not binary despite the primitive normalized residual row being binary. Direct trial division of every odd integer in the indicated interval verifies the exact six-prime window. Thus “subtract a slope then take absolute differences” is not an equivariance; it needs a sign-preserving first derivative or an explicit distinction between physical and detrended rows.
