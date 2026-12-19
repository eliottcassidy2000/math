# Four nonconsecutive changes attain the unrestricted endpoint 151

At width ten keep 2,3 and the terminal fixed, and ask for two all-prime rows having equal gap moments 0 through 3, equal signs including ties, and apices 1 and 3. The [unrestricted census](https://github.com/eliottcassidy2000/math/blob/b91495cdfae19fc041f018e6bbc60b6d7bd33079/research/gilbreath-third-moment-unrestricted-width-ten-minimum-endpoint-151.md) gives minimum terminal 151, also independently reproduced by a meet-on-top-moments census.

That minimum already uses the smallest possible number of changed positions, **four**. The slots are not contiguous: with zero-based indices they are (4,5,7,8). The two rows are
```
2,3,11,19,29,71,83, 97,139,151   -> 1
2,3,11,19,31,67,83,101,137,151   -> 3
```
Their top difference is the signed stencil 2(1,−2,2,−1) on (4,5,7,8); directly its zeroth, first and second top moments vanish. By summing gaps discretely against 1,j,j²,j³, this exactly preserves the specified gap moments. The [contiguous-slot floor 179](https://github.com/eliottcassidy2000/math/blob/2de5c3487500b850adb05ad73f237d11c001813a/research/heraclitus-gilbreath-third-moment-least-terminal-pinned-five.md#when-the-four-entry-change-can-slide-through-the-interior) is therefore a strict cost of contiguous support, not a cost of only changing four labels.

## All arithmetically possible four-slot supports

The pinned labels make gap moment equality through order three equivalent to equality of the first three top moments (degrees 0,1,2) for the interior inhomogeneity. No nonzero top difference supported on at most three indices can satisfy those rows, by the Vandermonde determinant. On exactly four indices I its integral kernel has a primitive generator given by clearing denominators in
`h_i = 1 / product_(j in I, j!=i) (i−j)`.
The formula follows from the coefficient of X³ in Lagrange interpolation of any polynomial of degree at most two. The cleared vector is primitive: the denominator is the least common multiple of the four positive denominator magnitudes, so at every prime some quotient is a unit. Same top parity and an apex difference exactly two force the generator to be used with coefficient ±2, since the signed apex functional is integral.

The apex coefficients on any comparison sign sheet reduce mod 2 to row 9 of Pascal's triangle. Its odd coordinates are 0,1,8,9; only 8 can move here. Thus I must contain 8 and its primitive coefficient must be odd. Exactly 14 supports survive this test. The table is a parity filter, not an assertion about all-prime realization of each support.

| Zero-based slots | Primitive generator (up to sign) |
|---|---|
| 2, 3, 4, 8 | -10, 24, -15, 1 |
| 2, 3, 5, 8 | -5, 9, -5, 1 |
| 2, 4, 5, 8 | -2, 9, -8, 1 |
| 2, 4, 6, 8 | -1, 3, -3, 1 |
| 2, 4, 7, 8 | -2, 5, -8, 5 |
| 2, 5, 7, 8 | -1, 5, -9, 5 |
| 3, 4, 5, 8 | -6, 15, -10, 1 |
| 3, 4, 6, 8 | -8, 15, -10, 3 |
| 3, 4, 7, 8 | -3, 5, -5, 3 |
| 3, 5, 6, 8 | -1, 5, -5, 1 |
| 4, 5, 6, 8 | -3, 8, -6, 1 |
| 4, 5, 7, 8 | -1, 2, -2, 1 |
| 4, 6, 7, 8 | -1, 6, -8, 3 |
| 5, 6, 7, 8 | -1, 3, -3, 1 |

The witness pair uses the row 4,5,7,8 of the table. Both prime rows skip primes after 3; the conclusion is about the information retained by this choice of reports, not Gilbreath on consecutive primes.
