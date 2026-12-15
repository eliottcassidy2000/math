# Eight sheets: exactly the multiples of 2520 are universal

In the bounded stock-lattice orientation model with **eight sheets** (seven relative binary coordinates), a positive multiplier works for every stock and every fractionally feasible target in the stock lattice **if and only if it is a multiple of 2520**. The proof does not require a seven-bit basis census or a one-column repair. It combines the [forced-face period](https://github.com/eliottcassidy2000/math/blob/046cd787e68275396200f95908d0fc2bd9f8e867/research/deck-orientation-dimension-uniform-eventual-scaling-law.md) with a short walk in the finite basis quotient. This is an abstract capacity-packing theorem, not a cover with eight geometric sheets.

## A universal sufficient cutoff

Use n relative bits and augmented binary columns (1,r). Let D_k be the maximum absolute determinant of a square k-by-k binary matrix, and let h be a multiple of every nonzero determinant of binary matrices of orders at most n−1. A sufficient condition for universal packing in the stock lattice is

    h >= D_n (D_n−1).

Take a fractional vertex of the box fiber. Its strictly fractional columns are independent. If there are at most n of them, subtract the other integral contributions and project to the first coordinate (the total) and enough relative coordinates to obtain an invertible minor on the fractional columns. Such a projection exists because the row of ones is nonzero and can be extended to a basis of the selected row space. Translate a projected cube vertex to zero by complementing bits, then subtract its column from the others. The determinant is that of a binary matrix of order at most n−1. Cramer's rule therefore clears every fractional coefficient after scaling by h.

Otherwise there are n+1 fractional columns and form a full basis B. Each of those original coefficients lies at distance at least 1/D from its integer bounds, where D=abs det B. All other labels are at bounds, and the residual target after subtracting them lies in the stock lattice. In G=Z^(n+1)/B Z^(n+1), give each stocked nonbasis word the sign corresponding to moving *inward* from its bound. Those signed classes generate the same subgroup as the unsigned words. In a finite group they generate it also by nonnegative steps: repeating any class's order realizes the inverse. A shortest directed walk from zero to the scaled residual class never repeats a state, hence takes at most D−1 steps. Move the indicated nonbasis counts inward. Independence of the bound directions means repeated use of any one word moves it at most D−1 positions; the scaled positive stock at that word is at least h, so its own bound holds throughout.

Adjust the basis to pay for the moves. The total change in any basis coordinate has absolute value at most (D−1)D_n/D by Cramer's rule: each replacement determinant is an augmented cube determinant and its magnitude is at most D_n. The available scaled interior slack is h/D, at least that size by the displayed cutoff. The adjusted basis is integral because the walk cancels the residual class. This proves the sufficient bound even for composite noncyclic quotients and for stocks with no individual generator.

## The cutoff applies already at 2520

The [binary maximal determinant values](https://maths-people.anu.edu.au/brent/pd/rpb270_JIS.pdf#page=13) give D_6=9 and D_7=32, with smaller orders bounded by nine. Every smaller nonzero determinant therefore divides lcm(1,...,9)=2520, and 2520 exceeds 32*31. The sufficient cutoff proves that every multiple of 2520 works.

## Four explicit necessary divisors

Here are square binary matrices of order six, with each row encoded by its integer bit mask (bit 0 first). An indicated cofactor minor uses zero-based row and column indices. Its gcd with the determinant is one, so the cokernel is cyclic of the displayed order.

| abs det | row masks | removed row, column | minor |
|---:|---|---|---:|
| 5 | 7, 11, 45, 35, 30, 46 | 0, 0 | 1 |
| 7 | 26, 21, 40, 35, 14, 9 | 0, 0 | 1 |
| 8 | 50, 27, 57, 42, 60, 39 | 1, 0 | -1 |
| 9 | 43, 38, 44, 58, 31, 53 | 0, 0 | 5 |

For each such matrix, put the origin and the matrix columns in the face where the seventh relative bit is zero. Their augmented lattice has the same cyclic quotient in that face. Pick a generating integer target in the face and shift it by a basic lattice vector so its unique fractional coefficients are all inside positive integral capacities (for example shift all coefficients into [1,2) and take capacity two). Stock all words whose seventh bit is one as well. The augmented stock lattice is now full: their differences give all six free-coordinate units, and together with the origin they give the seventh unit and the total-coordinate unit. But the target's seventh marginal is zero, so none of those added words may be packed at any positive scale. The only packing uses the basic face columns, and its coefficients are integral exactly at multiples of the corresponding determinant. Therefore a universal multiplier is divisible by 5,7,8,9, hence by 2520. The four determinants and minors in the table were checked by exact elimination.
