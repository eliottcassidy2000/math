# From eight sheets onward, the deck Smith period has no early holes

In the stock-lattice deck model with **any number of sheets at least eight**, every positive multiple of the dimension's eventual Smith period is already universal. Thus there are no small exceptions inside the necessary period, in any of those dimensions. The exact numerical period is a separate matrix census. This extends the [finite-dimensional eight- through eleven-sheet results](https://github.com/eliottcassidy2000/math/blob/e94230b3f96337cfc2571be991b4445752234b63/research/deck-orientation-exact-universal-scales-eight-through-ten-sheets.md) and the [explicit eleven-sheet bound](https://github.com/eliottcassidy2000/math/blob/cd5362fe02626df4ba56f858e81a53933406be0a/research/deck-orientation-finite-quotient-repair-exact-eight-sheet-multiplier.md). The extra ingredient is a family of binary simplices whose Smith exponents fill an entire Fibonacci interval.

## The two bounds to compare

Let n be the number of relative bits, so there are n+1 sheets. Put P_(n−1) equal to the lcm of the largest Smith factors of invertible binary matrices of orders at most n−1. The [forced-face rule](https://github.com/eliottcassidy2000/math/blob/046cd787e68275396200f95908d0fc2bd9f8e867/research/deck-orientation-dimension-uniform-eventual-scaling-law.md) shows every universal scale must be a multiple of P_(n−1): put the basis on a zero-margin cube face and add the opposite face to keep the whole stock lattice full. The [shortest quotient walk](https://github.com/eliottcassidy2000/math/blob/490812987feb0b555eae11e9e42f6e794f59528a/research/deck-eight-sheet-sharp-2520-and-quotient-walk.md) shows that every such multiple h>=D_n(D_n−1) works, where D_n is the maximum absolute binary determinant of order n. For fractional supports of at most n columns, clearing the smaller projected affine basis only needs its largest Smith factor, so the proof uses P_(n−1), not the larger lcm of all determinants. Full supports use the quotient walk.

It is therefore enough to separate a lower bound for P_(n−1) from Hadamard's upper bound

    D_n² <= H_n := (n+1)^(n+1) / 4^n.

## A binary border realizes every cyclic order through a Fibonacci bound

For order k>=4 use a (k−1)-square unit upper triangular binary block U with U_ij=1 above the diagonal precisely when i and j have opposite parity. Let b be its last coordinate vector. Reading U^(-1)b from the last coordinate back gives

    1, −1, 1, −2, 3, −5, 8, …

The jth entry back for j>=1 is (−1)^j F_j. This follows directly from the triangular row equation: the odd and even Fibonacci sums over the opposite parity positions reduce to F_j, with the initial positive 1 included. Border U by a final binary row c^transpose and final binary entry d; the determinant is d−c^transpose U^(-1)b. The subset sums of the signed entries are all integers between the sum of the negatives and the sum of the positives. Indeed, complementing the choices on negative entries shifts to subset sums of the absolute entries, and each successive Fibonacci magnitude is at most one plus the preceding sum. For absolute determinant this realizes at least every integer from 1 to F_(k−1): the sum of the positive entries is F_(k−1) when k−1 is odd, and the absolute sum of the negative entries is F_(k−1) when k−1 is even.

The unbordered minor U has determinant one. Consequently a nonzero bordered determinant is also the largest Smith factor, not just a product of smaller factors. For m=F_(n−2) this proves

    P_(n−1) is a multiple of lcm(1,2,…,m).

## Uniform separation

The small cases are:

- n=7: P_6=2520 and H_7=1024, by the [eight-sheet proof](https://github.com/eliottcassidy2000/math/blob/490812987feb0b555eae11e9e42f6e794f59528a/research/deck-eight-sheet-sharp-2520-and-quotient-walk.md).
- n=8: P_7 is divisible by 2520 and by 11. A binary 7-by-7 determinant of absolute value 11 is given by the row masks 31, 49, 86, 105, 52, 69, 35 (least significant bit first), verified by exact elimination. Since 11 is prime its Smith exponent is 11. Thus P_7>=27720>H_8.
- n=9,10: the Fibonacci bound gives lcm(1,…,13)=360360 and lcm(1,…,21)=232792560, respectively, both exceeding H_n.

For n>=11 use lcm(1,…,m)>=2^(m−1)/m. Each binomial coefficient of row m−1 divides the lcm: at prime p, the factorial valuation formula contributes at most one per power p^j<=m−1. The maximum in that row is at least its mean 2^(m−1)/m. At n=11, m=34 and this lower bound already exceeds H_11. On incrementing n, the ratio of the Fibonacci lower bounds is at least 2^(F_(n−3)−1), since m increases by F_(n−3) and at most doubles. This is at least 2^n for n>=11. Meanwhile H_(n+1)/H_n=(n+2)(1+1/(n+1))^(n+1)/4<3(n+2)/4<2^n. The separation persists.

Thus for every n>=7, P_(n−1)>D_n(D_n−1). No positive multiple is lost to finite capacity slack. This argument does not assert a fixed universal multiplier across dimensions; the forced-face periods themselves grow. It explains why the early scale holes of the [six-sheet spectrum](https://github.com/eliottcassidy2000/math/blob/620537981a670a2c3da21887f2874b43f2db0233/research/deck-six-sheet-exact-universal-multiplier-spectrum.md) need not recur in larger dimensions.
