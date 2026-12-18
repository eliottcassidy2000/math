# Six-name split Witt count: from exponent 15 to exponent 4

Combine the [split Euler rate and three-anchor count](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6095a0775759d4496688677dd542447aeefcc28b/sources/frobenius-witt-split-euler-cross-ratio-properness.md) with the [exact quartet height](https://github.com/eliottcassidy2000/math/blob/40d01fb1db28966da745ac934682be9635a59011/research/hardy-split-witt-quartet-cross-ratio-decay.md). The number of ordered rational six-name banks modulo PGL2(Q) with normalized split product R≥t is O_epsilon(t^(-4-epsilon)) for 0<t≤1. This is a counting upper bound only.

Let D=sum_p sum_C gamma(h_C) ell_C log p be the charged depth; the rate says log R=-D+O_g(1+D/log(2+D)). Let D4 be the product of |ab(a-b)| over all unordered quartets. For each anchor triple J let B_J be the product of the same factors over the quartets containing J. Every quartet appears in exactly four anchor banks, so
```
min_J log B_J ≤ [4/binom(g,3)] log D4 ≤ K_g D,
K_g = [4/binom(g,3)] max_h binom(h,2)binom(g-h,2)/gamma(h).
```
For g=6, the two ratios inside the maximum are 30 and 15, giving K_6=6. The anchor triple can depend on the bank: use a finite union over possible triples and normalize the selected named points to 0,1,infinity in name order. This retains injectivity in each branch. The product of the reduced triple norms of the remaining coordinates is exactly B_J.

Do not replace each triple norm by the square of its height when counting. The number of reduced rational z=a/b≠0,1 with |ab(a-b)|≤X is O(X^(2/3)). To see this, call the smallest absolute entry m and the largest H. The middle is at least H/2, so m≤(2X)^(1/3) and H≤sqrt(2X/m). Given m,H only a bounded number of signed triples are possible: the third absolute magnitude is H-m because the relation is a=(a-b)+b. Summing sqrt(2X/m) over m gives the claimed bound; discarding coprimality only enlarges the count. The single-coordinate power is attained up to constants by coprime positive a,b in boxes of side proportional to X^(1/3) with |a-b| also on that scale, though this does not give a lower bound for banks.

For k=g-3 coordinates, dyadic decomposition bounds the number with product of norms ≤Y by O_g(Y^(2/3)(1+log Y)^(k-1)). Indeed there are O_g((1+s)^(k-1)) ways the k dyadic exponents sum to s, and summing 2^(2s/3) is dominated by the last scales. Thus the finite union over anchor choices gives O_(g,epsilon)(t^(-2K_g/3-epsilon)). The six-name exponent is 4, down from 15 in the fixed-anchor height estimate. No claim of optimality, general gluing, or arithmetic lift is implied.
