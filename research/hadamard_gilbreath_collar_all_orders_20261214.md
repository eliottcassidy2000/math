# Every interaction order of the 18-port Gilbreath collar

The [third-order ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/7abb2cf9375862d57017cbc5339d88831effbf71/abstract-concepts/gilbreath-collar-interactions/third-order-singular-series.md) and [quartic sign reversal](https://github.com/eliottcassidy2000/math/commit/454ef4a92b7bfce5bffc3dff8ec6d20846db40cd) suggest testing whether positive connected interactions ever become a majority. **They do, precisely at orders 11, 12, and 13.** Then they fall back to a minority, and the sole order-18 interaction is negative. These are signs of pure Möbius terms, not signs of the total enlargement and not assertions about prime realizations.

For a subset A of k ports, let its connected interaction be the alternating sum of log singular series of H union B over B subset A, weighted by (-1)^(k-|B|). Positive therefore means that the multiplicative factor after removing all lower-order terms exceeds 1. No value vanishes, among all 262125 choices of k>=2.

| k | Positive | Negative |
|--:|--:|--:|
| 2 | 14 | 139 |
| 3 | 76 | 740 |
| 4 | 344 | 2716 |
| 5 | 1226 | 7342 |
| 6 | 3390 | 15174 |
| 7 | 7180 | 24644 |
| 8 | 12961 | 30797 |
| 9 | 18366 | 30254 |
| 10 | 19673 | 24085 |
| 11 | 16592 | 15232 |
| 12 | 10403 | 8161 |
| 13 | 4818 | 3750 |
| 14 | 1456 | 1604 |
| 15 | 347 | 469 |
| 16 | 53 | 100 |
| 17 | 4 | 14 |
| 18 | 0 | 1 |

## Compress by residue classes, not by order of measurement

Fix a prime p. Set m=p-|H mod p|. An old-residue port contributes zero by pairing masks with and without that port. Otherwise collapse the ports into their c occupied residue classes. For a class of size b, the empty selection has signed weight (-1)^b, and all its nonempty selections together have weight (-1)^(b+1), since their sum with the empty weight must be zero. Thus the prime contribution is (-1)^(k-c) times the c-th forward difference at zero of f(x)=log(m-x). This is strictly negative before the prefactor: its integral over the unit c-cube equals the integral of -(c-1)!/(m-x_1-...-x_c)^c. In particular the compression supplies not merely the sign but the full coefficient. Normalizing factors in the prime singular series are affine in the choice bits and cancel for k>=2.

For p>318, all offsets have distinct residues and m=p-32. The contribution is negative and identical for every choice of a fixed size k. For integer Y>=318, the absolute remaining logarithm is at most the sum over integers p>Y of (k-1)!/(p-32-k)^k, bounded by integration by (k-2)!/(Y-32-k)^(k-1). Hence the chart never needs prime-by-prime information beyond the diameter except for one common scalar per order. This is the same finite-information split as in the earlier marked tournament charts: the collisions are the marks, the generic positions use a single rule.

## Certificate

[Node.js replay, pinned](https://github.com/eliottcassidy2000/math/blob/9f346b0a580508b7f1636a2c333eb7941b2f5283/research/hadamard_gilbreath_collar_all_orders_20261214.cjs). No floating-point signs. For each integer n<=10000, write n=2^e u, 1<=u<2. Approximate log 2 and log u by fixed-point sums with scale 2^160, using the first 100 terms of 2 arctanh(t) and 0<=t<=1/3. Each floor loses <1 fixed-point unit and the omitted tail loses <1 more. Since e<=13 the 1616-unit bound per log integer is conservative. A forward difference of order c has coefficient l1 norm 2^c, so summing over the finite primes has error at most 1616*pi(Y)*2^k units. Add the one-sided negative tail bound above. Every interval excludes 0; orders 2, 3 and 4 independently reproduce the previous exact counts. The tested local conditions also check that the full port set is admissible.

The compression applies to any finite admissible core and collar of distinct integer offsets. It does not predict the unrestricted Gilbreath left wall.
