# Third-moment prime-2 alias at the sharp width ten

The [second-moment width-six alias](https://github.com/eliottcassidy2000/math/blob/9fccbaef15c694d647267af1f976ca0041818163/research/riemann-gilbreath-second-moment-prime-2-alias.md) has this sharp successor. The two increasing rows
```
2 3 5 7 11 29 113 541 811 821
2 3 5 7 11 31 107 547 809 821
```
preserve the span, moments 1,2,3 of the gaps, every comparison sign (including ties), and all parities in the absolute-difference triangle. Their apices are 1 and 3. All displayed values are prime, but both rows skip primes after the first five. Width ten is necessary even without primality if the first two entries and final entry are pinned and top parities match.

The gap moments, using the first gap index 0, are (819,5048,31712,201956) in both cases. The top change is (0,0,0,0,0,2,−6,6,−2,0), so its gap change is a fourth finite difference and annihilates all four moment readings. Direct absolute-difference replay verified signs and parity at every cell. The right edges (including the common top terminal) are
```
821 10 260 102  84 8 126 74 30 1
821 12 250  72 114 8 138 42 90 3
```
Every listed prime was trial-divided through its square root. To find the example, keep the first five primes literal, vary the four shifted positions, reject any comparison mismatch on each newly exposed right edge, and generate the final-entry candidates by taking signed preimages under the absolute folds of the first row. The recorded witness was the 423rd tested prime terminal in that search, not a minimal-height claim.

## Parity obstruction for any moment order

Let n be width, m≥1 the highest fixed gap moment (with span fixed too), and δ_j half the even top changes with labels j=0,…,n−1. Discrete summation by parts and the fixed endpoints say exactly that ∑δ_j j^k=0 for 0≤k<m. Indeed for the k-th gap moment the coefficient on an interior δ_j is proportional to (j−1)^k−j^k, of degree k−1 with nonzero leading term. Since the first two and the final top entries are pinned, write ∑δ_j X^j=X²Q(X), deg Q≤n−4. The moment conditions make Q divisible by (X−1)^m in Z[X] (use successive derivatives at 1, or falling factorials). Thus the allowed stencils are integral combinations of translates X^j(X−1)^m for 2≤j≤n−2−m. This makes explicit the consecutive-pin case of the [fixed-span lattice method](https://github.com/eliottcassidy2000/math/blob/61cfe08a7986d92fa91e2019559278d8066ec798/research/littlewood-gilbreath-moment-pins-exact-lattice-criterion.md).

On any common comparison sheet the apex is a signed integral linear form whose coefficients reduce modulo 2 to the Pascal row binom(n−1,i). Pairing it with one translated stencil modulo 2 gives binom(n−1+m,j+m) by Vandermonde. If all those binomial values are even, the apex change is divisible by 4 for **every** common signed sheet. When n=m+4, there is just one stencil; the coefficient binom(2m+3,m+2) is odd iff (m+1)&(m+2)=0, or m=2^k−2. This explains the arithmetic difference between moment orders 2 and 3 at their first dimensionally possible widths.

For m=3 and n≤6 there is no nonzero stencil. At widths 7,8,9 the relevant binomial upper indices are 9,10,11, and their respective lower-index lists are {5}, {5,6}, {5,6,7}; all are even coefficients. Hence widths below ten cannot give apices 1 and 3. Width ten has the odd coefficient binom(12,8), realized by j=5, exactly the signed stencil in the two actual prime rows above.

The [fixed-label observer distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md) and [fixed-moment atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md) help separate this lattice obstruction from the prime realization step. The example realizes the former on an all-prime row, not a run of consecutive primes and not a counterexample to Gilbreath.
