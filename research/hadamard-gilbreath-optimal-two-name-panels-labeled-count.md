# Exact labeled count of optimal two-name unread panels

Fix a root label on n>=19 names and deletion probability 0<p<1. Using the [unread graph classification](https://github.com/eliottcassidy2000/math/blob/2c43cd50128df527bc521488f0149a59bce2e1e6/research/hadamard-gilbreath-two-name-all-optimal-unread-graphs.md), put H=n²−(1+2p)n+2p+p² and U=floor((H−4n+8+2p)/(2n−6−2p)). Then the number of optimal labeled panels is

    (n−1)!/4  sum_{a,b=0..2} [1/(a! b! L!)] sum_{t=L−U..U} binom(L,t),
    L=n−5−a−b,

with binom(L,t)=0 outside 0<=t<=L. Multiply by n if the root is not prescribed. This counts actual label assignments, not just the shapes.

Proof: order the two triangle partners and the two root-child centers. The four corresponding vertices get labels, and the remaining vertices are allocated to the four named leaf subsets of sizes a,b,t,L−t. Each graph has exactly four representations: two independent order choices. This stays true even when the sizes are equal. The bound on the larger root-child leaf count is equivalent to L−U<=t<=U. All other data are forced by the classification.

## Asymptotic

Set w=2U−n+10. Then the count is asymptotic, uniformly in 0<p<1, to

    w (n−1)! 2^(n−9) sqrt(2/(pi n)) / [16 (n−9)!].

Indeed a=b=2 gives L=n−9 and w central binomial terms. Their individual values are 2^L sqrt(2/(pi L))(1+O(1/n)), uniformly because the offsets from center are bounded. All other decorations together contribute O(1/n) relative to this term (lower degree of the falling factorial, with each binomial sum of comparable or smaller order). Thus a uniformly chosen labeled optimum has both triangle partners carrying two leaves with probability 1−O(1/n). Within that decoration the ordered admissible center occupancies become uniformly distributed to error O(1/n).

The identity U=floor(n/2−1+(2+2p+p²−pn)/(2n−6−2p)) gives w=7 for odd n, w=6 for even n except when pn<=2+2p+p², when w=8. To check the floors, the correction is strictly between −1/2 and 1/2 for n>=19: twice its numerator plus the denominator is 2(1−p)n−2+2p+2p² >0 (using n>=19), and twice its numerator is strictly smaller than the denominator. Equality at zero correction is included in the w=8 sector.

## Integer checkpoints (prescribed root)

- n=19, U=8: 213876851760.
- n=20, U=8: 652184984880.
- n=20, U=9: 718065279360.
- n=21, U=9: 2186296269300.

This counts measurement panels in the synthetic two-name inverse problem. It does not count prime-gap configurations.
