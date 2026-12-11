# Exponentially many disjoint physical +2 switches at every large tournament order

The [unbounded port alphabet](https://github.com/eliottcassidy2000/math/commit/84637d6d541ecd89dae1200e882c9ac0e6a28ec1) can control the unsigned count as well as preserve the gap. For every N≥50 there are at least
```
2^floor((N−50)/12)
```
pairwise disjoint count pairs {H,H+2} on strong N-vertex tournaments, all given by the same ten-vertex seed and the same literal reversal 01. This is exponential fixed-order packing, not full coverage of an interval or a proof of Chan–Pak.

## The unsigned read has exactly four prefix bins

Keep the five old port widths equal to one and use each new prefix vertex once. As in the earlier theorem, type A beats only singleton 3, and B beats 0,1,3 among the fixed singletons 0,1,3,4,8. Along the transitive chain leave the old ports at the end. On the lower board, take any of the 120 orders of the five fixed singletons; insert an ascending old-port subsequence in each of the six gaps, using every old port exactly once. A prefix subsequence can be inserted before the old ports of a gap. If none is inserted, use the usual boundary arcs. If some is inserted, forbid gaps leaving 3, and when there is no old port forbid gaps ending at 4 or 8. For any remaining gap, if starting after 0 or 1 it requires first letter A, and if ending at 0 or 1 with no old ports it requires last letter B. This gives four formal nonempty prefix polynomials V,P,Q,R: unrestricted, first A, last B, and both.

By the finite replay the lower-board read is a 36-term polynomial in V,P,Q,R, with nonnegative integer coefficients. The sums of coefficients by total degree 0,1,2,3,4 are respectively
```
3129, 14559, 25404, 19638, 5664.
```
There are no higher degrees. Of the degree-four coefficient weight, 2832 belongs to monomials with one first-A bin (P or R), and 2832 to monomials with two. All factors of a monomial are distinguishable physical gaps. The count for a particular prefix word is the coefficient containing every position exactly once, i.e. the number of ways to assign its positions to these labelled bins with the required first and last letters. Each bin must be nonempty.

## A sparse binary code in the leading height

Write the prefix word as w followed by s copies of B, with |w|=d. Independently send each of its d+s positions to one of four labelled bins with probability 1/4. Let P_f(w) be the probability the first assigned letter in each of f specified bins is A within w, for f=1,2. An unstarted such bin cannot be rescued in the B suffix. When every bin sees at least one suffix B, all nonemptiness and last-letter requirements are automatic. The chance some bin misses the suffix is at most 4(3/4)^s. Contributions of degrees at most three are bounded by the total coefficient weight times 3^(d+s). Therefore, uniformly for all words,
```
H(wB^s)/4^(d+s)
=2832[P_1(w)+P_2(w)] + error,
|error| ≤ 91050(3/4)^s.
```
For P₁ the probability that position i is the first letter placed in that distinguished bin is (1/4)(3/4)^(i−1). Thus changing that position B→A increases P₁ by that amount, independent of the other bits. P₂ is monotone in the set of A positions, and changing position i alters it by at most twice that amount by union bound over its two first-letter bins. In particular P₁+P₂ has a positive effect at position i of at least (1/4)(3/4)^(i−1) and at most three times that, with all other positions fixed.

For r bits take d=6r and let just positions 1,7,…,6r−5 choose A or B; all other positions are B. Compare any two words at the first position i where they differ. Every later possible change has total effect bounded by the coefficient at i times 3ρ/(1−ρ), with ρ=(3/4)^6<2/11, so this is less than two thirds of the initial effect. The leading normalized heights therefore differ by at least 236(3/4)^d. Take s=d+40+j for any j in {0,…,11}. The combined error in two counts is <2·91050(3/4)^40 (3/4)^d<3(3/4)^d. The height order follows the coded bits (A at the first differing position gives the higher count), and the absolute separation is far greater than two. This proves the stated pairwise-disjoint packing at N=10+d+s and covers every N≥50, with r=floor((N−50)/12). The case r=0 simply uses one pair.

The code uses information that the signed repair does not read: the first visits of the unsigned bins. Thus the same construction gives both a literal stationary repair and exponentially many absolute centers, although the centers still grow too sparsely to conclude universal selection.
