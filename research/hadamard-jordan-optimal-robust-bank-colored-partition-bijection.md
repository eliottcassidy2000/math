# Count the partition AND its named optimal robust bank: exact colored-partition bijection

Combine [Weil's primitive disjoint intervals and bank factorization](https://github.com/eliottcassidy2000/math/blob/99c4146838e1f95ef1bc7e778d51b72cf8c7a63e/research/weil-jordan-disjoint-primitive-certificate-factorization.md) with [our gap-distance series](https://github.com/eliottcassidy2000/math/blob/73943674f47e75202e1cf2c628b4fbe3cd56cc05/research/hadamard-jordan-rank-distance-separated-certificate-all-gap-generating-series.md).

Let b>=2 be the required number of distinct physical ranks from every primitive interval; e.g. b=2t+e+1 for a fixed bank protecting t lies and e erasures (no physical reread). Count pairs (partition lambda, optimal b-fold bank) by mass n and certificate size d. The bank selects exactly b named ranks per primitive interval, total bd. Such a bank exists iff the minimum Hamming distance H from lambda to any valid rival is >=b. The inclusion-minimal elementary intervals are pairwise disjoint; their binomial choices multiply.

**For every b>=3**, the exact mass series for fixed d is

    F_{b,d}(q) = (1+q^(d+1)) q^((b+1)T_d)/(q;q)_d^(b+1),

where T_d=d(d+1)/2. This is a bijection to b+1 colored partitions of bounded part size, not merely a product manipulation.

Proof: H>=b implies distinct parts, no size 2,...,b, and successive gaps at least b+1. Ignore a possible initial 1 (it adds d+1 to mass under the earlier shift bijection). The d physical gaps from zero are g_i>=b+1; their primitive witness intervals have width g_i-1. Choosing b marked ranks in a width g_i-1 interval is in exact bijection with the b+1 nonnegative separator counts before, between and after marked ranks, summing g_i-1-b. Each separator unit raises the physical gap by one, hence raises total mass by d-i+1. These are b+1 independent color registers for each of the sizes 1..d. The minimal staircase costs (b+1)T_d. Restoring the optional shifted 1 does not alter widths, and transports the bank by the same translation. This establishes the series including actual named ranks in both directions.

In particular at b=3, optimal one-lie robust banks enumerate four-colored partitions of residual mass, bounded by d, with sharp base 4T_d. More generally the number of colors is one larger than the required number of physical measurements because the marks delimit one extra free separator. The exact combined series over d is sum_{d>=0}F_{b,d}(q), with F_{b,0}=1+q.

## b=2 retains the hard-core interaction

H>=2 allows isolated unit gaps as well as gaps>=3. An isolated unit gap produces a width2 spread, with exactly one two-mark bank. Other gaps produce width g-1 contraction intervals, and the same three-separator bijection as above. The initial gap (after optional 1 shift) is always long. Again index the d-1 interior gaps from right to left by i=1,...,d-1.

    F_{2,d}(q) =
      (1+q^(d+1)) q^(3T_d) P_(d-1)(q)/(q;q)_d^3,

    P_j = P_(j-1)+q^(-2j)(1-q^j)^3 P_(j-2),   P_(-1)=P_0=1.

Proof: the free three-color contribution of a long gap i is q^(3i)/(1-q^i)^3. Replacing it by unit gap i deletes those three separator registers, changing its factor to q^i; the ratio is precisely the displayed activity. Two adjacent replacements are forbidden. Thus the weighted path independence polynomial records exact bank pairs, not only the partition count. The smallest mass remains the alternating staircase; the difference in exponent of the denominator from the unweighted series is a literal extra two degrees of freedom per gap.

## Replay

Direct interval enumeration and binomial multiplication for b=2..7 and n<=60 checked 32,598 admitted partitions and 2,135 exact series coefficients (BigInt). For b=2 enumerate isolated gap choices independently of the direct primitive interval elimination; for b>=3 enumerate unrestricted colored residual mass by repeated integer partition convolution. All coefficients match.

## Three fresh archive mechanisms

* [Colored gate partition lattice](https://github.com/eliottcassidy2000/math/commit/483f030c46494e511ea6b8c484babaa783f2c6da) suggests identifying independently colored cells rather than treating a total rank as the whole state. Here colors are literal separator counts with a reversible encoding.
* [Colored cycle packing Burnside partition rule](https://github.com/eliottcassidy2000/math/commit/6e85ac32e58e41d8a84f62121d03547ebc7e4981) warns that forgetting marked cyclic positions changes a count. Named banks here are retained, so the product counts actual positions not isomorphism orbits.
* [Nonadaptive quartic palette budget via colored partitions](https://github.com/eliottcassidy2000/math/commit/a5a0da815596de191b4db52387863377504e71cc) provides a related finite information budget. The fourth color at b=3 now has the exact separator interpretation, rather than a coincidental fourth power.

This is target-specific fixed-bank enumeration under valid Jordan partitions, not a claim about global adaptive decision-tree complexity or the tournament count sequence A000568.
