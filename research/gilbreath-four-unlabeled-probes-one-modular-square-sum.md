# Four unlabeled launches need only one small modular square sum

[Littlewood's four-launch observer](https://github.com/eliottcassidy2000/math/blob/2edfda600dfcce24d0c51df26ff35a72a9cefe51/research/littlewood-gilbreath-four-distinct-unlabeled-full-probes.md) and [Erdős's characterization](https://github.com/eliottcassidy2000/math/blob/365dee173ccc48d0f06892f7d252b58b6835385e/research/erdos-gilbreath-four-unlabeled-fold-probes-sharp.md) use complete multisets. For the same four launches 1,2,3,5, **one scalar moment per depth suffices**, and on fronts with cap H it can be truncated to exactly ceil(log₂ H) nonconstant bits per depth. This is optimal information for fixed-length local readouts already on a one-cell front.

Let the incoming traveling heights be u₁,...,u₄, with sum S. The parity split is odd/odd, and stays so under any integer fold, so S is odd. If Q(x)=sum_i |u_i−x|² is the next square sum, then
```
Q(x)−Q(y)=2(x−y)(2(x+y)−S).
```
The second factor in parentheses is odd. Thus Q is injective on integer old heights and preserves the exact 2-adic distance up to a fixed factor of two. The observer need not receive the unlabeled multiset: after each old height has been recovered the incoming multiset for the next step is computed from the known launches and the recovered prefix.

At an online step, Q(x)−Q(0) is even and
```
z=(Q(x)−Q(0))/2=2x²−Sx.
```
For any r>=0 the polynomial z is a permutation modulo 2^r. Indeed, for any x,y the difference is (x−y) times an odd integer. Thus knowing z mod 2^r recovers x mod 2^r, one bit at a time; exactly one of the lifts x and x+2^j has the required next output bit. The raw sensor can report Q/2 rounded down modulo 2^r, since Q(0) is odd and Q(x) is odd throughout. With r=ceil(log₂ H), the interval 1..H has one representative for each allowable residue and x is decoded exactly. Nothing requires a weighted association of the four reported values. In the uncapped case, compute at most two quadratic candidates from the exact squared sum; at most one is integral. For nonnegative heights 0..H use r=ceil(log₂(H+1)).

## A missing time cannot be repaired just by adding launches

There is a separate obstruction to temporal robustness. For any finite bank of positive launches of maximum U, choose R>=U+7. Use four-cell blocks
```
(R,2,4,R−6)  or  (R,4,2,R−6).
```
Every trajectory starts the block at its original launch u, rises to R−u, then subtracts the two middle values and returns exactly to u after the last fold. The two alternatives differ in their outputs only at the second time of the block. Thus one erased time stamp can hide a switch even if all other reports give the *labeled* heights, all original parities are known, and the complete original histogram is supplied. Arbitrarily many disjoint switches compose because the block returns every labeled trajectory exactly. This obstruction uses a cap depending on the bank; it does not say an arbitrary predetermined small cap defeats all launch designs.

The [address/survival card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md), [across-fold seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/README.md), and [right-edge first-cooling tomography](https://github.com/eliottcassidy2000/math/blob/f9b6d97c34c6ba2027c9233e1ec2628fb0086367/research/gilbreath-first-cooling-right-edge-tomography.md) separate compression, erasures and admissible entrances. The square-sum observer is synthetic; an actual prime tape does not supply these simultaneous launches.
