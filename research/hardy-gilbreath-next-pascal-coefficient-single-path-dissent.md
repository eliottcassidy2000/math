# Only the two boundary paths can dissent alone in a thick signed Pascal rectangle

In the [free-sign Gilbreath model](https://github.com/eliottcassidy2000/math/blob/599f88df34ecd76e72c553ea0d4421953f5cb8a4/research/littlewood-gilbreath-signed-pascal-sharp-coefficient-probability.md), absolute values are replaced by prescribed comparison signs. The apex coefficient of top site a at depth n has M=binom(n,a) monotone contributions in its path rectangle, with a steps in one direction and b=n−a in the other. Each contribution is the product of independent fair signs at visited comparison vertices, with a fixed direction phase common to all M paths. The endpoint is excluded.

**Next-largest coefficient.** If a,b≥2, the coefficient has magnitude M−2 with probability exactly 2·2^(−ab). This is twice the probability of magnitude M. The unique dissenting route can only be one of the two boundary routes: all a steps then all b steps, or vice versa. If min(a,b)=1, the M path signs themselves are jointly independent and the signed coefficient is the sum of M independent fair signs (up to the common phase). In particular the ratio of next-largest to largest magnitude probabilities is M for M≥3, and 1 for M=2. A zero side has only one path.

## Proof

A unit diamond rooted at (x,y) compares two paths differing only by swapping the next two unlike steps. The product of their signs is the product of the two internal comparison signs of that diamond, independent of the common prefix and suffix. There are

    binom(x+y,x) · binom(a+b−x−y−2,a−x−1)

disjoint pairs of paths that use this diamond: choose any shared prefix to (x,y) and any shared suffix from (x+1,y+1). A negative diamond creates an opposition in **every** one of these disjoint pairs.

If there is just one dissenting path, every diamond obtained from an adjacent unlike swap on it is negative. The displayed count must therefore be one. With a,b≥2 this requires a prefix moving only along an axis and a suffix moving only along one of the two far edges, leaving exactly the two possible roots (a−1,0) and (0,b−1). These roots are incomparable in the product order, so one path cannot contain both. Nor can two distinct swaps on a single path have the same root. Thus the dissenter has exactly one swap position, hence exactly one change of direction.

Each of the two boundary paths can indeed dissent: its off-diagonal corner vertex is visited by that path alone, so flipping just that vertex on an all-positive rectangle gives the required pattern. The map from vertex signs to all path signs is a group homomorphism of sign cubes. Every attainable path sign pattern has the same number of preimages. There are two unanimous patterns and four one-dissent patterns (two dissenters times two majority signs). Their probability ratio is exactly two; the unanimous probability is the cited 2^(−ab). Parity of a sum of M signs rules out any intermediate absolute value.

For the thin case a=1, consecutive routes in the list indexed by where the single horizontal step occurs differ at the b diamonds rooted at (0,y), y=0,…,b−1. Their sign ratios are products of disjoint pairs of internal vertices (one pair per comparison layer), hence jointly independent. The sign at the common initial vertex gives a further independent overall phase. This yields all M=b+1 independent path signs. The case b=1 is symmetric.

## Replay and scope

Enumerated all 881,576 sign assignments on the 14 rectangles with 1≤a≤b≤8 and at most 19 marked vertices. Each route is a vertex bitmask; its dissent mark is the parity of its intersection with the negative vertex set. Counted minority populations 0 and 1 and checked the ratio in every rectangle. For the 3-by-4 rectangle the counts were 128 and 256 out of 524,288 sign sheets.

This counts freely chosen strict comparison signs, not their frequency at prime gaps. It sharpens the extreme coefficient picture for the [primes-away-from-two two-gap witness](https://github.com/eliottcassidy2000/math/blob/88348fbd687c547b76cfe71632f4f9e8fd7eb5fc/research/littlewood-gilbreath-strict-signed-prime-window-two-hole-alias.md), without bounding its prime analogue. A next exact test is to classify two dissenting paths by permitting diamonds with pair count two.
