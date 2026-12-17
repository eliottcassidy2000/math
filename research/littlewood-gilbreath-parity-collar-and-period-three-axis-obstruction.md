# You can stop the prime-wall parity rectangle early, but row charges are not path charges

The [parity-geodesic cap certificate](https://github.com/eliottcassidy2000/math/blob/6866e23434888eb88b6c91e46bf79406a430ab32/research/littlewood-gilbreath-rectangle-parity-geodesic-cap.md) assigns each cell the envelope max(U_A−s_B,U_B−s_A), where s is exact parity. [Bott's exact collar](https://github.com/eliottcassidy2000/math/blob/7c7442cfa301fd51a8d09fb422c8659e8054284a/research/gilbreath-exact-collars-zero-width-cost-binary-rectangles.md) enters a binary rectangle from the other direction using a few exact future integer states. The parity envelope can stop early across the old-edge direction without knowing any such states.

## Actual compressed witness

Once the complete row of carried upper bounds is binary and all remaining old-edge drives are binary, the rest of the rectangle is binary by induction. At 299,993 with 10,000 new gaps through 427,957, the last nonbinary old-edge drive is at zero-based depth 3. With future half-gap bits as the only opposite-boundary detail, the first top-down cuts from which the entire rectangle is binary are:

| Uniform half-gap cap supplied | Number of old-edge rows processed before the binary entrance |
|---:|---:|
| 7 | 10,339 |
| 16 | 10,653 |
| 56 (genuine raw cap) | 11,379 |
| 64 | 11,504 |
| 128 | 12,620 |
| 256 | 13,672 |
| 512 | 15,757 |
| 1,024 | 19,063 |
| 2,048 | 24,189 |

The old edge has 25,995 rows. These are exact first cuts for this envelope and caps, not for all possible cooling arguments. The essential replay is the earlier certificate loop with one extra test: at each completed row OR the retained upper bounds; stop when the OR is below two and the last hot old-edge position is past. I generated the future starting bits by Pascal XOR; the exact future heights are not required. This gives a single rectangle certified even with a uniform full-gap cap 4,096 at those same bits.

## Why a bound on monochromatic axial runs is not sufficient

Let f have period 3 with f(0)=0 and f(1)=f(2)=1. On the coordinate grid set s(i,j)=f(i−j). Then s(i,j)=s(i−1,j) XOR s(i,j−1), because each f(k) is XOR of its two neighbors. Along every row or column, a monochromatic run has length at most two. But start where i−j is 1 mod 3 and alternately increment i and j. The successive differences stay in residues 1 and 2, so the entire directed path stays odd and pays **zero** parity flips. The two boundary bit sequences really generate this field, by the local recurrence. One can even keep the left boundary truly binary in the envelope and assign large caps only to the odd top sites. On a sufficiently wide rectangle, the indicated path propagates that odd cap with zero charge. This is not an actual-prime counterexample or an assertion that the cap is jointly realizable as true integer heights.

One exact consequence of the XOR update is that an odd terminal has a **unique** all-odd path back to one of the two boundaries: at each odd cell precisely one parent is odd. So a certified odd terminal necessarily traces to a cool boundary if using this envelope; proving rows and columns look well mixed does not identify that boundary. The right replacement target is to control where these named paths enter and, for paths that change parity, their minimum charge. An aspect ratio can matter: in the period-three example a zero-charge odd path needs the two move directions in near balance.

## Why the all-odd path has an exact fair-bit benchmark

In an absolute-difference triangle, each cell parity is a Pascal linear form in the base gap bits, with coefficient one on both extrema of its supporting interval. Follow any fixed backward path: at each step one endpoint of that interval disappears. The parity forms on the path are linearly independent. To see it, inspect the endpoint removed on the first move; it occurs in the first form and none of the subsequent forms. Remove that form and repeat.

Therefore for an iid fair base, conditional on an odd terminal, any specified sequence of r backward moves has probability 2^(−r) of being its all-odd ancestry. Indeed the event is exactly that all r+1 forms on that path equal one, and such ancestry is unique. With vertical distance L and horizontal distance j to the two boundaries, the probability that this odd ancestor reaches the top before the left is exactly P(Bin(L+j−1,1/2)≥L). This is a precise synthetic benchmark, not an assumption about the prime bits. An arithmetic transfer needs control of the named Pascal path parities at varying depths, and bounding the all-odd paths does not alone bound paths with several allowed parity changes.

## A sufficient arithmetic estimate: rare low-change named paths

The same independence argument applies to a fixed backward path with r edges: its r parity changes are independent fair bits (the map from its r+1 parities to the first parity and r changes is invertible). For a uniform cap H≥2, a path that can leave a nonbinary endpoint must have at most H−2 changes.

Suppose the left boundary is binary below row B, and both boundaries have cap H. From a terminal at (L,j), put A=L−B. Every candidate bad path must first reach row B before hitting the left boundary strictly below B; truncate the path at that first hit. It takes A vertical steps and k horizontal steps for some 0≤k<j. The sum of 2^(−(A+k)) over such move sequences is P(Bin(A+j−1,1/2)≥A), the ordinary fair first-hit probability. The number of allowed low-change words for each path is at most
```
Q_H(L+D) = Σ_(s=0)^(H−2) binom(L+D,s)
```
when all terminals have j≤D. Thus on the boundary-cap event, failure of *any* of the D terminals under the fair input is contained in an event of unconditional probability at most
```
D · Q_H(L+D) · exp(−(A−D+1)^2/[2(A+D−1)])     (A≥D).
```
Here the first-hit weight handles the exponential number of candidate paths, and Hoeffding bounds its binomial tail. No independence *between paths* is invoked; there are strong overlaps. In particular the bound is exponentially small when B=o(L), D≤(1−c)L for fixed c>0, and H=O(log² L). It is not a conditional probability statement after fixing or filtering the boundaries.

For actual primes a sufficient replacement is an averaged or uniform upper bound for **low-change words on these named Pascal paths**. For example, if the proportion of anchors realizing each particular change word of a candidate r-step path is at most 2^(−r+ηL), uniformly in the path and word, then the same union bound on the proportion of failed wall blocks acquires a factor 2^(ηL). A fixed positive aspect-ratio slack absorbs sufficiently small η. The required observable is thus explicit and stronger than short consecutive mod-4 frequencies or separate run caps on rows and columns. No such average estimate on prime anchors is asserted; even an average would not by itself guarantee every anchor.

The certificate is finite and does not force a binary entrance at arbitrarily large prime anchors.
