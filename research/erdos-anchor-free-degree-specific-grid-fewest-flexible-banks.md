# Degree-specific pair erasures: exact best grid and fewest flexible degrees

In the anchor-free all-but-one comparison LP, let \(k\ge3\) be the number of sites, \(D+1\) the number of degrees and channels, \(A=J-I\) the site incidence, and \(u\) the half-quota vector after clearing the input denominators. Write \(U=\sum u_d\), coprime to \(D\). Assume all-half is strictly positive in the channel coordinates and the common site dual is strictly positive. Use narrow prime banks with original scaled channel masses greater than \(2D+1\), as in [the one-pair construction](https://github.com/eliottcassidy2000/math/blob/3ac65d88c60d8345ea210e221a9e64ecd8a6e1c3/research/erdos-anchor-free-smith-denominator-one-pair-erasure.md#exact-denominator-on-the-four-site-face). Each degree may keep a different pair graph, but each must preserve the old fractional value.

Let \(g=\gcd(D,k)\). For \(k\ge4\) the **best possible common denominator is \(D/g\)**. A flexible degree means that at the chosen optimum at least one site load at that degree differs from its half quota. The exact minimum number of flexible degrees to attain the best grid is:

| Condition | Minimum |
|---|---:|
| \(g=1\) | 0 |
| \(k\) even, \(g=2\) | 1 |
| \(k\) even, \(g>2\) | 2 |
| \(k\) odd, \(g>1\), \(k/g\ge3\) | 2 |
| \(k=g\ge7\) odd | 3 |
| \(k=g=5\) | 4 |

At \(k=3\), the grid cannot improve for any \(D\), even when \(3\mid D\). This is a result about comparison certificates, not about integer starts.

## Global lower bound and reduction to pair routing

Each retained graph must have a fractional perfect matching by [the degree-specific criterion](https://github.com/eliottcassidy2000/math/blob/ccfbf7db0abf6e7be432462de26d8e4937f89c80/research/erdos935-pair-erasure-strict-hall-denominator-criterion.md). On its positive support the load deviations are negatives across each edge, so their total over sites is zero. Thus the total summed load across all sites and degrees is \(kU\). On a common denominator-\(q\) grid, \(D\mid qkU\), since \(A\) multiplies the sum of channel coefficients by \(D\). This forces \(q\) to be a multiple of \(D/g\).

For any given optimum, at a degree consider the positive matching edges on the vertices whose load deviations are nonzero. All these edges join opposite signs, so they form a bipartite graph with a fractional perfect matching and hence an ordinary perfect matching by Hall. Along each matched edge, that degree's signed deviation is an equal-and-opposite transfer. At odd \(k\), any such temporary matching leaves an odd number of vertices untouched, at least three: the untouched vertices carry the rest of the fractional matching, and one isolated vertex cannot carry it. This applies regardless of how many edges the original degree graph offers.

Superimpose the temporary transfer matchings over degrees. In any connected component \(C\) of their union the total load deviation is zero, so \(D\mid q\,|C|U\). At \(q=D/g\) every transfer component has size divisible by \(g\). This extends the [matching routing criterion](https://github.com/eliottcassidy2000/math/blob/bde9d5d260dd900ec5f4735010c08c6d7668b45c/research/gauss-erdos-degree-specific-pair-erasure-integral-repair.md) from prescribed perfect matchings to a necessary test for arbitrary degree graphs.

Conversely we can specify transfer matchings first. For each degree, keep just its chosen edges plus an odd cycle on any unused vertices when their number is odd and at least three. If the matching is perfect no other edges are required; unused degrees can keep the complete graph. Each of these graphs has a fractional perfect matching. When every component of the chosen union has size divisible by \(g\), solve the residue demands \(-qU\bmod D\) at the vertices by routing along a spanning tree per component. The demand sum there is zero modulo \(D\). Each oriented tree edge needs only a representative of magnitude less than \(D\), yielding transfers on that degree's matching edges divided by \(q\). The load sums at every site are now divisible by \(D\) after multiplication by \(q\), so \(A^{-1}=J/D-I\) gives the required grid. The bound on the original masses keeps all the recovered channels positive: each individual load deviation has magnitude less than \(D/q\), and applying \(A^{-1}\) changes any channel by less than \((2D+1)/q\). All matching and odd-cycle constraints are tight, so the old objective is retained.

## Minimal constructions

A single flexible degree can only connect disjoint pairs, ruling it out if \(g>2\). If \(k\) is even and \(g=2\), use one full matching. If \(k\) is even and \(g>2\), use two alternating perfect matchings on an even \(k\)-cycle; their union is connected and \(g\mid k\).

If \(k\) is odd and \(k/g\ge3\), split the sites into three odd blocks of sizes \(g,g,k-2g\). In each block lay out a path and alternate the two degree labels. Each label leaves one vertex per block, hence three unused vertices total; complete the comparison graph for that label by a triangle on those three vertices. Two flexible degrees suffice, and one cannot work because the required component size \(g\) is at least three.

If \(k=g\) is odd, the transfer union must be connected. Two matchings have at most \(k-3\) edges in total, so at least three degrees are needed. For odd \(k\ge7\), label the \(k-1\) edges of a spanning path by repeating three labels; each label occurs at most \(\lceil(k-1)/3\rceil\le(k-3)/2\) times. Each set is a matching with at least three unused vertices. For \(k=5\) each degree supplies at most one edge, so four labels are necessary and suffice on a five-vertex path. These constructions fit the available \(D+1\) degrees. For \(k=3\) no transfer matching can have any edge while leaving at least three unused vertices, so the old grid is forced.

The common-graph obstruction sees at most factor two because all degrees then share a single sign partition. With degree-specific edges the union may route around that partition, but conservation over each component still strictly limits the available integer repair.

## Fewest distinct retained pair graphs

For \(g>1\), the same table gives the minimum number of **distinct pair graphs**, even if a graph can be reused in arbitrarily many degrees. To prove necessity, sum all load deviations in degrees that use one particular graph. The aggregate still has nonnegative pair sums and is tight on every edge of a fixed fractional perfect matching of that graph. The temporary bipartite matching argument applies to the aggregate, so each distinct bank contributes at most one matching of transfers to the component-count argument. Summing the aggregate transfers still accounts for every site's total deviation. For sufficiency, use the table's constructions, and give each unused degree any one of the retained graphs with zero deviation. For \(g=1\) just one graph suffices.

In particular at the sharp site count \(k=D\), two distinct banks suffice for even \(D\ge4\), but do not suffice for odd \(D\ge5\). If at most two distinct banks are required and \(D\ge3\) is odd, the least site count for complete clearing is \(2D\): \(D\mid k\), \(k=D\) fails, and the even \(2D\)-cycle gives the two alternating banks. This answers the distinct-bank question independently of the separate constraint of minimizing total deleted or retained comparisons.
