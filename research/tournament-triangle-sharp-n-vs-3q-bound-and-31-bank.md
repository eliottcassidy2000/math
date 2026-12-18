# Triangle puncturing: the sharp large-board threshold and the 31-label boundary bank

This sharpens the [omission-degree criterion](https://github.com/eliottcassidy2000/math/blob/0bcb6ac9e8b9cc0ae950002a535797328cf6106c/research/weil-tournament-triangle-omission-degree-for-mixed-fault-distance.md) from n≥3q+3 to **n≥3q+1 for every n≥31**, and gives a matching obstruction when n≤3q (provided n−2−q>0). The reads concern the triangle parity of edge flips modulo cut reversal.

More precisely, for n≥31, q≥0 and target d=n−2−q>0, the property "every omission bank of edge omission degree at most q keeps distance at least d" holds exactly when n>3q. In that range an individual bank keeps this distance iff its edge omission degree is at most q, since a one-edge difference supplies the necessary test.

## Use a globally minimal switching representative

Fix a nonzero switching class. Choose the representative graph with the fewest edges r over all cuts, not only cuts isolating a marked vertex. Its maximum degree is at most D=floor((n−1)/2), since switching just one vertex changes its degree d_v to n−1−d_v. Every anchor still supplies a representative, so the full triangle weight w satisfies w≥nr/3.

Let A be its number of adjacent edge pairs. Counting triangle support incidences gives w≥r(n−2)−2A. At most qr active omissions can meet the r support edges. Hence the surviving integer weight is at least ceil(r(n−3q)/3), and at least r(n−2−q)−2A. In particular r≤d is handled by A≤binom(r,2), since r(n−q−r−1)−d=(r−1)(d−r).

For n≥146, the remaining range is handled analytically. If r≥2n the averaging bound already suffices: for n−3q=1, d=(2n−5)/3; for n−3q≥2 the bound exceeds n. If d<r<2n, write
     
     sum_v d_v² = sum_{ij edge} (d_i+d_j)
                 ≤ rD + sum_{ij edge} min(d_i,d_j)
                 ≤ rD + r sqrt(2r).
     
The last step is Cauchy–Schwarz, since sum over edges of d_i d_j is no larger than ((sum_v d_v)²)/2 = 2r². Since 2A=sum_v d_v²−2r, the surviving weight is at least
     
     r(n−q−D−sqrt(2r)) ≥ r((n+5)/6−2sqrt(n)) ≥ r > d.
     
The last inequality of coefficients follows from n−1≥12sqrt(n) for all n≥146.

## Exact finite fence: 31 through 145

An upper bound U(r,D) for A uses a maximum-degree vertex of degree u. Its incident edges contribute binom(u,2) adjacent pairs internally, and meet at most min(2(r−u),u(u−1)) remaining pairs, since each of its u neighbors has at most u−1 remaining edges. The residual graph has r−u edges and maximum degree at most u. Set U(0,D)=0, U(r,0)=−∞ for r>0, and take the minimum of binom(r,2), r(D−1), and

     max_{1≤u≤min(D,r)}
       [binom(u,2) + min(2(r−u),u(u−1)) + U(r−u,u)].

The [integer replay](https://github.com/eliottcassidy2000/math/blob/31515bf67a9c4e7a20b471d7ab6fbd5919f926ff/research/tournament-triangle-sharp-n-vs-3q-bound-replay.js) verifies r(n−2−q)−2U(r,D)≥d for every 31≤n≤145, 3q<n, and r(n−3q)≤3(d−1). The other r values already pass from the integer averaging bound. This is an exact check of 34,892 integer parameters, not a sample of switching classes.

For the lower side, partition the labels into three nonempty shores A,B,C of size at most q and put the switching difference on the complete bipartite edges A–B. Precisely the triangles meeting all three shores are active. Omit exactly these triangles. Each edge is in at most q omissions yet zero active reports survive. At n=3q this exhibits the sharp failure right against the new threshold.

## Exact capacity at the new 31-label boundary

The replay gives 23 pairwise-disjoint cyclic Steiner triple systems on Z/31 by listing five orbit representatives per system. In each listed system the undirected differences of the five triples exhaust 1,…,15: translating covers each pair once. All translated triples across the entire list are distinct. This extends the [six multiplicative-power systems](https://github.com/eliottcassidy2000/math/blob/7aeaca0eada3c2d1d612dbb426d68b57402643ba/research/littlewood-tournament-31-six-disjoint-power-steiner-banks.md) into a cyclic family of a different type; no claim of maximum number of disjoint cyclic systems is made.

Omit the first ten such systems. That deletes 1,550 triangles, ten on every edge. Therefore **2,945 distinct triangle reports give distance 19**, optimal because `3 omissions≤10·binom(31,2)`. This works at n=3q+1, outside the old criterion. In fact the same list gives the exact read count 4,495−155q at distance 29−q for every 0≤q≤10.

For terminology and a distinct literature direction, see the paper [Decomposing triples into cyclic designs](https://www.sciencedirect.com/science/article/pii/S0012365X0900421X). No large-set existence result is needed for the listed certificate. The switching class here is a finite gluing comparison; this does not construct arithmetic Frobenius or solve the prime-gap wall.
