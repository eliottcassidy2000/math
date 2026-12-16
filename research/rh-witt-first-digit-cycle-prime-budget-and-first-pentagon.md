# Sharp first-digit prime budgets for Witt conflict cycles

At a common degree cutoff D and precision one at each selected prime, named taps i,j conflict at p precisely when i+j≤D and p divides both. The common graph is the union across primes on a selected tap bank. The [two-prime result](https://github.com/eliottcassidy2000/math/blob/fdd78d27b01e64b096295cc1d84502e1444828a3/research/rh-witt-two-prime-perfect-at-first-digit-sharp-pentagon.md) proves perfection, and the [three-prime example](https://github.com/eliottcassidy2000/math/blob/604e440293c39848ea2d3c8d8464f03d27221b39/research/littlewood-rh-witt-rail-local-global-chromatic-obstruction.md) gives a pentagon. Fixing precision one, the exact prime budget for C_n, n≥4, is ceil(n/2). The first possible pentagon, even if the primes are unrestricted, already occurs at cutoff 20.

## A local star forces the vertex-cover lower bound

If the common graph is triangle-free, each prime contributes only a star or no edges. Indeed, if two edges at one prime have disjoint endpoints, the smallest of the four degrees can be joined to both endpoints of the other edge: both sums are no larger than the sum of that other edge. All three share that prime, producing a triangle. Pairwise intersecting edges in a triangle-free simple graph have a common center: take two edges sharing a center, and any edge missing the center must join their opposite endpoints, making a triangle.

Choose one center for each nonempty prime. The centers cover every edge of the common graph, giving minimum prime count at least the vertex cover number. For C_n that number is ceil(n/2), since no tap covers more than two edges, and alternating cover vertices attain the bound.

## Exact construction for both cycle parities

In C_n, number taps 0,…,n−1 around the cycle, and give each even vertex one separate prime. For even n these primes support the star centered at that vertex with its two neighbors. For odd n=2m+1 the edge between the last center 2m and the first center 0 belongs only to the star centered at 0. The star centered at 2m has the one leaf 2m−1; all other stars use both neighbors. For each prime require divisibility exactly at the center and leaves of its chosen star, by using residues 0 and 1 at the selected primes. Observe that divisibility alone would also create an unwanted leaf–leaf edge.

Let P be the product of the selected primes. Put B=nP and D=24B. Choose taps in the following intervals, which are deliberately wider than one complete CRT period:

- All ordinary centers: [3B,4B).
- All ordinary leaves: [13B,14B).
- Odd cycles only: place center 2m in [8B,9B), and leaf 1 in [18B,19B), instead of their ordinary intervals.

Every interval contains n representatives of every prescribed residue class modulo P, so choose distinct taps. Ordinary center-to-leaf sums, including the higher leaf 1, are below D. The exceptional center 2m also joins its ordinary leaf 2m−1, and its sum with center 0 is below D. Two ordinary heavy leaves cannot join. The only nominal star with a light leaf is the star of 0, whose leaves 2m and 1 have sum at least 26B>D. Thus each local graph is exactly its intended star and the common graph is the specified cycle. Every local rail count is two; the common count is two for even cycles and three for odd cycles. The same ordinary light/heavy construction works for any triangle-free graph with an independent minimum vertex cover, by putting one prime on each center and its neighbors. This in particular gives sharp prime budget min(s,t) for K_(s,t).

## First pentagon: 20, and no smaller one at any primes

Below 20 no prime ≥7 can create an edge, since its first two distinct positive multiples already sum to at least 21. The only possible 5-edge is 5–10, a pendant edge because tap 5 is divisible by neither 2 nor 3. The remaining two-prime graph has no chordless odd cycle by the two-prime theorem. At D=20 take

    3 — 6 — 10 — 5 — 15 — 3

with edge primes 3,2,5,5,3 respectively; the added edge is exactly 5–15. The one unwanted local leaf pair with common prime is 6–15 at 3, but its sum is 21. The 2-local graph has one edge; the 3- and 5-local graphs are two-edge stars. Thus this improves the earlier cutoff-100 selected witness for precision one, and is a different question from the cutoff-15 pentagon with an extra dyadic digit. The result prices common routing on a finite selected tap bank, not an RH criterion.
