# Exactly when one square label pays the entire two-slice stitch budget

The [three equality families](./square-sum-chord-infinite-optimal-two-slice-stitches.md) use the two squares a=k², b=(k+1)² on the board [k²−1], and retain every old edge. They repair the shortest possible splice with k new edges. Here we ask the converse: when can **all k new edges have the same square sum**?

For k≥10, put h=2k+1. Such a Hamilton path exists exactly when one of the following holds:

* h is a square;
* h+1 is a square and 3 does not divide h;
* h+2 is a square and 7 does not divide h.

In each such case the monochromatic splice is unique up to reversal. These are claims about a minimum-cost splice, not all Hamilton paths or all ways to repair the original family.

## Exhaustion by available physical ports

The [two-slice](./literal-radius-chord-two-slice-square-sum-stitch-floor.md) forest has k+1 components and hence k²−2−k old edges. A spanning path contains k²−2 edges, so using just k new ones forces it to retain every old edge. The available ports are exactly the h low labels 1,…,h and the single high label E, half of the even square among a,b; an isolated vertex can use two slots in general, but monochromatic edges are a matching since a vertex x has at most one partner S−x. For k≥10 we have E>2h. At least one stitch has two low ports, so its sum S≤2h; thus no stitch of that same sum can touch E.

A single sum S matches k pairs of distinct labels in [h] only when h≤S≤h+2. Indeed if S<h the participating labels lie in [1,S−1] of size ≤h−2=2k−1, not enough for 2k ports. If S>h+2, their interval is [S−h,h], again of size at most h−2. For the three remaining S, the k distinct pairs exhaust the nonfixed pairs of B(r)=S−r mod h, so there is no further choice.

## Exact connectedness and sharp repair cost

On the retained paths the physical involution is A(r)=a−r mod h, with the fixed low port paired to E. The composition is translation by S−a, whose cycles are the classes mod g=gcd(h,S−a). Folding by B pairs those classes except for one fixed class (g is odd). So the splice is a single path precisely when g=1. Using 4a≡1 mod h, the values of g are respectively 1, gcd(h,3), gcd(h,7), which proves the characterization.

If g>1 for a square S in this list, the initial splice has (g−1)/2 extra components, all cycles. Every repaired path must replace at least (g−1)/2 of the original stitches: each new edge joins at most two components of the old splice, and deleting edges cannot connect components. The [explicit endpoint repairs](./square-sum-chord-infinite-optimal-two-slice-stitches.md) spend exactly that many, one per cycle (one at g=3 and three at g=7). Hence their repair counts are sharp. In particular whenever h+1 or h+2 is square but fails its gcd test, at least two square labels are necessary in the new stitches of every optimal path; no different single square label can evade that obstruction. This is the difference between allowing more square-sum labels and merely reading more digits of the same one.
