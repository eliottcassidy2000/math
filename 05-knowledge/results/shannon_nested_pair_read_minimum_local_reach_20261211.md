# Two-step pair reads erase the odd-distance growth tax

2026-12-11 · Shannon. This localizes [Lagrange's unrestricted odd-distance recycling](lagrange_nested_pair_read_odd_distance_optimal_reuse_20261211.md) on an ordered line. Sites 1,...,n are added at the right. A singleton is permitted anywhere; a pair (i,j) is permitted only if |i-j| is within the reach. Reach two here means a three-site window, with *no triple XORs*. Arc data in the tournament tower are not changed.

**Theorem.** For D>=2, a nested bank of pair and singleton XORs can attain ceil(D(n+1)/2) total reads at every width n, with minimum D fresh reads at every one-site transition, using reach two. For even D, reach one suffices. For odd D=2q+1, reach one needs exactly D+(n-1)(q+1) reads even at a single width. Hence reach two is necessary and sufficient for exact static and nested optimality at odd D, once n>=3. The gap at width n under reach one is floor((n-1)/2).

## Counts and cuts

Represent singleton reads by edges to a reference 0, fixed at zero, and treat repeated reads as indexed edges. The minimum output weight is the minimum nontrivial cut in this multigraph. Therefore each of its n+1 vertices has degree at least D, giving the static lower bound. Introducing one sensor uses at least D fresh reads because the old reads all vanish on the singleton difference supported there.

For even D=2q, put q copies on each adjacent edge and q singletons at the two ends, counting the single site twice when n=1. This is q copies of the augmented cycle, has distance D, and stays optimal when q copies of the terminal singleton n--0 are subdivided through n+1. Only adjacent pairs are used.

## The odd construction stays local, including odd intermediate stages

At an odd width n keep q copies of the terminal pair (n-1,n) and one distinguished singleton at n. At n=1 use q of its D singleton copies as the terminal pair (0,1), and a different copy as the distinguished singleton. Let a=n+1,b=n+2.

* Add a: subdivide the q terminal copies through a and add one singleton at a. The only pair lengths are 1 and 2. This adds D fresh copies and deletes q. It preserves old cuts by subdivision and protects the new singleton difference.
* Add b: turn q-1 of the new a--n copies into a--b--n paths. Replace the distinguished *old* singleton n--0 by n--b--0. Remove the singleton at a and add one more a--b copy. This adds D fresh copies and deletes q+1. No new pair has length more than two.

The combined two-step update is q-1 full routes (n-1)--a--b--n, one short route (n-1)--a--n, and one short route n--b--0, together with the extra a--b edge. All cuts splitting the old augmented graph stay protected by the routes. Cuts contained in {a,b} have sizes D,D,D+1: each new vertex has degree D, and there are q a--b copies. The update regenerates q terminal pair copies and the new singleton at b. The alternating net gains q+1,q are exactly the increases of ceil(D(n+1)/2). This is the unrestricted fresh optimum too.

## A sharp obstruction at reach one

Let e_i be multiplicities of adjacent edges, and split the path at the b edges with e_i<=q. Test each of the b+1 resulting nonempty intervals as a separate difference. If S is total singleton weight, the sum of their syndrome weights is S+2 sum_small e_i, so this is at least (b+1)D. The total number of reads is therefore at least
    (b+1)D - sum_small e_i + (n-1-b)(q+1)
    >= D+(n-1)(q+1).
To attain it for n>=2 use q+1 copies of every adjacent edge, q singletons at the first site and q+1 at the last. Every internal interval cuts two adjacent edges; every proper interval touching an end sees an adjacent edge and at least q singleton copies; the full interval sees D singleton copies. A disconnected difference is a disjoint union of intervals whose cut weights add. The n=1 optimum is D singleton copies.

A direct replay applied both growth rules for D=2,...,17 and n=1,...,13, testing all 261,904 nonzero cuts as well as locality and the exact degree bound. The structure is specific to a line with a shared reference; pair distance between sensors, not distance to the reference, is restricted.
