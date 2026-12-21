# Keeping sharp odd physical cost while compressing the query count

Extend [Euler's shared-label observation](https://github.com/eliottcassidy2000/math/blob/a962e4091820f1c12b9b541e85a6e030759c77cb/research/euler-gilbreath-odd-cost-reuse-label-coordinates.md) and the [million-depth sharp T-join compiler](https://github.com/eliottcassidy2000/math/blob/a6ca9008d019a5f4c85775cd405454f2199a6772/research/gilbreath-odd-distance-tjoin-sharp-dual-label-compiler-million-depth.md). We substantially shorten the extra label register without changing any edge cost, then handle the huge isolated-loop sector by an actual minimum-length distance-three code. The target is the formal signed integer wall, not prime-side height.

## 1. Compact contour labels

Use the same optimum T-join and same cyclic face order. Replace the earlier k-coordinate cycle of length 2k by a simple cycle of the same even length M in a cube of dimension ceil(log2 M). Existence is elementary: induct on dimension. If M fits in one halfcube, use it there. Otherwise take a full Hamilton cycle of the lower halfcube and a cycle of length M−2^(a−1) in the other half; align one edge by a cube automorphism and splice the two along that pair of edges. A remainder of two is implemented by replacing a lower edge by a three-edge detour through its two upper copies. M=2 is the two-endpoint degenerate contour. The full Hamilton cycle is the usual reflected binary Gray cycle.

This changes endpoint Hamming distances, so instead of taking a Hamming-shortest route use the actual contour segment between the endpoint indices as the base route. Write s for this segment length, m for bundle multiplicity and j for its 0/1 T-join membership. If m+j−s=2q>=2, we can use q extra steps on entry and q on exit. No arithmetic price changes. In the earlier certificate, the short direct and midpoint paths have actual contour lengths exactly their effective lengths; each midpoint path occupies a unique two-step segment. Thus compactification preserves the short-path matching without requiring a new search in the smaller base cube.

For long routes introduce a *marker coordinate* and shared scratch coordinates. Take the marker step and then q−1 steps of a reflected Gray path on ceil(log2 q) scratch coordinates, starting at zero. Traverse the base contour while scratch and marker are fixed; then retrace the scratch path and remove the marker. This has exactly s+2q=m+j unit steps. It is simple, because the entry and exit have distinct base labels and all intermediate base labels on the contour are distinct. If j=1, contract the first two unit steps to a double step (they flip different coordinates). Internal labels always have a marker active; for q=1 the first internal marker step may be removed, which still leaves the base contour's interior marked. Thus no unwanted collisions with the base or short midpoint routes.

A marker can be reused across any two long routes with disjoint closed contour intervals: their base labels are disjoint. Color the intervals greedily on the linear contour; reserve separate markers for those ending at the final copy of the initial face to avoid circular-endpoint aliases. The number of markers is at most maximum closed-interval overlap plus the number of reserved final intervals. Scratch coordinates can then be reused for every route. This gives a compact label bank while retaining exactly the same physical edge-length sum.

## 2. Verified budgets

Repeat the prior parity DP for the complete actual-prefix live-run graph, now checking effective lengths against the *contour* length rather than Hamming distance, and every short case against its assigned segment. The following are exact maxima over nontrivial components; bounded number of colors is a constructive upper bound, not a minimum.

| depth | maximum base faces | maximum markers bound | maximum q | compact label-bit upper bound |
|---|---:|---:|---:|---:|
|94|3|6|19|14|
|65536|81|6|1236|25|
|1048576|11097|9|196824|42|

At the largest depth all 63,260 positive-private routes have sufficient contour budget. All 634 direct paths have required contour length, and all 656 midpoint paths have separate two-step contour segments. There are zero short-segment collisions. This turns the largest prior private-register length (roughly two hundred thousand coordinates for one path) into at most 42 shared label bits. Pure parallel bundles have smaller compact Gray labels: a cycle of even length m, or m+1 with one skipped vertex for odd m. Each component retains its own face parity reads, but uses the same shared 42 tag rows, as Euler observed. Physical cost remains dL+tau for all tested odd d>=3.

## 3. The huge isolated-loop sector is a shortened Hamming code

At one wrong answer (d=3), L0 primal loops could be read by separate duplicated face pairs and shared tags, or by raw threefold copies. Neither minimizes query count at sharp physical cost.

Let k=L0. Choose minimal m such that n=k+m<=2^m−1 (equivalently n fits the distinct nonzero parity-check columns). Use the m-bit binary expansions of integers 1,...,n as parity-check columns. All basis columns 2^i occur when m is minimal (for k>0). For each nonbasis index x, choose one set bit b of x, and place generator 1 on the three positions x,b,x−b. These are a weight-three check-kernel vector since x XOR b XOR (x−b)=0. The generator vectors are independent, with distinct leading maximum indices x and only smaller other positions. There are exactly n−m=k of them, hence they span the shortened Hamming kernel. Every nonzero codeword has weight >=3 because the parity-check columns are nonzero and distinct.

This proves an exact simultaneous optimum for the isolated loop sector: k+m queries and physical cost 3k. The Hamming sphere bound 2^m>=n+1 proves the query lower bound for any code of size 2^k, and the visible single-coordinate differences prove the physical lower bound. No generic existence assumption about a weight-three generator is needed.

Combine this loop bank with the nonloop component face banks and their shared compact labels (separate blocks). Distance remains three and the sharp physical total remains 3L+tau. Let c be the number of nonloop components with at least one edge, and r be full integer rank; the total query upper bound is r+m+c+tagbits. Here components exclude isolated loops, but include pure parallel bundles.

| depth | rank r | loops k | minimal Hamming excess m | c | tagbits upper | total query upper |
|---|---:|---:|---:|---:|---:|---:|
|94|4448|4238|13|6|14|4481|
|65536|2147511142|2147319863|31|197|25|2147511395|
|1048576|549756268955|549752798854|40|1560|42|549756270597|

The final overhead 1,642 queries, versus rank 549,756,268,955, preserves the exact minimal physical cost 1,649,268,938,314. This is not yet the minimum query count among all banks achieving that cost. A simultaneous lower bound involving shared components may remain. In particular, do not collapse shared face parity reads without ensuring mixed-component two-face syndromes remain separated.
