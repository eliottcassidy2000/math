# The exact adaptive one-lie budget at every fixed group width beyond the small cores

Let c sign components be read by projective groups of size at most r. For every r>=5 put m=ceil(2c/r). If either m>=r+1 or m>=8, the exact worst-case adaptive one-lie budget is m+1. In particular this holds for every fixed width for all sufficiently large c. Widths three and four had already been covered for every c by cubic and square-cycle cores. This note is about grouped reports, not raw coefficient queries.

The lower bound is the truthful-prefix argument: the first m-1 reports of any putative m-report scheme would have to detect each singleton flip twice, or the final answer could be explained by both orientations using at most one lie. That requires 2c incidences before the last report.

## Simple cores when m>=r+1

Use the standard cycle-power cut values: the k-th power of the cycle on m>=2k+1 vertices has edge connectivity 2k and restricted edge connectivity 4k-2 for k>=2 (see Yokota, pp. 162–164, https://projecteuclid.org/journals/sut-journal-of-mathematics/volume-54/issue-2/Edge-connectivity-and-restricted-edge-connectivity-of-cartesian-product-of/10.55937/sut/1547570578.pdf). These imply that every cut with at least two vertices on each side has size >=4k-2: if either induced side is disconnected, the boundary of its two components is already >=4k; otherwise deleting the cut is a restricted cut.

For r even, start with the r/2 power and delete (rm-2c)/2 arbitrary edges. The minimum degree remains at least three, maximum degree r, and all nontrivial cuts stay larger than r by the displayed bound. For r odd start with the (r-1)/2 power, and add exactly c-m(r-1)/2 edges of an antipodal matching. This count is between zero and floor(m/2), by the definition of m and m>=r+1. For odd m use the near-antipodal matching i to i+floor(m/2), for 0<=i<floor(m/2). These edges are outside the power graph. Its nontrivial cut size is already at least 2r-4>r, so adding the matching cannot hurt. In either case the simple-core syndrome lemma of the quadruple proof gives at most one repair report.

## Parallel cores when 8<=m<=r

Write c=ell binom(m,2)+h with 0<=h<binom(m,2); here ell>=1. Use ell copies of K_m and a nearly regular simple h-edge graph on the same vertices. Such a graph always exists: minimize the sum of squared degrees at fixed h; if two degrees differ by at least two, transfer an edge to a nonneighbor of the lower-degree vertex and decrease the sum. Let R=ceil(2c/m)<=r. Then degrees differ by at most one, min degree at least max(ell(m-1),R-1), and max multiplicity at most ell+1.

Every nontrivial cut has size >R. For a side of size two or three use the lower bound s(R-1)-(ell+1)s(s-1); it is >R since R>=ell(m-1), except possibly m=8,ell=1,R=7, where the graph is simply K8 and the claim is direct. For 4<=s<=m/2 the complete-graph copies alone give at least 4ell(m-4)>(ell+1)(m-1)>=R. Also the minimum degree exceeds twice the maximum multiplicity.

The syndrome lemma works with these multiplicities. If two candidate errors at different report vertices differ by a cut, its size is at most R, so it must be a full star. If centered elsewhere it meets the two candidate stars in at most twice the maximum multiplicity, strictly smaller than its degree. If centered at one candidate vertex it gets at most half its degree there plus one bundle from the other vertex, again strictly smaller. The only surviving ambiguity is that the two error sets are identical and contained in the parallel bundle between the two report vertices. Deleting that bundle leaves the graph connected (no cut is as small as the bundle). All signs outside the bundle are then determined coherently, and one final grouped probe of the bundle plus a clean anchor fits within r. Errors at the same report differ only by its own star gauge, as before.

This proves the stated range with an explicit construction; the residual cases m<=7 and m<=r are not all classified here. The key is to compare a fault against nontrivial cuts at the actual maximum degree R rather than against the nominal capacity r.
