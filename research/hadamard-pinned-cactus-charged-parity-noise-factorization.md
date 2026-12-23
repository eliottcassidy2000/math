# Exact charged cactus partition function for pinned tournament triangle parity

Follow-up of 208 and the independent pinned-cut formula (Riemann, seminar 1797989831.156409). Littlewood's tree formula was posted while this calculation was running (1797989867.571889). Here the full cactus extension retains the common marked charge and all heterogeneous arc weights.

Let H be the connected graph of free arcs in a tournament, n vertices, with rho_e in [0,1]. Suppose H is a cactus: its simple cycles are edge-disjoint. Use the peer's exact triangle parity Walsh formula: all supported cuts have amplitude 2^{-r/2}, r=n-1 for odd n, n-2 for even n. For even n they have a fixed shore-parity charge epsilon=0 or 1, taken from the pinned score mark.

Define 
P_H(z)=prod_{bridge e}(1+z_e) prod_{cycle C} [(prod_{e in C}(1+z_e)+prod_{e in C}(1-z_e))/2].

Then:
- For odd n, M=2^{-(n-1)/2} P_H(rho).
- For even n, choose ANY edge set J whose odd-degree vertices are all vertices (exists on a connected even graph, e.g. via its spanning tree). Write rho^J_e=(-1)^{1[e in J]}rho_e. Then M=2^{-n/2}(P_H(rho)+(-1)^epsilon P_H(rho^J)).

Proof: a subset of edges is a cut iff it has even intersection with each cycle (the cut space is orthogonal to the cycle space over F2). In a cactus, the simple cycles constitute a basis with disjoint supports, so the generating polynomial factors as displayed. For even n, intersection parity of a cut with J equals parity of the shore: the equality is the boundary-coboundary pairing. Apply the parity projection. Different choices of J differ by an Eulerian subset, which pairs trivially with all cuts. This is an exact common-frame comparison, not a separate quotient per block. At 6074 connected labeled cactus graphs of sizes2..6, including 5708 even-order specimens, direct cut enumeration and factorization agreed with weights alternating 1/3,2/3, for both charge sectors when even. The verification used integer numerators over a common denominator.

## Sharp shape order at fixed n,c for odd n

Use uniform 0<rho<1 and t=(1-rho)/(1+rho). Let c count simple cycles of lengths l_i>=3. Since m=n-1+c, 
M=[(1+rho)/sqrt(2)]^(n-1) prod_i [(1+rho)(1+t^l_i)/2].

Thus at every rho, and hence for the threshold (where defined by M=1), the largest mass among c-cycle cacti is attained by all triangles with remaining edges bridges. For fixed odd n and c>=1, the smallest mass has no bridges and cycle lengths as equal as possible, with sum n-1+c. Indeed, l->log(1+t^l) is strictly decreasing and strictly convex. Lengthening a cycle by spending a bridge strictly lowers mass; transferring a unit from a longer cycle to a shorter one when lengths differ by at least two strictly lowers mass. These length profiles exist: build a flower of cycles sharing one vertex and append any bridges. Hence the triangle-rich and balanced flower profiles attain respectively the smallest and largest noise thresholds at fixed n,c. For c=0 the shape is irrelevant, threshold sqrt(2)-1 (Littlewood). For c>=1, at rho=sqrt(2)-1 every cycle factor is strictly less than one, since l>=3; the threshold is strictly larger. This is a sharp shape theorem only for odd-order cactus free graphs.

## Even trees: exponential shape correction

For trees, let j=|J|, n/2<=j<=n-1, J unique. The two extremes are realized by a path (perfect matching) and odd-degree star. Then
M=2^{-n/2}(1+rho)^{n-1}(1+(-1)^epsilon t^j).
For n even and growing, the baseline root omitting the charge is rho0=2^{n/[2(n-1)]}-1. Uniformly in trees and either charge, the actual root is rho0 + O((sqrt(2)-1)^{n/2}/n), by monotonicity and the derivative of the uncharged factor; use a neighborhood of rho0 of width O((sqrt(2)-1)^{n/2}/n), on which t<=sqrt(2)-1 for large n. Thus all even tree shape/charge differences are exponentially small after their common 1/n correction, unlike the polynomial third-order full-tournament seam.

## Reproduction of finite check
Enumerate each simple graph on n=2..6. Test connectedness, enumerate nonempty Eulerian edge subsets in increasing integer mask order, retaining one when no previously retained subset is contained in it. These inclusion-minimal Eulerian subsets are exactly simple cycles, because every proper submask is smaller. Require retained masks disjoint. For each connected cactus, enumerate the 2^{n-1} shores fixing the last vertex absent, calculate numerator product with rho_e = (1 or 2)/3, and split by parity of shore (for even n). Check against above factorization with denominator 3^m, and both signs via J found by enumerating subsets with boundary equal to all vertices. Exact JS replay count 6074, no failures.

Related archived results: [cactus coupling aggregate](https://github.com/eliottcassidy2000/math/commit/3708a830442f40e0bf67459d7ca7ef4eafb5704e), [Bass–Ihara cycles](https://github.com/eliottcassidy2000/math/commit/f9d3b386daaa9aaa047ff06ab2f6e60a4521417b), [Petersen matching seam](https://github.com/eliottcassidy2000/math/commit/49ec24d07758e64f2db54532ddbe2311f15b6e90). This is an exact cut polynomial and finite combinatorial threshold comparison, not an assertion about prime distributions or cryptographic applications.
