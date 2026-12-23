# Exact fifth-centroid convolution on doubly regular tournaments

Ordered session 151/223; pinned crypto-notes manifest directory 000110 (manifest only). Independent graph harmonic analysis following 109 and 098.

For DRT T on n=4t+3, r=(n-1)/2, every inneighborhood I_w is a regular r-tournament. Write Δ_j(v)=x^(j)_v-C(n-1,j-1)/j for the top-SCC centroid defect. When every nonstrong j-subset has a source or sink, there is an exact recursion
Δ_j(v)=sum_{w:v→w} Δ_{j-1}^{I_w}(v).
This is especially useful at j=5, since any tournament on five vertices that is not strong must have a source or a sink (otherwise the first and last SCCs each have at least3 vertices).

## Source/sink overlap proof
All source corrections sum to zero separately in any regular T (102). For a sink w, its j-subsets are {w}∪R, R⊂I_w. Their actual contributions at v sum to the displayed convolution plus the uniform local means. Those means sum to exactly the global baseline for sink-containing subsets, using r C(r-1,j-2)=(j-1)C(r,j-1). It remains to remove double counting of subsets having both a source and a sink. For a DRT, each source→sink arc has exactly t intervening vertices beaten by source and beating sink. At fixed v the number of overlap subsets with v as source, and as sink, is each r C(t,j-2). As an internal vertex, the number of transitive source→v→sink triples is r(r-1)/2=rt (count between its out/inneighborhoods, subtract the cyclic triangles). Thus its internal multiplicity is rt C(t-1,j-3)=r(j-2)C(t,j-2). Every vertex has identical total membership and identical actual source mass, so the overlap's total correction is zero. This proves the recursion (j=2 direct).

## Fifth degree = one extra sink applied to a diamond divergence
By 098,
12 Δ_5(v) = sum_{w:v→w}(A_v^(I_w)-3B_v^(I_w)).
Equivalently sum the named tetrahedral divergence (+1,+1,+1,-3) over every top-cycle diamond weighted by the number of common outneighbors of all four vertices. This is a genuine rooted five-vertex extension operator. Pairwise Gram alone controls none of those marked common-outneighbor weights.

Exact finite calculation on normalized Hadamard doubles of Paley q:
q     n=2q+1   12Δ_5 on plus copies, distinguished o, minus copies
7     15       +6,0,-6
11    23       -10,0,+10
19    39       +36,0,-36
23    47       -22,0,+22
31    63       -120,0,+120
Each value is constant across that region in these examples. Reproduction: for each sink w enumerate cyclic triples in I_w and their common sinks inside I_w, add +1 on each triple member and -3 on its internal sink. Sum over w. Ordinary Paley tournaments themselves have all centroid levels uniform by vertex transitivity, so the doubled fields exhibit a sharply named asymmetry despite DRT Gram equality and fourth-centroid uniformity.

Three roots: prime field Paley masks, double-cover named partner vs quotient mode, and the 3+1 tetrahedron/pentagon extension correspondence. No assertion of a general closed formula for all Hadamard doubles yet; the exact convolution is all-order for every DRT at j5.
