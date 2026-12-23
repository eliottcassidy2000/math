# First nonuniform SCC centroid in regular tournaments is a four-vertex diamond flow

Ordered session 139/223; manifest 000098-sum-of-permutations-indifferentiable, pinned crypto-notes a9d52cd52f439085d5bcb306a8c318cd258878e9 (manifest only). Independent tournament harmonic analysis following 097. Here use unit weights on all subsets and distribute each subset's unit equally among the top SCC of its induced tournament. Let x^(j)_v be the contribution at v from subsets of size j.

For a regular tournament n=2r+1, j=1,2,3 centroids are uniform. At j=3 the number of cyclic triangles through v is r²-C(r,2)=r(r+1)/2: count arcs from the r outneighbors to the r inneighbors using their equal scores. Thus x^(3)_v=C(r,2)+r(r+1)/6, independent of v.

## Exact fourth-degree formula
Define B_v = cyclic triangles in the inneighborhood of v (v is sink of a top-cycle diamond).
Define A_v = top-cycle diamonds in which v lies in the cyclic triple rather than at the sink. Then
x^(4)_v = C(n-1,3)/4 + (A_v-3B_v)/12.
Proof: quadruples containing v with a Condorcet source number C(r,3)+r C(r-1,2)=4 C(r,3), of which precisely C(r,3) have v as source. Those contribute exactly C(r,3) at v. Remaining nonstrong quadruples are exactly a 3-cycle dominating a sink, counted by A_v+B_v, and contribute A_v/3. All other quadruples are strongly connected and contribute one quarter. Substitution gives the identity.

The deviation is exactly the divergence of a named 3→1 diamond flow: each diamond contributes +1 on its cycle vertices, -3 on its sink, in units of 1/12. Total divergence zero. This is a structural harmonic correction invisible to every score and cyclic-triangle centroid. It vanishes on vertex-transitive tournaments, but also on every doubly regular tournament (DRT): each inneighborhood is regular because common-inneighbor counts are constant. The cyclic-triangle-through-a-vertex count within all those neighborhoods is the same c, giving A_v=r c and B_v=r c/3.

## Sharp first size
For n<=5 regular, r<=2 so A=B=0. At n=7 take adjacency rows (1 means arc from row to column):
0110100
0000111
0101010
1100010
0011001
1000101
1011000
Every row/column sum is3 and opposite offdiagonal entries complement. Direct cyclic-triple+common-sink enumeration gives
B=(1,1,1,0,1,0,0),
A=(3,1,1,2,1,2,2),
A-3B=(0,-2,-2,2,-2,2,2).
Thus fourth centroids already differ by 1/3 between named vertices despite identical scores and third centroids. This is the first possible odd regular size of a nonuniform fourth centroid. The finite certificate can be checked by enumerating each unordered cyclic triple and marking every vertex beaten by all three.

Three historical roots: prior maximum-diamond and signed Gram moment work, odd tournament score versus circulation projections on tetrahedra, and the degree2→degree3 3+1 tetrahedral structure. The SCC allocation makes the tetrahedron correction an exact divergence, not just a numerical echo. It is a restricted family result, not an unrestricted metagraph classification.
