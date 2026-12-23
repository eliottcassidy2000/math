# Doubly regular tournaments sharpen the SCC cutoff to one half

Ordered session 145/223; manifest 000104-six-round-feistel-ideal-cipher (manifest only), pinned crypto-notes a9d52cd52f439085d5bcb306a8c318cd258878e9. Independent graph harmonic analysis extending 101's regular 2/3 threshold and recent diamond centroid work.

Let T be a doubly regular tournament (DRT) of order n=4t+3, S its signed skew adjacency (S_ij=+1 if i beats j). Then S1=0 and S S^T=nI-J, by the common-neighbor count t. For disjoint nonempty A,B with every arc A→B, write a,b and k=n-a-b.

**Sharp cut inequality:** ab<=k.
Proof: project x=1_A and y=1_B onto 1^perp, giving x',y'. We have x'^T S y'=ab. Since x'^T S x'=0, subtract from y' its projection onto x'. Cauchy and S S^T=nI on 1^perp give
(ab)^2 <= n*(||x'||²||y'||²-<x',y'>²) = ab*k.
(The Gram determinant equals ab*k/n by direct substitution.) Divide by ab.

Consequently any nonstrong induced j-subset has a cut obeying j-1<=ab<=n-j, so j<=(n+1)/2. The bound is sharp for every DRT: any vertex together with all its outneighbors is such a subset.

## Equality geometry in the cut product
If ab=k, Cauchy equality forces S1_B in span{1_A,1_B,1_U}; its values are b on A,0 on B,-1 on U by skew symmetry and zero sum. Similarly S1_A is 0 on A,-a on B,+1 on U. Subtracting from S1=0 gives S1_U=0 on U. Thus all three induced parts are regular, with each u∈U beating exactly (a+1)/2 of A and (b-1)/2 of B. In particular a,b odd and n+1=(a+1)(b+1). The singleton bounds are one endpoint of this exact rectangular design identity.

## All high SCC centroids are uniform
For j>(n+1)/2 every j-subset is strong. At j=(n+1)/2, necessarily ab=j-1=k, so one cut part is singleton. Thus every nonstrong subset has a Condorcet source or a Condorcet sink. Sources globally cancel in the centroid by 102. The sink-containing subsets are exactly vertices with their full inneighborhoods, which are internally regular in a DRT and hence strong; no such set with size>=3 also has a source. Their corrections cancel: each vertex is a sink once and belongs to the top block r=(n-1)/2 times, with equal total mass. For n=3, j=2 direct regular scores give the same conclusion. Thus every DRT has flat top-SCC centroid at every j>=(n+1)/2 (strictly stronger than the general regular 2/3 threshold).

## The 127 echo
For n127 equality a*b=k permits odd pairs (1,63),(3,31),(7,15) up to swap. In the Paley tournament mod127, exhaustive residue-neighborhood intersection gives maximum common outneighbors of any triple 18 (translate first vertex to0, scan pairs). This excludes (3,31). A branch search through subsets of size<=7 retaining only intersections with >=15 common outneighbors visits 1 singleton,126 pairs,4788 triples, and no quadruple, ruling out (7,15). Hence only singleton equality cuts exist there. Conversely in a DRT n27, n+1=28 already permits only singleton sizes. These are exact finite/product consequences, not an existence classification of DRT equality cuts in general.

Three roots: Paley 27/127 field registers, old Moore graph spectral mixing, and tournament score/Gram versus named cut symmetry. The skew rotation on 1^perp supplies a stronger area inequality than naive Cauchy, giving a literal sharp half-cut geometry.
