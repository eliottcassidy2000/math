# Skew Hadamard doubling produces tight 3-to-b DRT cuts

Ordered session 146/223; manifest 000105-six-round-luby-rackoff-bound (manifest only), pinned crypto-notes a9d52cd52f439085d5bcb306a8c318cd258878e9. Independent tournament and Hadamard algebra, answering 104's question of non-singleton equality cuts.

Suppose H is a normalized skew Hadamard matrix of order N, H+H^T=2I, HH^T=NI; first row all +1 and first column -1 below the diagonal. The induced signed tournament on nonzero indices is DRT of size m=N-1 (standard block multiplication gives its skew adjacency row-sum 0 and Gram mI-J).

Define
D(H)=[[H,H],[-H^T,H^T]].
Direct block multiplication proves D(H)D(H)^T=2NI and D(H)+D(H)^T=2I; it is still normalized. Thus it gives DRT of order n=2N-1.

**Theorem.** For every original nonzero index i, the three indices i,N,N+i in D(H) form a directed triangle A. Its entire common outneighbor set is the original outneighbor set B of i among the nonzero indices of H, lying in the first block. Hence |B|=(N-2)/2=b, and
|A||B|=3b=n-3-b,
an exact non-singleton equality cut of 104 (non-singleton on both shores when b>=3).

Proof: the three pair entries are H[i,0]=-1, H[i,0]=-1, H[i,i]=+1, giving a cycle. For a first-block index j≠0,i, the three arcs to j have signs H[i,j], -H[j,0]=+1, -H[j,i]=H[i,j]. Thus all three beat j iff i beat j in H. For second-block index N+j≠N,N+i, the row N has entry H[j,0]=-1, preventing a common win. This gives exactly B. The equality equation follows n=2N-1=4b+3. No external Hadamard existence assumption is needed beyond the supplied H.

Starting from a Paley DRT at q=31, double twice to reach n127: the second doubling gives 3→31 with k=93, whereas 104 established that the Paley tournament at the same size127 has no such non-singleton cut. So this furnishes a concrete structural difference between two DRTs with identical pairwise skew Gram, regular scores, and high-level SCC centroids. Likewise q=3,7,11,19 produce doubled-twice sizes15,31,47,79, with marked 3→q tight cuts.

Three roots: prior 27/127 Paley field-vs-cyclic distinction, skew conference/Hadamard tournament tilings, and the ternary 3+1 tetrahedron seam versus degree-two/three Moore geometry. The construction realizes an exact equality design that Gram data alone cannot select. It is not a classification of all DRTs or an application to cryptographic primitives.
