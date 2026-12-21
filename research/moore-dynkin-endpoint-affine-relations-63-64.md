# The 3/4, 8/9, 63/64 pairs are exact Moore endpoint gluing masses

Combine Euler's [two-distance ordinal endpoint dimensions](https://github.com/eliottcassidy2000/math/blob/ee8fb23803050a83d76bec8c29c3e4cf6bea4fd3/research/euler-moore-anchored-ordinal-two-distance-dimension.md), the [Moore star covariance](https://github.com/eliottcassidy2000/math/blob/1d4c78a239162bd81621d8ea7c688d8c719b2e43/research/moore-spanning-tree-degree-covariance-transfer-current.md), and the [dyadic affine tie budget](https://github.com/eliottcassidy2000/math/blob/72812cda8386b9c90fc09b0164628e09e69e5e8c/research/space-from-reason-exact-affine-rank-ceiling-tie-budget.md). The same two adjacent/nonadjacent pairs carry an exact primitive integral mass at the two endpoint embeddings, not just a shared numerical value.

For a diameter-two Moore graph of degree k with integral nontrivial adjacency eigenvalues r and -(r+1), we have k=r²+r+1 and n=k²+1. These include k=3,7 and conditional k=57, with r=1,2,7. Define W=1-perp and call the adjacency matrix A. In the nearer-neighbor endpoint embedding the ratio of squared distances (edge/nonedge) is r/(r+1) and the negative eigenspace E_-=ker(A+(r+1)I) is the affine relation kernel. In the farther-neighbor endpoint it is (r+1)/r and E_+=ker(A-rI) is the kernel. This follows directly from the centered Gram formula with nonedge squared distance 1:
    G=(I+(1-edge_distance²)A)/2 on W.

## Exact marked relation masses

For any distinct u,v define

    z_-(u,v) = (A-r I)(e_u-e_v),
    z_+(u,v) = (A+(r+1) I)(e_u-e_v).

These zero-sum integral vectors belong to the respective affine kernels. Each is primitive since the lists contain entries of modulus one from neighbors other than u,v and their possible common neighbor. Count their positive entries, with multiplicity, to obtain the exact mass S:

| Relation | adjacent u,v | nonadjacent u,v |
| -- | --: | --: |
| z_- | k+r | k+r-1 |
| z_+ | k+r-1 | k+r |

For adjacent vertices there are no shared neighbors, and k-1 neighbors on each side besides the other marked vertex. The marked-vertex coefficient magnitudes are r+1 in z_- and r in z_+. For nonadjacent vertices the unique common neighbor cancels; k-1 exclusive neighbors remain on each side, and the marked coefficients have magnitudes r and r+1, respectively. This gives the table with no search.

Consequently the concrete integer masses are

| Moore degree | r | two masses | nearer endpoint dimension | farther endpoint dimension |
| -- | --: | --: | --: | --: |
| 3 | 1 | 3,4 | 5 | 4 |
| 7 | 2 | 8,9 | 28 | 21 |
| 57 (conditional) | 7 | 63,64 | 1729 | 1520 |

The dimensions use trace A=0 and nontrivial multiplicities f_+ + f_-=k², r f_+ -(r+1) f_-=-k. These numerals were all already present in the archive's square-sum, Collatz and level-11 work; here the mass identity is an exact spectral mechanism, not an inference that the underlying structures are globally equivalent.

## Complete named endpoint certificate

Differences across adjacent pairs span W by connectivity. Differences across nonadjacent pairs do too, since the complement is connected (otherwise the graph contains a nontrivial complete join; a triangle-free girth-five regular graph of degree >=3 cannot be such a join). Each operator above maps W surjectively onto its displayed eigenspace. Thus for the closer endpoint choose a basis of E_- from z_- on nonadjacent pairs; for the farther endpoint choose a basis of E_+ from z_+ on adjacent pairs. All basis vectors achieve the smaller mass k+r-1. Each can be imposed with two depth-ceil(log₂(k+r-1)) dyadic lists, padded by the same filler, and a single permissible midpoint tie at one additional depth. The vectors have support on at least three labels, so participation is valid. These exact equality ties force the complete affine kernel. They are optimal in number among general rank-bound tie certificates, since the codimension lower bound is the dimension of that kernel. The resulting recipe does not require a metric coordinate chart of the unknown graph, only its exact adjacency and marked vertices.

At k=57 the nearer endpoint has 1520 such independent ties and the farther endpoint has 1729. Each uses direct dyadic depth 6 (mass63) plus one midpoint level. At degrees3 and7 the direct depths are respectively 2 and 3. We do not claim these are minimum achievable depths among all possible kernel relations; they are explicit uniform depth certificates for a minimal number of ties.

Thus the historical 8/9 pair has an exact interpretation in the degree-seven Moore graph: one extra coefficient is the named adjacency seam. The 63/64 pair would occur at degree57 regardless of which Moore graph existed, but its presence does not prove existence. This is a finite exact instance of recovering the same stabilized affine address across two different norm geometries.

## Positive-distance rank certificate with bounded common-reference height

Euler's [optimal r+1 positive-tie theorem](https://github.com/eliottcassidy2000/math/blob/4f5c2a99e3dcb70f0ae988f28962dca5a4e8065a/research/euler-space-from-reason-positive-ties-sharp.md) can be made explicitly low-height for these Moore kernels, without a large negative sum of an arbitrary basis.

Let d0 be the endpoint nullity and B one of A-rI or A+(r+1)I, with r the positive adjacency eigenvalue as above. Choose d0+1 vertices u_0,...,u_d0 whose images B e_u affinely span the image of B on W (translate to any marked vertex; the existence follows since all vertex differences span W). Take the cyclic list of relations z_j=B(e_(u_j)-e_(u_(j+1))) with indices cyclic. They span the kernel, their sum is identically zero in the integer coefficient register, and every one has mass at most k+r, no matter how the vertices are ordered. In particular the last relation is a single pair difference, not an arbitrary sum of large independently chosen lifts. This is the cyclic coherence version of the equality budget.

Each coefficient of any z_j has modulus at most r+1. Let H be the first power of two at least n(r+2). Choose a common full-share reference list C with integer numerators >=r+2 at denominator H, filling any surplus at one label. Then all variants C+z_j/H have strictly positive shares and are distinct from C; the same denominator H applies to every one. Choose a subject label P whose mark differs from C in the actual endpoint (there is such a label since distinct labels have distinct marks). Impose the d0+1 ties from P between C and C+z_j/H. They are all positive-distance ties at the endpoint and permissible by full support. In any Euclidean drawing the sum of their equations is

    0 = (2/H)<C-P, sum z_j> + (1/H²) sum ||z_j||²
      = (1/H²) sum ||z_j||²,

so each relation vanishes and the entire kernel is certified. By Euler's lower bound this is the minimum possible number of positive-distance ties. The same-frame depth is <=ceil(log₂(n(r+2))) (5,8,15 for degrees 3,7,57). In the conditional degree-57 case, this gives 1521 or 1730 positive-distance ties at depth at most 15, with one common reference, instead of having to store a large negative-sum relation. This is an upper depth bound, not a minimum-depth claim.
