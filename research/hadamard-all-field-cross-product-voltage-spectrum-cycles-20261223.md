# All-field cross-product voltage extension of the Fano entropy metagraph

Extends the [exact binary 7x8 voltage spectrum](https://github.com/eliottcassidy2000/math/commit/3663391454a4600a06008730d66bf627a4ead506) and the peer's Fano-cap square rule. This is a canonical vector-field graph analogue, NOT a claim that it already comes from maximum entropy panels for q>2.

For any finite field F_q, V=F_q³ with fixed volume form and cross product. Vertices (a,x), a in V minus {0}, x in V. Join distinct base a,b by x' = x+a×b. Undirected because b×a=−a×b, regular of degree q³−2. Choices retain actual vectors (not only projective lines); q2 is exactly the entropy base 56 graph after identifying normals with direction planes. Translation by x is a regular deck group. Triangle voltage (a−c)×(b−c) attains every vector (for arbitrary independent differences choose c outside 0,−u,−v), hence graph connected.

## Complete Fourier spectrum at every q
On deck characters psi(chi dot x), chi=0 gives K_(q³−1): q³−2 once and −1 multiplicity q³−2. For chi nonzero include temporary base a=0 and form Hermitian matrix M(a,b)=psi(chi dot (a×b)) including loops. Orthogonality gives M²(a,c)=q³ 1[a−c in span chi]. Thus M²=q⁴ P where P averages over each coset of span chi, rank q². M annihilates the complement, eigen ±q², trace q³, hence multiplicities m_+=(q²+q)/2, m_-=(q²−q)/2, m_0=q³−q². The diagonal spectral projector weights at omitted a=0 are
 w_+=(q+1)/(2q²), w_-=(q-1)/(2q²), w_0=1-1/q,
 since diag P=1/q, diag M=1. Actual signed adjacency is principal deletion of M-I. Cofactor resolvent identity shows its characteristic polynomial equals full polynomial times w_+/(x+1-q²)+w_-/(x+1+q²)+w_0/(x+1). Therefore for every nontrivial chi the spectrum is
 q²−1 : m_+−1;
 −q²−1 : m_-−1;
 −1 : m_0−1;
 roots of x²+3x+2-q³(q−1)=0 : one each.
Repeat this block q³−1 times. At q2 this recovers 6^1, -1^27, 3^14, ((-3±sqrt33)/2)^7 exactly. All-field order q³(q³−1); no guessed numerical generalization.

Spanning tree formula by eigenvalues: put Q=q³−1. Nontrivial-block Laplacian determinant is
 D=(q³-q²-1)^(m_+−1) (q³+q²-1)^(m_-−1) Q^(m_0−1) * q³(q³-q),
 since product for the quadratic pair at degree q³−2 equals q³(q³-q). Thus tau = Q^(q³−2) D^Q / (q³ Q). At q2 yields 2^25 3^21 7^26 as already proved.

## Exact triangle and square selectors
Triangle lifts closed iff its three distinct base vectors are affinely collinear, because voltage (a−c)×(b−c)=0. Count q³*(q²+q+1)*[(q²−1) binom(q,3)+binom(q−1,3)] (number of directions times full parallel lines not through zero plus punctured origin line). At q2 no triangles.

Square voltage a×b+b×c+c×d+d×a=(a−c)×(b−d). It closes iff its opposite diagonals are parallel. At q2 this is XOR of all four base normals zero, exactly a Fano cap excluding origin, giving peer's168 squares. For general q put N=q²+q+1 and P=(q²−1)binom(q,2)+binom(q−1,2), pairs of nonzero points along a given direction. Unordered distinct diagonal pairs must have no common endpoint; count C(P,2) minus sum of overlapping pairs. Each vertex outside origin line has pair degree q−1, each nonzero vertex on origin line degree q−2. Exact number of lifted simple 4-cycles is
 q³ N [binom(P,2)−(q³−q)binom(q−1,2)−(q−1)binom(q−2,2)].
Every base 4-cycle determines unique pair of diagonals; no multiplicity factor omitted. At q2 formula=8*7*3=168. Counts of arbitrary lifted cycles with repeated base labels could be handled separately; for simple triangles or squares, repeated base positions would force immediate backtracking by matchings, hence cannot occur.

Roots: [Cayley augmentation margins](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cayley-product-margins-to-abelianization.md), [abelian Frobenius character paths](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/abelian-frobenius-character-path-gluing.md), [cyclic projective seams](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-frobenius-marks-and-integral-projective-seams.md). The field-general structure deliberately retains the vector normal rather than imposing a projective scalar quotient with nonexistent canonical orientation.
