# Degree-two conference trades: hidden four-cycle packing forces extra support

Session 086, pinned [source heading only](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000086-impagliazzo-rudich-one-quantum-party/README.md); independent combinatorial investigation.

Let S,S' be conference Seidel matrices of order n=4k+1 as in session 085. Orient the complement so there are no wholly changed vertices. Assume every changed vertex has exactly TWO changed edges. Let t be the support size. Then either
* t≥(3n+3)/4, or
* t=2m with m even, and d=m−1−k satisfies d²≥(m−2)/2.

In the second case t≥2k+2+2 ceil(sqrt((k−1)/2)), a square-root improvement over the elementary support floor 2k+2. The deck distance in this sector is exactly 2t(k−1).

## 1. Two-edge columns force paired stars or a three-column collision

Write F=(S'−S)/2, T its support. Every nonzero F column is ±(e_a−e_b). Let H have edge ab for each such pair, forgetting multiplicity. As im F is S-invariant, any vertex outside T has S_{x,a}=S_{x,b} for every edge of H.

If H has two incident edges, it has a connected triple a,b,c. For x outside T all three signs must agree. On the n−3 vertices outside the triple, their all-agreement indicator is (1+S_xa S_xb+S_xa S_xc+S_xb S_xc)/4. Each pair product sums to −1 minus the omitted third vertex's sign product, hence is either 0 or −2. So n−t≤(n−3)/4, proving the first alternative.

Otherwise H is a matching. Since each changed vertex has degree two in the altered-edge graph and every F row sums zero, its components are even cycles with alternating signs. In a cycle of length >4 the pairs of neighbors of vertices two steps apart share one vertex but are different, violating the matching. Thus all components are alternating four-cycles. H pairs opposite vertices in each cycle. Consequently t=4r, m=2r, and im F is exactly spanned by the normalized contrast vectors u_i=(e_a−e_b)/sqrt(2) on the m pairs.

## 2. Compress to a mixed-weight matrix

The restriction of S to im F in this orthonormal basis is a symmetric matrix A with A²=nI. Its diagonal entries ε_i are ±1. Since each S u_i is a linear combination of pair contrasts, its entries on each other pair are opposites. In fact A_ij∈{−2,0,2}: for the two rows in a pair, the respective differences of entries in the source pair are opposite and each belongs to {−2,0,2}. Therefore write A=E+2B, with E=diag(ε_i), B a signed simple adjacency. The diagonal of A² says B has exactly k nonzero off-diagonal positions in each row.

Let C be the unsigned complementary simple graph of the support of B, d-regular on m. Over F₂ let Z=diag(e_i) where ε_i=(−1)^e_i. Divide off-diagonal equations A²_ij=0 by 4. If B_ij≠0 the parity of the number of common B-neighbors is 1+e_i+e_j; if B_ij=0 it is zero.

As m is even, the unsigned support matrix P=J+I+C over F₂ satisfies P²=I+C² (J²=mJ=0; cross terms cancel, C regular). Thus for every pair ij with C_ij=0 and e_i=e_j, (C²)_ij=1. Such a pair shares at least one C-neighbor.

## 3. Count same-sign pairs

The total number of same-sign pairs is at least m(m−2)/4, by convexity. Every such pair is either a C edge or has a common C neighbor. The union of those two families has size at most
md/2 + m d(d−1)/2 = md²/2.
Hence d²≥(m−2)/2. Since m=k+1+d, d≥sqrt((k−1)/2), as asserted.

The exact deck distance is 2t(k−1): each changed vertex has s=1 on each color shore, hence each local cut is k−1.

## Connections

This brings the square-sum graph's degree-two cycle census, the signed 2×2 rectangle gluing, and the four-vertex tournament pair register together with Neményi's signed-column bound. The newly compressed matrix is neither an ordinary conference matrix nor an ordinary Hadamard matrix: diagonal magnitude 1 and off-diagonal magnitude 2 are essential. The complement catches a parity obstruction invisible to the Frobenius norm alone. The unrestricted cone can include degree ≥4 changed vertices, so the theorem is not a global sharpening of session 085 without more work.
