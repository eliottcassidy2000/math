# A determinant gap immediately above the shortest Moore-57 −8 mode

Conditional on the Moore graph, an integral \(-8\) eigenvector of squared norm below 130 is a signed indicator of an induced 8-regular bipartite graph. The [114 equality](https://github.com/eliottcassidy2000/math/blob/aae7a121601ac93a4d891e2a510316dd30d681d2/research/moore57-minus-eight-integer-eigenvector-projective-plane-equality.md) is the projective plane of order seven. **Squared norm 116 is impossible.** At squared norm 118 the pair-deficiency graph on either signed shore must be a union of an **odd** number of cycles. Thus oriented perfect colorings can disagree on 114 vertices in the plane case, or must disagree on at least 118; the intermediate even distance is excluded without testing embeddings.

The radius-two convex bound at a coordinate of magnitude \(1,\ldots,11\) is \(114,198,252,276,270,234,168,198,330,432,504\) respectively. A larger magnitude already contributes ≥144. Thus a mode below 130 has entries in \(\{-1,0,1\}\). For a root of value 1 with p positive neighbors, there must be \(8+p\) negative neighbors and \(49-2p\) zeros. The actual first-layer entries in the radius-two bound contribute
\[
1+10p+8(8+p)+(49-2p)=114+16p.
\]
Below 130 we must have \(p=0\); the negative-root conclusion is symmetric. This gives 8-regular induced bipartite support of size \(2(57+t)\).

Let B be its square point–line incidence matrix, and let R be the graph on one shore joining pairs having no common neighbor on the other. No pair has two common neighbors by girth five. Each point meets exactly \(8\cdot7=56\) other points through the incidence graph, so R is t-regular and
\[
BB^{\mathsf T}=7I+J-R .
\]
For \(t<7\), all eigenvalues of \(7I-R\) are positive, and on the constant line the Gram eigenvalue replaces \(7-t\) by 64. Consequently \(\det(BB^{\mathsf T})=64\det(7I-R)/(7-t)\) must be a nonzero square integer.

* For \(t=1\), R is a perfect matching on 58 vertices. Its eigenvalues are +1 and −1, each repeated 29 times. The determinant would be \(64\cdot6^{28}\cdot8^{29}\), with 2-adic valuation \(6+28+87=121\), odd. This excludes norm 116.
* For \(t=2\), R is a disjoint union of simple cycles. The determinant of \(7I-R\) on a cycle of length l is \(z^l+z^{-l}-2\), where \(z+z^{-1}=7\); this follows by factoring the circulant over the lth roots of unity. For odd \(l=2k+1\) it equals
\[
5\left(\sum_{j=-k}^{k}z^j\right)^2.
\]
For even \(l=2k\) it is
\[
45\left(z^{k-1}+z^{k-3}+\cdots+z^{-(k-1)}\right)^2.
\]
Both quantities in parentheses are integers by symmetry and the recurrence for \(z^j+z^{-j}\). Each cycle thus contributes squareclass 5. The constant-line factor is \(64/5\); a square determinant requires an odd number of cycles. This holds on both shores (and does not imply existence at 118).

The degree t deficiency keeps information about which collinear pairs are missing, beyond the total local norm. For example the norm-116 obstruction arises from the deficiency *matching*, not from an improvement to the real-valued radius-two inequality. No Moore-57 existence or nonexistence claim follows.
