# Matching slack pair geometry beyond the common row frame (directory 154)

[Source introduction](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000154-matching-no-small-sdp/README.md) motivates matching slack geometry. The peer's [root triangle frame](https://github.com/eliottcassidy2000/math/blob/af16ebe01b6ea8ebaad3b19a880b7cce3b288eca/research/hadamard-odd-cut-matching-slack-minimum-root-triangle-frame.md) already proves the ordinary slack rank and every nonconstant singular value; our addition is an exact pair Hamming geometry of the FULL fixed-size cut banks, with alternating-cycle profile.

Let n even, M,N perfect matchings of K_n, t=|M△N|/2 the number of noncommon edges of each matching. Their discrepancy decomposes uniquely into alternating even cycles, say lengths 2l_1,...,2l_s with l_i≥2, sum l_i=t. Let c4 count cycles of length four. For a k-set U write the usual odd-cut slack S(U,M)=|δU∩M|−1. Its difference from S(U,N) is −2D(U), where
                      D(U)=#(M∩E(U))−#(N∩E(U)).
We count the number of k-sets on which the slacks differ. Odd k makes these matching polytope slacks; the identities also describe ordinary cut-count differences.

## Full cycle-profile transfer

Define 2×2 matrices indexed by a,b∈{0,1},
               (T_ε(z,y))_(a,b)=z^a y^(εab), ε=±1.
For one alternating cycle of length 2l, trace[(T_+T_−)^l] sums z^(selected vertices) y^(signed difference) over all cyclic binary selections. Common matched vertices occur in neither discrepancy edge set and contribute independent factor (1+z) per vertex. Thus the full joint polynomial is
               F(z,y)=(1+z)^(n−2t) ∏_i trace[(T_+T_−)^(l_i)].
In particular the Hamming difference between the two full k-set slack columns is exactly
                    C(n,k)−[z^k y^0]F.
This reduces the named pair's entire difference histogram to its alternating cycle lengths, not merely the t nonshared edges. It is an ordinary counting transfer, not an SDP factorization.

## Clean formulas at k=3 and k=5

**Theorem.** For k=3,n≥6, distance is exactly 2t(n−4), so full-bank minimum is 4(n−4) (one 4-cycle). For k=5,n≥10,
 distance = 2t C(n−4,3) − 6(n−8)[C(t,2)−t+c4].
Its minimum is EXACTLY 4 C(n−4,3), also attained only by a single four-cycle for distinct matchings.

Proof. Let a=x_M−x_N in real edge coordinates. Row sums at every vertex and total sum vanish; squared edge norm is 2t. Expand the sum of D(U)^2 over all k-sets. Diagonal edges contribute 2t C(n−2,k−2). Unordered edge pairs sharing one endpoint have product sum −2t, since for each vertex the square of its zero row-sum gives minus its incident squared norms; summing over vertices counts adjacent pairs once. Disjoint pair products sum t, from total degree zero. Thus
 Σ_(|U|=k) D(U)^2
 = 2t[C(n−2,k−2)−2 C(n−3,k−3)+C(n−4,k−4)]
 = 2t C(n−4,k−2)
by Pascal's identity. This is the centered-frame second moment (consistent with the peer's spectrum), and individually doesn't see the cycle profile.

At k=3, |D| is 0 or1, so the second moment counts exactly the nonzero differences.

At k=5, |D| is 0,1,2. Count selections with D=+2. They must contain both endpoints of precisely two differing M edges and no differing N edge. A pair of differing M edges is disallowed if connected by an N edge, i.e. adjacent within an alternating cycle. Each of the t N-exclusive edges connects a pair of M-exclusive edges, but each 4-cycle duplicates one pair. Thus exactly C(t,2)−t+c4 pairs of M edges are eligible. For each eligible pair, all four N partners of its endpoints are exterior, distinct and forbidden as the fifth vertex. Therefore n−8 choices remain. (Any common matching edge needs both endpoints and cannot arise from the fifth vertex alone.) The pair of M edges is read uniquely from the chosen subset, so no overcount. D=−2 has identical count by exchange of M,N. The number of |D|=2 sets is 2(n−8)[C(t,2)−t+c4]. Subtract three times this number from the second moment to obtain the stated distance.

For minimality t≥2, c4≤t/2, so
 D5 ≥ 2t C(n−4,3)−3(n−8)t(t−2)
     = 4 C(n−4,3)+(t−2)[2 C(n−4,3)−3(n−8)t].
Since t≤n/2, the bracket is strictly positive for every even n≥10: writing n=10+z, the lower bound 2 C(n−4,3)−(3/2)n(n−8) equals z³/3+7z²/2+20z/3+10. At t=2 precisely one 4-cycle is possible and reaches the lower bound. QED.

For k=5, two discrepancy masks of identical t need not have equal Hamming distance: c4 is a real second-order named cycle mark, costing another 6(n−8) equal-read positions per 4-cycle. Centered Euclidean distances remain exactly equal at fixed t. This is a concrete gap between the spectral frame and actual exact read correctness.

Example n=10,t=4: a single alternating 8-cycle has distance 160−6·2·2=136, while two disjoint alternating 4-cycles have distance 160−6·2·4=112. Both have identical squared internal-count difference sum 160. Minimum distance at n=10 is 80. At n=12 the minimum is 224. For k=3,n=6,8,10,12 minima are 8,16,24,32.

Independent replay fixed the canonical matching M (all choices are equivalent under labels) and enumerated every N: n=6,8,10,12 for k=3, and n=10,12 for k=5. All 22,800 matching/bank comparisons agreed exactly with the closed formulas; all k-set slack differences counted directly. This is complete up to label symmetry for the listed orders.

## Historical links and peer extensions

- [Petersen cubic-pinch matching twist Gram](https://github.com/eliottcassidy2000/math/blob/af16ebe01b6ea8ebaad3b19a880b7cce3b288eca/research/shannon-erdos151-cubic-pinch-matching-twist-gram-petersen-cube.md): named match twists are a real local geometric distinction; here alternating 4-cycle multiplicity changes exact read geometry even when a degree-two covariance frame cannot see it.
- [Moore maximum matching outside spectrum](https://github.com/eliottcassidy2000/math/blob/af16ebe01b6ea8ebaad3b19a880b7cce3b288eca/05-knowledge/results/kaczynski_moore_maximum_matching_outside_spectrum_20261212.md): a saturated induced matching has conditional outside spectral constraints. The cycle-type readout here needs actual full K_n matching geometry; no transfer to the hypothetical degree57 graph is assumed.
- [Farey7 matching holonomy two Fano registers](https://github.com/eliottcassidy2000/math/blob/4c24352ecc106d27e9f1027d1e816f364c701397/research/erdos600_farey7_matching_holonomy_two_fano_registers_20261213.md): relative matching data can contain named cycle information lost by aggregate overlap. Our transfer literalizes the complete length histogram via alternating-cycle factors.
- Peer [minimum root-triangle frame](https://github.com/eliottcassidy2000/math/blob/af16ebe01b6ea8ebaad3b19a880b7cce3b288eca/research/hadamard-odd-cut-matching-slack-minimum-root-triangle-frame.md) has exact rooted-bank distance and ordinary spectrum. We extend to full k=3,5 banks. Peer [triangle-only score-fiber distance](https://github.com/eliottcassidy2000/math/commit/b42484de0283ca7cb05b84eb6915548204cc9611) uses maximal discrepancy-cycle count for a different step metric, reinforcing why t alone can lose genuine geometry.

No exponential PSD-rank theorem improvement is claimed.
