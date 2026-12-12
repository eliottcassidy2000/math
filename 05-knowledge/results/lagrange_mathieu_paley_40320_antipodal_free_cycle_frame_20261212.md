# The 40,320 Mathieu charts are an antipodal-free tight frame on the tournament cycle space

2026-12-12. In the [Mathieu–Golay chart correspondence](lagrange_golay_89_mathieu_centroid_prime_torsion_seam_20261212.md), M23 transports the centroid partitions and Paley(23) charts equivariantly. This gives a quantitative matrix dictionary. **The 40,320 sign vectors span exactly the 231-dimensional real cycle space of K23, with tight-frame constant 44,160, mean zero, and no antipodal pairs.** This is a reconstruction result for real skew flows, not a reconstruction of every higher tournament statistic.

Choose the increasing-coordinate orientation on each of the N=binom(n,2) edges. For a tournament T write s_T in R^N for its signs, and extend coordinates by s_ji=−s_ij. Let B be the vertex–edge signed incidence with +1 at the tail and −1 at the head. Then B s_T is the out-minus-in score vector. A regular tournament is therefore in the cycle space W=ker B. Its orthogonal projection is P_W=I−BᵀB/n since BBᵀ=nI−J.

In fact take any regular n-tournament and any 4-transitive group of labels. A uniform chart in its orbit has E[s_ij]=0 by the transposition of the two specified positions realized on that ordered pair. For two disjoint edges the mixed second moment is zero: 4-transitivity realizes reversal of one specified ordered pair while fixing the other. For two edges with common tail i, 3-transitivity makes E[s_ij s_ik] a constant c for distinct i,j,k. Squaring the exact zero score identity gives
`0=(n−1)+(n−1)(n−2)c`,
so c=−1/(n−2). The other cases just change signs, while diagonal entries are one. Entry by entry this is
`E[s sᵀ]=(n/(n−2)) P_W`.

Now [M23 is 4-transitive](https://www.sciencedirect.com/science/article/pii/S0924650908705452), n=23, and its Paley orbit size is 40,320. The scale is 40,320·23/21=44,160. Thus for any skew edge-flow x,
`P_W x = (1/44,160) Σ_(T in the Mathieu orbit) <x,s_T> s_T`.
The kernel is exactly the 22-dimensional space of vertex-potential gradients. In particular the complete chart orbit reads every alternating cycle flow but cannot read any gradient component. This gives one real-linear meaning of a tournament chart as a matrix probe. Simple-group chart transport and the zero-score constraint jointly give the frame; neither one implies that the simple group acts inside an individual tournament.

Finally negation of all Paley labels reverses each arc, but the multiplier −1 is a nonsquare and is an odd coordinate permutation on 23 labels. Every Paley automorphism is even (the stabilizer is 23:11), so **every** reversal permutation is odd. Since M23 is even, no chart and its converse belong to this orbit. Mean zero here comes from permutation symmetry without complementary pairing.

The 40,320 also appears in the [archived order-eight labeling denominator](recurrence_dynamics.out). Here it is an index at order 23, not a bijection with eight-vertex tournaments. The projection identity is second-order; no claim is made about third and higher moments, finite quotient geometry, or Erdős #592.
