# Exact leaf and branching spectrum of the third-seam repairs

The [weighted third-seam path](./square-sum-third-seam-quotient-path-exact-stitch-count.md) counts spanning trees on [1,(k+2)²−1] that retain the two old square seams and every forced leaf. Their leaf counts also have an exact distribution. For k≥5, write A=k², B=(k+1)², C=(k+2)², d=B−A=2k+1. If the k quotient bundles have multiplicities m₁,…,m_k, let m_* be the multiplicity of the bundle containing the internal C-edge at E, half of the even square among A and B. Put N=∏m_j. Then:

| leaves | degree-three vertices | number of trees |
|---:|---:|---:|
| 2k+3 | 2k+1 | N/m_* |
| 2k+4 | 2k+2 | N−N/m_* |

Indeed the old forest's endpoints are its d low ports and the single high port E. Every low port receives its forced new leaf edge (the attached labels on the old board are exactly 1,…,C−B=d+2). The old forest has no isolated vertex in this range: B-reflection covers the whole old board except possibly B/2, and that site then has a distinct A-neighbor. The two other forced leaf attachments, at d+1 and d+2, go to degree-two old vertices. Internal stitches avoid all of those low labels, since their endpoints lie in [C−B+1,B−1].

The high port E can receive just its unique C-neighbor. It is an internal stitch, since C−B+1 ≤ E ≤ B−1 for k≥5 and the internal interval is reflection-invariant; E is not C/2. Its edge is nonloop in the old quotient: if r=E mod d then 2r=A mod d and C−r differs both from r and from A−r, since C−A≡2 mod d. Its bundle is one of the k slots. Selecting that physical edge costs one choice out of m_* independently of the other bundles. Otherwise E stays a leaf. All new vertices are leaves, and all old degrees are at most three because the C-edges are a matching. The tree degree sum now gives degree-three count = leaf count − 2. This pinpoints the one stitch that changes the leaf count; mere connectivity does not retain that bit.
