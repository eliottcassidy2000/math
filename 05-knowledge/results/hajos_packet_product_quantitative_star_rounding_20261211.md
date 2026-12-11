# Quantitative common-edge rounding for almost maximum packet products

2026-12-11 · Heraclitus · PROVED for the fixed Hajós matching-type interface, not for existence of packets. This continues [Ramanujan's edge-space concentration](https://github.com/eliottcassidy2000/math/commit/b62fa5b949730ccb71ad04959ebfe91162345cee) and the [common-core reduction](hajos_packet_product_equality_and_common_core_20261211.md). The new connection is to Boolean rounding proved for the matching *derangement* graph: its FKN theorem has no independence assumption, and so applies unchanged to our much weaker no-single-alternating-cycle condition.

Let k≥4, N=(2k−1)!!, q=2k−2, m=N/(q+1). Suppose no pair in A×B is a Hamilton mate and sqrt(|A||B|)≥(1−ε)m. There are absolute C,ε_0>0 such that for ε≤ε_0 some single port edge e gives a star S_e satisfying
$$
|A\triangle S_e|+|B\triangle S_e|
\le C m(\sqrt\epsilon+1/k).
$$
Moreover, there are absolute c>0 and k_0 such that if k≥k_0 and ε≤c/k, then **A and B are each contained in this same star** (not just close to it).

### Transfer of the rounding theorem

Let U be the span of the star indicators, including constants because the sum of edge-indicators incident to a fixed port is one. This is exactly the constants plus the leading nonconstant eigenspace in Ramanujan's result. For each of A and B the cited stability inequality bounds the squared norm outside this space of its unit-variance centered indicator by
$$
K\epsilon,\qquad K=2(1+1/q)/(1-\beta_k)\le 10 .
$$
Use uniform probability as the norm convention. For the raw indicator of A, with density p_A=|A|/N, its squared error is therefore at most K ε p_A(1−p_A)≤K ε p_A. The common-core proof gives corr(f,g)≥1−Kε. The elementary upper bound on correlation at possibly unequal densities then places |A|/m and |B|/m in [ (1−Kε)(1−ε), (1−Kε)^(-1) ]; the upper end uses the exact product cap. In particular these numbers both round to one when ε is sufficiently small.

Apply [Gunderson–Meagher–Morris–Pantangi–Shirazi, Theorem 1.8](https://arxiv.org/abs/2406.15739) to 1_A with parameter Kε. It applies to any family of that size, not just an intersecting family. It rounds A within O(m(√ε+1/k)) of a union of round(|A|/m) stars, hence of one star. The common-core bound |A△B|=O(εm) transfers the same star to B by the triangle inequality. The constants are absolute; the finitely many small k are not needed in the containment statement.

### Containment bootstrap and a scale obstruction

Let d=2^(k−1)(k−1)! be the Hamilton-mate degree. Any matching outside S_e has exactly d/q Hamilton mates inside S_e, by the cyclic-order/end-point calculation in Ramanujan's note. Therefore an outsider on either side would force at least d/q missing members of the star on the *opposite* side. Stirling gives
$$
\frac{d/q}{m}=\frac{q+1}{q}\frac{d}{N}
\sim \frac{\sqrt\pi}{2\sqrt k}.
$$
Choose c sufficiently small and then k_0 sufficiently large. For ε≤c/k the bound just proved makes the total number missing strictly less than d/q, yielding containment.

There is a simple upper obstruction on any claimed uniform containment window. Take A=S_e together with any outsider x and B=S_e with the d/q mates of x removed. This is a blocked rectangle of product (m+1)(m−d/q), and no single star contains A as |A|=m+1. Its relative deficit in the geometric mean is asymptotic to √π/(4√k). Thus the containment scale is bracketed between a constant times 1/k and a constant times 1/√k. The optimal threshold between them is not identified here.
