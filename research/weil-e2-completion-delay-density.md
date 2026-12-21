# How often the e=2 timer needs extra normalizer rounds

For p≥5, e=2 let δ(T) be the extra delay after T+3 in the first complete rung. Use the [valuation formula](https://github.com/eliottcassidy2000/math/blob/ea2ef89e57b2ac37ec3e6abb9b443f9090e0ce1e/research/euclid-perfect-rotation-e2-exact-first-complete-rung.md). For d≥1, the set δ(T)≥d has natural density

    D_d = sum over retained i≥0 of 2^(−i−d),

where i is retained precisely when i−j is not divisible by 2^(j+d) for any 0≤j<i. Truncating after i=K has error at most 2^(−K−d). In particular

    0 ≤ 2^(1−d) − 2^(−2^d−d) − D_d ≤ 2^(1−2^(d+1)−d).

The density of no delay is about 0.183334287, with absolute error below 10^−9. At delay eight, for example, the simple geometric estimate 2^−7 differs from the exact density by essentially 2^−264, not by an ordinary second-order independent-event correction.

**Proof.** The valuation formula says that a source index i triggers a delay of at least d exactly in the progression T≡i mod 2^(i+d), with T≥i+2^(i+d). With that minimum, i≤floor(log₂ T) automatically. The progression starts at its second nonnegative representative. Two unrestricted progressions are either disjoint or one is contained in the other, since their moduli are ordered powers of two. In increasing i, discard precisely those contained in an earlier progression. For any finite cutoff changing to the actual lower endpoints changes finitely many T only. Uniformly for T≤N the contribution of i>K is ≤ N∑_{i>K}2^(−i−d): there are at most N/2^(i+d) actual positive multiples in this progression because the zero-multiple endpoint is omitted. This proves the density formula and tail error without an unjustified interchange of limits.

A discarded index has the form i=j+m·2^(j+d), m≥1. The first is i=2^d with j=0. Every other discarded index is at least 2^(d+1): either m≥2 for j=0, or j≥1. Their combined discarded weight is at most the geometric tail in the displayed inequality. For d=1 a scan through i=30 gives D₁ within 2^−31 of 0.8166657127439976. This scan is just the finite congruence test, not a sampling assumption.

In the signed carry archive, equality of a few readouts can hide the first contact. Here the events really are positions, but their overlap law is exact containment rather than independence. This is a model distinction, not a statement on the distribution of consecutive-prime gap carries or on the taller automorphism family.
