# Mean and covariance of reflected Pascal defects at every support size

Extend the [fixed-endpoint two-defect spectrum](https://github.com/eliottcassidy2000/math/blob/ce7d6c3ee0b33874fc3dddbf72a4234958bcb7fb/research/gilbreath-reflected-pascal-two-defects-fixed-endpoint-spectrum.md) to an arbitrary number of marked mirror defects. These are exact moments in a specified binary model, not a model of prime gaps.

At width 2^m, exclude the original endpoint pair and let M=2^(m−1)−1 be the number of remaining mirror pairs. A nonzero depth address s touches a mirror pair if one of its two addresses contains s bitwise. It cannot touch both, since s is nonzero. Write A_s for this set of pairs. Its size is w_s=2^(m−|s|)−1, where |s| is Hamming weight. For two nonzero depth addresses s,t,

    |A_s∩A_t| = (1+1_{s∩t=∅}) 2^(m−|s∪t|) − 1.

To prove this, distinguish a pair whose same representative contains both s and t from one whose opposite representatives contain them separately. The first count is the number of supersets of the union with the all-one address removed. The latter is possible only for disjoint s,t, and then imposes a one at s and a zero at t, leaving all other bits free. The representative containing s already names the pair uniquely, and the excluded endpoint pair is not in this latter count.

## Exactly k marked defects

Choose a uniformly random k-subset of the M pairs. Define

    Ψ_k(w) = [z^k](1−z)^w(1+z)^(M−w) / binom(M,k).

Put R_s=1 if the XOR of the marked defects in A_s is odd. Then

    E R_s = (1−Ψ_k(w_s))/2,
    Cov(R_s,R_t) = [Ψ_k(w_s+w_t−2|A_s∩A_t|)−Ψ_k(w_s)Ψ_k(w_t)]/4.

Indeed the product of two signed parity reports reads the symmetric difference. Summing these formulas gives the exact mean and variance of W=Σ_s R_s without enumerating the defect sets. The s=0 report is always zero; the all-one depth address also contributes zero. To group the covariance sum use the four bit-pair counts: there are binom(m;a,b,c,d) ordered (s,t) of type (a,b,c,d), so there are only O(m³) count types.

For k small there is a simple sharp leading scale:

    0 ≤ k(3^m−2^(m+1)+1)/M − E W
        ≤ k(k−1)·5^m / [M(M−1)]    (m≥3).

On a report with Z chosen pair hits, Z−Z(Z−1)≤1_{Z odd}≤Z. The first two factorial moments of Z under sampling without replacement give the bounds after summing w_s and bounding Σ w_s(w_s−1) by 5^m. Hence E W ∼ 2k(3/2)^m whenever 1≤k=o((6/5)^m). In particular the sum of two individual one-defect expectations predicts the leading **mean**, not the sharp lower or upper endpoints.

## Independent fair pair marks

All nonempty touched-set parities are fair. Two of them are independent if their sets differ. The intersection formula shows the only duplicate nonempty sets at distinct addresses are the m singleton depth addresses: they all touch every available pair. For the proof, equal sets must first have equal cardinality, hence equal bitweight r. The non-disjoint case gives equal size only for identical addresses. In the disjoint case equality requires 2r−1=r, so r=1. Consequently

    E W = (2^m−2)/2,
    Var W = (2^m−2−m+m²)/4.

The m² term is the cost of treating the global parity as m observations rather than one. This is the same observer distinction as the [grounded parity-component audit](https://github.com/eliottcassidy2000/abstract-structures/blob/3d3c1f292fff7ace967b306f16c846756c0287df/concepts/exact-vs-noisy-traces/grounded-parity-components-exact-one-error-audit.md): retain coincident reads before multiplying information. Fixing k instead makes all those singleton reports deterministic.
