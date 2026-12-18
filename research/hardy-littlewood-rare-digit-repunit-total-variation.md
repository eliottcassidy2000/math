# Arbitrary dilution does not erase total-variation resonance

This extends the [fixed-density total-variation result](https://github.com/eliottcassidy2000/math/blob/8b8190e5b6a97cadcace1ae0c5a985dc2cc21838/research/hardy-littlewood-histogram-repunit-total-variation.md) using the [label-sensitive coupling from the rare-digit relative-error obstruction](https://github.com/eliottcassidy2000/math/blob/b9821f6b16a7fbe2f06e265cbcb88ef39ac0e68b/research/hardy-littlewood-rare-digit-crt-range-sharp-uniform-dilution.md). At modulus size exp(C r/log r) the law can be almost perfectly distinguishable from uniform even when the ratio of the majority count to r tends to infinity arbitrarily fast.

Fix b≥2; put m=b^L−1. Write k=JL and prescribe exactly r ones and k−r zeros with k≥4r. Suppose r/L≤c log L for sufficiently small constant c, as L→∞. Then for this exact histogram
```
TV(μ,uniform on its digit-sum coset modulo m)
 ≥ 1 − O_b((log L)^3 / √L),
```
uniformly in J. For the claimed scale take r=floor(c L log L) and any multiple k of L with k≥4r. A fixed suffix transports the test by an affine bijection, as before.

## Two errors that cost rare labels rather than positions

Set ρ=r/k, T=r/L, and W=ceil(4 log_b L). The average A uses the L characters e(b^j N/m). In each period keep the W largest phases of a character. Unlike in the fixed-density proof, the deterministic omitted phase bound O(J b^(−W)) is useless for unbounded dilution. But under either law (exact histogram or independent Bernoulli ρ) every site has mean ρ. The expected absolute change in a character, using its geometric tail, is O_b(ρ J b^(−W))=O_b(T b^(−W)). For a pair use the sum of its two errors by the triangle inequality.

On a union of s≤2JW positions, draw independent index labels from the original multiset. Sequentially replace an index when it repeats an index already assigned in the without-replacement sample, choosing a uniform unused index. The probability of a different digit on draw i is bounded by the probability that an already-assigned rare index is drawn, plus the probability of any collision followed by a rare replacement. The first is (i−1)ρ/k in expectation; the second is at most ((i−1)/k)r/(k−i+1). Since s≤k/2 for large L, the total coupling error is O(ρ s²/k)=O(T W²/L), uniformly in J.

## Separating the two distributions

The common character mean φ is shared by rotation, since all labelled positions of the exact histogram are exchangeable. For independent bits each factor obeys −log|1−ρ+ρ e(x)|≤Cρ||x||² for ρ≤1/4. Thus the truncated mean before coupling is ≥exp(−C_b T) in magnitude. The two errors above are O_b((log L)^3/L). With C_b c≤1/4, |φ|≳_b L^(−1/4).

Two truncated modes with disjoint cyclic windows are independent in the comparison law. The exact-histogram covariance for them is O_b(T W²/L+T b^(−W)); for the O(LW) other pairs bound it by a constant. Hence E_μ|A−φ|²≪_b (log L)^3/L. Haar on the coset gives E A=0 and E|A|²=1/L, by the distinctness of the effective modes as in the fixed-density proof. Thresholding |A| at |φ|/2 gives the bound. Both the coupling and truncation are in expectation; neither treats the exact histogram as an independent digit law on the full tape.

This distinguishes a whole residue law, not any particular two-radix prime weight. The sharp-scale obstruction now survives both an exact suffix and arbitrarily many added majority digits.
