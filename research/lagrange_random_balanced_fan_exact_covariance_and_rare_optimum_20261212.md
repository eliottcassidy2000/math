# A uniformly random balanced fan rarely finds the sharp skew correction

The [four-port improvement](https://github.com/eliottcassidy2000/math/blob/10683bac0d444bc1b0a7c55f5d0995b6daac35d2/05-knowledge/results/hadamard_four_port_full_defect_sharp_correction_20261212.md) and [extension to every fixed even width](https://github.com/eliottcassidy2000/math/commit/3ce0d6d765d9ae155a56cc5675f126d317530cc0) use an optimized second fan, not two independent random fans. Uniform random balanced fans fluctuate on scale n (in standard deviation), though an informed choice improves defect by order n^(3/2). Hitting that larger scale with independent random fans costs an exponentially rare event.

## The exact covariance does not require double regularity

Let S be any regular n-vertex skew sign matrix, n≥5. Uniformly partition its vertices into groups I_a of specified even sizes k_a and one singleton s. Choose independently uniform balanced signs x_a on I_a (extend by zero). Put Z_ab=x_aᵀ S x_b for a<b, and Z_a0=x_aᵀ S e_s. Then these coordinates have mean zero, are pairwise uncorrelated, and have exact variances
```
Var Z_ab = k_a k_b n/(n−2),
Var Z_a0 = k_a (n−1)/(n−2).
```
Independent group flips prove all off-diagonal covariances are zero, even after conditioning on supports. To compute a diagonal entry, realize each balanced sign vector by a uniform pairing with independent pair orientations. For two groups, conditional variance sums squares of S_ij−S_il−S_kj+S_kl over k_a k_b/4 pairs of pairs. Their endpoints, after removing the conditioning, form a uniform ordered four-tuple of distinct vertices. Each of the four squares is 1. The expected product of two entries sharing a row or column is −1/(n−2), because the n−1 off-diagonal entries in that row or column sum to zero. Each of the four such products appears with coefficient −2. The two disjoint products average to zero by reversing one edge while keeping the other. Thus the squared contrast averages 4+8/(n−2). With a singleton there are k_a/2 terms and the analogous squared contrast averages 2+2/(n−2). This argument uses only regularity. An exact replay of all 5,040 support-and-sign allocations in the seven-vertex Paley tournament with k=(2,2,2) gave a diagonal unnormalized second moment with entries 28,224 (three times) and 12,096 (three times), as predicted.

## Variance of the full defect

For fixed even t, choose a near-regular skew t-board D whose row sum b=D1 is a balanced sign vector, such as by deleting a vertex from an odd regular board. Let v_a be the balanced sign type for group a and define C=Σ_a x_a v_aᵀ+e_s bᵀ. This is a legal regular extension. Both CᵀC and Cᵀ1 are fixed, including after randomizing supports. Write d_ab=v_aᵀ D v_b, d_a0=v_aᵀDb. If the core S is doubly regular, all random variation of the full pair defect is
```
E−E[E] = ⟨CᵀSC,D⟩/8
       = (Σ_(a<b) d_ab Z_ab + Σ_a d_a0 Z_a0)/4.
```
Indeed the residual blocks are tI−CCᵀ, SC+CD−J, and nI−CᵀC+D²+tI−J. The squared norm of the first and third and that of CD−J are fixed. The mixed product with J vanishes since S1=0; ||SC||² is fixed by SSᵀ=nI−J. The only random product is therefore twice 2⟨SC,CD⟩, once for each cross block, and the full residual norm squared is 32E. In particular
```
Var E = [ n Σ_(a<b) k_a k_b d_ab² + (n−1) Σ_a k_a d_a0² ] / [16(n−2)].
```
For near-uniform sizes across all balanced types up to sign, put P=I−J/t. The limiting variance divided by n² is t²||PDP||_F²/[32(t−1)²]. This follows by writing the first sum as half the contraction of D against the Gram on both sides, using Σ_a k_a v_a v_aᵀ = ntP/(t−1)+O_t(1). The constant is positive for t≥4 because the types span the sum-zero space and PDP=0 would force D_ij=λ_i−λ_j, impossible on any triangle of signs. At t=2 the variance is zero.

## Exponential cost of random search at the optimal scale

Condition on the supports and pairings. Write x_a=B_a r_a where each column of B_a is a pair difference, and r_a contains independent random ±1 signs. Then the nonsingleton flux is a zero-mean quadratic form in the concatenated r_a. Its off-diagonal blocks are constant multiples of B_aᵀ S B_b. Because ||B_a||=√2, ||S||=√n, and t is fixed, the symmetric matrix has operator norm O_t(√n) and Frobenius norm O_t(n). The singleton contributes O_t(n) deterministically. [Rudelson–Vershynin, Theorem 1.1](https://arxiv.org/abs/1306.2872) therefore gives, for any fixed η>0,
```
Pr(E − E[E] ≤ −η n^(3/2)) ≤ exp(−c_(t,η) n)
```
for large n, after removing the conditioning. For near-uniform legal sizes, the linked median-split construction supplies at least one allocation with this gain for some fixed η>0. The allocation is an atom of the uniform support and balanced-sign model, which has at most (2s+1)^n atoms for s types. Thus at that fixed gain the probability is also ≥exp(−C_t n). The distinction is not a correction to the optimum: it prices what is lost by forgetting which sign assignment was chosen. The same Gram can be optimal to leading order and still make a random search exponentially inefficient.
