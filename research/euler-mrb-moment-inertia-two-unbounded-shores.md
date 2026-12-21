# Both inertia counts of the MRB Hankel matrices grow without bound

This is a qualitative all-order companion to the [finite failure of Burns's 15-step sign phase](./euler-mrb-hankel-fifteen-phase-break.md). It uses the real-axis flatness of the same inverse Laplace transform that the [Poisson archive](./level-five-converse-gaussian-mrb-quotients.md) used to rule out a compactly supported time kernel. Here that flatness forces an actual alternating sign phenomenon in the measure, not a periodic determinant claim.

Let f(t) be the real locally integrable inverse Laplace density of A(s)=exp(log(s)/s)−1. It is integrable against exp(−bt) for every b>0. The signed MRB moment measure has dμ(x)=x f(−log x) dx on (0,1). We prove:

1. For every T, the positive part and the negative part of f are both nonzero beyond T.
2. For every r there is a size N for which the real Hankel matrix (a_(i+j+2)) has at least r positive and at least r negative eigenvalues, and this remains true at all larger sizes.

**Tail proof.** The Poisson note already shows f is not essentially compactly supported. Indeed, compact support would make A(s) entire, although A(s)+1 is positive on s>0 and flat at zero. All derivatives A^(k)(s) for k≥1 tend to zero as s↓0, since differentiation introduces only powers of 1/s and log(s) times exp(log(s)/s).

Suppose, up to changing the sign of f, that f≥0 almost everywhere beyond T. For each k≥1, differentiating its Laplace transform for s>0 and then using monotone convergence on the tail gives
    ∫_T^∞ t^k f(t) dt = −∫_0^T t^k f(t) dt ≤ T^k ∫_0^T |f(t)| dt.
Noncompact support and the one-sign assumption give R>T with positive mass on a finite interval contained in [R,∞). Its contribution is at least cR^k, a contradiction for large k. Thus neither sign can disappear on any terminal interval. Under x=exp(−t), both signs occur arbitrarily near zero.

**Transport to finite matrices.** Fix r. By the preceding result, choose 2r disjoint compact intervals inside (0,1), with one sign of the signed measure represented on each in the sense of a nonzero corresponding Jordan part. They can be chosen in succession toward zero. For each interval choose a real continuous function supported inside it whose squared integral has that sign: choose a compact subset of the desired Jordan part, then a surrounding open neighborhood with arbitrarily small opposing mass, by regularity. Disjoint supports make all off-diagonal Gram entries zero. The resulting diagonal form has r positive and r negative entries. Uniform polynomial approximations give a polynomial Gram form arbitrarily close to it because μ has finite total variation. For a sufficiently good approximation the inertia is unchanged, by continuity of eigenvalues. The maximum polynomial degree supplies N, and the min–max principle gives persistence at every larger size.

No assumption about nonzero Hankel determinants at all orders is needed. If all are nonzero, LDL pivots have both signs infinitely often. The result neither proves a limiting density for those signs nor implies an arithmetic property of C_MRB. It concerns Burns's *original signed moment functional*, not the [separate positive Lambert-W reconstruction](../05-knowledge/results/session31_mirror_mrb_20261022/moment-audit/INDEPENDENT_MOMENT_AUDIT.md).
