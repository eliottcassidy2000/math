# Two marked bins raise the pairwise-Gaussian winner constant to 7/12

The [one-bin construction](./absolute-shtuka-pairwise-gaussian-winner-square-root-sharp-order.md) gives asymptotic lower constant 1/2. A two-bin construction pushes the liminf of √n times the largest quota to **7/12**, preserving every full Gaussian pair law exactly. The sharp constant is still open.

Let k≥6 be a multiple of six, m=k² rivals, and put q=1/k. Divide the uniform line into top bin A and next bin B of width q each, and the remaining low bin. Write K=(K_A,K_B) for the two rival counts, with baseline vector μ=(k,k). Draw the marked score U uniform and put t=1−4/k. When U is in A, with probability t use counts (0,k) or (3k/2,k) with probabilities 1/3,2/3; otherwise use μ. When U is in B, with probability t use either (0,0) or (4k/3,4k/3) with probabilities 1/4,3/4; otherwise use μ. These choices have conditional mean μ. In A the first alternative certifies a win; in B the first alternative likewise certifies a win. Together they give probability at least tq(1/3+1/4)=7t/(12k).

## Exact covariance completion in the low bin

Uniformly assign the chosen counts to the marked rival labels and sample positions independently and uniformly in each assigned bin. To have independent bin assignments for each pair of distinct rivals it suffices for K to have the multinomial covariance
```
k I − J
```
and mean μ, where J is the two-by-two all-ones matrix. These first two moments set every two-label bin probability by exchangeability and the fact that the low count is m−K_A−K_B. The high marked bins contribute unconditionally k t[(1/2)e₁e₁ᵀ+(1/3)J] to covariance. The missing positive covariance is exactly
```
(kt/6+1/2) (1,−2)(1,−2)ᵀ + (5/2)e₁e₁ᵀ + e₂e₂ᵀ.
```
For each of these three terms of weight w and vector v, use μ±(k/2)v with equal signs, total **unconditional** probability 4w/k², all allocated to the low marked bin. Their total probability is ≤1−2/k for k≥6; use μ at all other low-bin draws. Every count remains integral, nonnegative, and sums to at most m. In particular the deviation on the second coordinate of the first pair is only ±k. These corrections preserve the conditional mean μ in the low bin and supply exactly the missing covariance.

Each rival is therefore uniform conditional on U, and every pair of rivals has independent bin assignments and independent within-bin positions. Transforming all scores by Φ⁻¹ gives independent standard Gaussian pairs and preserves wins. For arbitrary n use the next square of a multiple of six and discard extra rivals, which does not decrease the designated quota. The limit lower constant 7/12 follows. This witness uses two distinct marked ways to spend the rival count covariance rather than moving a single threshold; it makes no assertion about joint Gaussianity.
