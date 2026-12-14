# Bounded prime clusters sharpen the finite pair-guard bill

2026-12-14. The [exact guard partition theorem](https://github.com/eliottcassidy2000/math/blob/e32d60672014b4431d29d5dfafeaf78719715e63/research/erdos25_exact_finite_two_prime_guard_partition_20261214.md) reduces the pair bill for a k-subset packet to balancing k−1 banks. Its arbitrary-packet greedy correction has order at most the squared maximum reciprocal weight. For a **full dyadic prime packet**, the correction is much smaller: for fixed k≥3, write t=k−1, P={p prime : Y≤p≤2Y}, s=Σ_P 1/p. Then
```
C_min = s²/(2t) − (1/2) Σ_P 1/p² + O_k(Y^(−4)),
```
with nonnegative correction. In fact the bank masses can all be made to agree to O_k(Y^(−2)). The theorem prices the finite packet certificate; it is not a density estimate for arbitrary shifted-multiples boards or a statement for sparse subsets of the dyadic packet.

## A two-scale partition

For the proof use two standard prime inputs. [Baker–Harman–Pintz](https://doi.org/10.1112/plms/83.3.532) gives maximum gaps G=O(Y^0.525) and a prime within O(G) of either endpoint. Repeating it gives any fixed number of endpoint primes within O_t(G). [Maynard, Dense clusters of primes in subsets, Theorem 3.2](https://arxiv.org/abs/1405.2593) gives ≫_t Y exp(−√log Y) starts in a dyadic interval whose fixed-length window contains t primes, by taking the window length H=H_t large enough. Discard the O(H) starts whose windows cross 2Y. Each such window supplies a consecutive t-block in the ordered prime list; the same block is supplied at most O_H(1) times. By greedy interval packing, reserve ≫_t Y exp(−√log Y) pairwise disjoint such blocks. Since t is fixed, the number of other consecutive t-blocks intersecting one is at most 2t−1. Endpoint exclusions below delete only O_t(1) candidates.

Write |P|≡r mod t, 0≤r<t. If r>0, assign one of the t−r smallest primes to each of t−r banks and a pair among the 2r largest to each remaining bank. All initial masses are 1/Y+O_t(G/Y²); the removed total t+r leaves a multiple of t. If r=0 start all banks empty. Partition the remaining ordered primes into the reserved blocks and bulk blocks of t. One can choose the reserved blocks with at least one unreserved prime between them by increasing the exclusion radius by one; after removing them, the bulk list's maximum consecutive gap is at most (t+1)G. Thus consecutive t-blocks in the bulk have reciprocal spread O_t(G/Y²).

Process each bulk block by giving its heaviest weight to the lightest current bank, its next heaviest to the next lightest, and so on. The spread of the new bank masses is at most the maximum of the old spread and the block spread: every pair changes by the difference of two terms with opposite signs. After the bulk, the range and centered Euclidean norm of the bank masses are therefore O_t(G/Y²).

## The reserve shrinks that norm to order Y⁻²

For a reserve block sort the current centered masses x_i increasingly and the weights w_i decreasingly, and again use opposite assignment order. Put R=max x_i−min x_i and V=Σ_i x_i². The new centered vector adds w_i−w̄ and
```
V_new−V = 2Σ_i x_i w_i + Σ_i (w_i−w̄)²
        ≤ −2R (w_max−w_min)/t + t (w_max−w_min)².
```
Indeed t Σ x_i w_i is the sum of all pairwise products (x_i−x_j)(w_i−w_j); all are nonpositive, and the extreme pair alone gives the shown negative term. The reserve block has reciprocal spread between 1/(4Y²) and H_t/Y². Whenever R exceeds a sufficiently large constant times Y⁻², the drop in V is at least c_t R/Y², so the drop in √V is at least c'_t/Y² since √V≤√t R. Hence O_t(G) reserved blocks suffice to reach range O_t(Y⁻²). There are more than that for sufficiently large Y. All further blocks preserve that range bound by the opposite-order argument. This uses the computed assignment, not random or greedy balance of the bare primes.

For the exact bill, the within-bank pair total is (Σ_i S_i²−Σ_P p⁻²)/2. Subtract the perfectly balanced value and the error is exactly (1/2)Σ_i(S_i−s/t)², hence O_t(Y⁻⁴). The finite partition theorem supplies the matching lower bound by convexity. We do not assert a matching lower bound on the O(Y⁻⁴) correction, or identify the exact optimizing partition beyond the earlier structural theorem.

### Cross-reads

* [Weighted soft guard bill](https://github.com/eliottcassidy2000/math/commit/8a89c56d948395f8bdcdd58fca90a31a1a5fba4c) concerns exceptions across sparse packets. The present cutoff is for the full finite packet and distinguishes an ideal Turán bill from the exact finite balance error.
* [Greedy balancing opposite quintic marks](https://github.com/eliottcassidy2000/abstract-structures/commit/9d2575b0fb18fd5f2c8f4ff66afd70fb1f1b3941) reduces a scalar imbalance one scale at a time. Here prescribed prime clusters permit a small-step multidimensional cleanup once the bulk uses larger steps.
* [Full marked Catalan strand compression](https://github.com/eliottcassidy2000/math/commit/31fd1594e012fd8838c4c20d3fa28aea3f9cc652) also separates a large carrier from a small exact correction. The prime-cluster reserve is an arithmetic partition device, not a claim that shore losses or congruence activations change.
