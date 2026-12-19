# Exponentially many physical reads are needed to approach the maximal tilt

In the positive homogeneous binary broadcast tree, take p=P(1|0), q=P(0|1), λ=1−p−q>0, δ=min(p,q,1−p,1−q). Let ρ be the maximal contraction of a channel edge after a column likelihood tilt, as in [Euler](https://github.com/eliottcassidy2000/math/blob/3ffbe95c35557b0915e2724d61e6d39a115257ca/research/euler-broadcast-asymmetric-adaptive-contraction.md) and [Kaczynski's one-read estimate](https://github.com/eliottcassidy2000/math/blob/dadb42c1b48e7d41c5a87025cdbca75f0e3c8c72/research/tree-broadcast-adaptive-sampling-exponent-and-symmetric-six-read-gain.md). Shannon's [branch witnesses](https://github.com/eliottcassidy2000/math/blob/1cffd368e4758fbc6513088787073ced7862382e/research/shannon-asymmetric-broadcast-branch-witness-budget.md) and Hardy's [empty runs](https://github.com/eliottcassidy2000/math/blob/88e42ebd418498defbef6f6e4eeacb1c1f7dbf03/research/hardy-broadcast-empty-runs-tighten-adaptive-contraction.md) constrain placement. Here the new constraint is on **the amount of evidence at the placed depths**.

For any transcript of m previously read distinct leaves and the nominated next depth-n leaf, let V be the total variation of its conditional distributions under the two root values. Uniformly over the transcript, when λ<ρ<1,
```
V ≤ C λ^n (1+m)^α,
α = log(ρ/λ) / log(1/ρ).
```
The constant C depends only on the channel. In particular reaching even cρⁿ on **one** transcript, for fixed c>0, requires Ω(ρ⁻ⁿ) previous leaf reads, not merely linearly many occupied depths. More generally subexponentially many previous reads cannot raise the conditional one-read exponent above λ. There may still be adaptive gains for large budgets; this is not a lower bound stronger than all existing results for the *total* number of reads needed for reconstruction.

## Log-likelihood budget at each depth

Take a feasible deterministic adaptive transcript; with its labels fixed, the addresses add no extra event. For a randomized policy fix its random seed. For i=1,…,n−1, let mᵢ count prior leaf reads that diverge from the nominated path precisely at depth i, and let eᵢ be the log-likelihood ratio of just those side observations given the path vertex at i. Evidence that diverges at the root cancels under either root hypothesis. Put eₙ=0.

Condition on either state of the path vertex i. Reveal its side readings in any fixed order. For each additional reading, the absolute difference of either bit probability under the two states is at most ρ^(n−i), by the tilted-transition argument for this smaller subtree conditioned on the previous named readings. Its two probabilities are at least δ, because the new leaf's last edge is unobserved. The logarithm on [δ,1] is 1/δ-Lipschitz. Summing the log likelihood increments gives
```
|eᵢ| ≤ (mᵢ/δ) ρ^(n−i).
```

Define φ(t)=log[(q+(1−q)exp(t))/((1−p)+p exp(t))]. Then φ(0)=0, φ′(0)=λ, and 0<φ′≤ρ globally, by the one-edge maximization. If tᵢ is the whole downstream log-likelihood ratio at vertex i, including its own side evidence, then tₙ=0 and tᵢ=eᵢ+φ(tᵢ₊₁). Therefore
```
|tᵢ| ≤ δ⁻¹ Σ_{j≥i} mⱼ ρ^(n−j) ρ^(j−i)
     = δ⁻¹ ρ^(n−i) Σ_{j≥i}mⱼ.
```
This equality of exponents is why a single remote leaf cannot provide order-one tilts along an entire stem.

## Turn fields into contraction

The transition across the edge into depth i, conditioned on all sampled labels, has TV contraction φ′(tᵢ), including the untilted final edge. Also log φ′ has derivative in [−1,1]: it is one minus the sum of two numbers in [0,1], obtained by differentiating the two log denominators of φ′. Consequently
```
log(V/λ^n) ≤ Σ_{i=1}^n min{ log(ρ/λ), (ρ^(n−i)/δ) Σ_{j≥i}mⱼ }.
```
For m≥1 split the sum after the nearest J=ceil(log_(1/ρ)(m/δ)) levels to the leaf. Their contribution is at most J log(ρ/λ), and all remaining levels contribute at most (m/δ)ρ^J/(1−ρ)≤1/(1−ρ). The same bound holds when J>n by omitting the empty far part. For m=0 every edge is untilted. This proves the uniform interpolation, and comparing to cρ^n gives the exponential lower bound when ρ>λ. The sharper sum expression also shows that a fixed small number of leaves per level, even placed at every interior depth, can only provide bounded log enhancement: if mⱼ≤B, then Σ_{j≥i}mⱼ≤B(n−i), giving the finite bound (B/δ)ρ/(1−ρ)^2 on log(V/λⁿ). In the symmetric case ρ=λ, the edge maximum immediately gives V≤λⁿ.

[The precise Euler source](https://github.com/eliottcassidy2000/math/blob/3ffbe95c35557b0915e2724d61e6d39a115257ca/research/euler-broadcast-asymmetric-adaptive-contraction.md) provides the edge coefficient. [Parmenides's prefix budget](https://github.com/eliottcassidy2000/abstract-structures/blob/ac91f771c2529727018eeb05db00370fc872338f/concepts/exact-vs-noisy-traces/tree-broadcast-adaptive-variance-prefix-budget.md) counts occupied prefixes independently of order; the present budget charges the actual evidence remaining below each prefix. This mirrors the [two-scale Smith archive](https://github.com/eliottcassidy2000/math/blob/da47b4211a1de67f1fcd86726f3f0c6352d4aeb2/01-canon/theorems/THM-4080-confluent-two-jet-single-scale-smith-partition.md) practice of recording the multiplicity as well as the scale, without claiming an equivalence between the problems.
