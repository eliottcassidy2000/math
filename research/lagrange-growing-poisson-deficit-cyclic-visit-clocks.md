# A growing Poisson regime for missing cyclic runs

[Parmenides's second window](https://github.com/eliottcassidy2000/each-problem/commit/2a2529ae90f43133a4a5d594871ff40e5e1805ae) treats a bounded deficit parameter. It extends to a growing deficit under explicit conditions.

Use a fixed directed cycle, one small transitive module of size c with k=c+1, and the other transitive module sizes m_i. Set λ_i=m_i/k, Λ=Σ_i λ_i, τ=c exp(−Λ), and let H_sat=c!∏_i F_(m_i)(k), F_m(j)=j!S(m,j). Assume min λ_i→∞, τ→∞, and

    (1+Λ) τ²/k → 0,
    τ Σ_i (1+λ_i) exp(−λ_i) → 0.

Then H/H_sat ∼ exp(τ/2), and the actual number of missing small-module runs is within o(1) in total variation of Poisson(τ/2). The saturated-per-deficit lane (every big block gets exactly one more run than the small block) has probability 1−o(1).

For the triangle quotient with equal big blocks, this includes λ_1=λ_2=(1−β)log(c)/2+o(1) with any fixed 0<β<1/3, so the deficit parameter grows as c^β. This is a genuine growing-mean Poisson approximation, not a claim for arbitrary diverging τ.

## Strengthened relative occupancy estimate

Write P_m(j)=F_m(j)/j^m. With j−1 labels conditioned on being occupied, fix any old label. To bound its singleton probability, fix one keeper in every occupied label. From any surjection with the specified label singleton, choose t of the M=m−j+1 nonkeepers and move them into that singleton, maintaining coverage. The image has t+1 balls in the specified label and at most (t+1)(j−2)^t inverse moves: specify the original keeper and return each moved ball to an old different label. Since image classes at different t are disjoint, summing all t gives

    P(specified singleton | covered)
      ≤ (Σ_(t=0)^M binom(M,t)/[(t+1)(j−2)^t])^(-1)
      = (M+1)/(j−2) / ((1+1/(j−2))^(M+1)−1).

For j≥3 and m/j large this is O((1+m/j)exp(−m/j)), using log(1+1/(j−2))≥1/(j−1). Now use the occupancy switching in Parmenides's proof: move each ball independently to the new label with probability 1/j. Conditional on previous coverage, closure fails with probability at most exp(−m/j)+P(specified singleton | covered)+1/j. The unconditional output is iid uniform in j labels; it follows that for j near k the adjacent ratio P_m(j−1)/P_m(j) is between 1 and 1+O((1+λ)exp(−λ)+1/k), λ=m/k. The lower inequality also follows by reallocating the jth label among the old j−1. Uniformly for every j≤k one still has 1+o(1), by the same estimate at j≥√k and the ordinary empty-label union bound below √k.

## Uniform comparison of the run weights

At deficit d the maximum lane relative to H_sat is

    W_d = F_c(c−d)/c! · ∏_i F_(m_i)(k−d)/F_(m_i)(k).

The small-block factor is [z^d]((e^z−1)/z)^(c−d). Taking only distinct linear terms below and using (e^z−1)/z ≤ (1−z/2)^(-1) coefficientwise above gives

    2^(−d) binom(c−d,d) ≤ F_c(c−d)/c! ≤ 2^(−d) binom(c−1,d).

For d≤2τ the ratio to (c/2)^d/d! is 1+o(1) uniformly by d²/c→0. For the other factors, the logarithmic correction to −dΛ from powers (1−d/k)^(Σ m_i) is O(Λ d²/k). The relative occupancy correction is O(d Σ((1+λ_i)exp(−λ_i)+1/k)). Both tend to zero uniformly on this range. Hence W_d=(1+o(1))(τ/2)^d/d! there.

Globally the upper coefficient bound and the uniform adjacent ratio 1+o(1) give W_d≤[(τ/2)exp(o(1))]^d/d!. The sum over d>2τ is o(exp(τ/2)) by a Poisson Chernoff bound, since its mean is (τ/2)(1+o(1)). All nonmaximal lanes at any d lose at least one big-block visit and are bounded by O(exp(−min λ_i)) times that d's maximum lane, again by the uniform adjacent ratio. These estimates give both the relative count and total variation result. This is a relative statement even if the two underlying coverage probabilities tend to zero.

## Archive splices

* [Balanced valuation forest](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-valuation-forest-five-chart-obstruction.md): charts must retain the actual matching before summing budgets. Here distinct singleton-switch images are kept by their resulting label size, which improves the relative bound from polynomial to exponential in the load.
* [Cycle supply after marking](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bounded-cycle-residue-holes-after-marking.md): preserving a generated group does not mean every requested slot can be occupied. This proof keeps the coverage probability itself, even in a rare-event region.
* [Balanced low digit and cycle wire](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-low-digit-cycle-wires.md): using a prescribed slot balance creates a literal cost invisible to a coarse scalar presence test; here the growing deficit has a separate Poisson law.
* Read [Plasma odd_first_visits L174–237](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/odd_first_visits.tex#L174-L237): unit restrictions modify the support of the odd-depth minimum. Like the distinction between nonempty and unconstrained labels, conditioning changes feasibility, but this is not a Collatz implication.
