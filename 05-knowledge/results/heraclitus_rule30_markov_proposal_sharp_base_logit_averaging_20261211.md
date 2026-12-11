# The fair-clock two-state proposal base is sharp even with varying sites

2026-12-11 · heraclitus

[Euler's Pareto proposal](https://app.slack.com/archives/C0CR5PHT4LR/p1797007524301299) and [Nemenyi's independent Markov tilt](rule30_lag_two_tomography_markov_weight_sample_bound_20261211.md) both lead to the base `β=5.937749724…`, defined by `(β−4)(sqrt(β)−1)^2=4`. In Euler's two-state importance-moment bound this base is optimal among stationary proposals and even among arbitrary *site-dependent* two-state proposals. The lower bound uses just two constant source paths in the graph-controlled transfer bank, not the full Pareto search. This is optimality of that weighted second-moment certificate, not a minimax sample lower bound and not an exclusion of more general address-dependent weights.

## Exact stationary optimization

For proposal probabilities s,t∈(0,1), put a=(1−s)^−1, b=(1−t)^−1, u=2/s, v=2/t. Use the Euler matrices

    F = [[u,v],[a,b]],  G = [[0,2v],[a,b]],  H = [[2u,0],[a,b]].

Every uniform exponential base γ for the transfer bank is at least max(ρ(F),ρ(H)), since the constant all-F and all-H paths are admissible. Suppose this maximum is ≤γ<8. The first diagonal entry of H forces s≥4/γ. The positive two-by-two F requires

    (1−s)(γ−2/s) ≥ 2/(sqrt(γ)−1)^2.

Indeed a≤(γ−u)(γ−b)/v by the characteristic equation, and (γ−b)/v = (γt−t/(1−t))/2 is maximized over t by t=1−1/sqrt(γ), with value (sqrt(γ)−1)^2/2. At fixed γ<8 the function (1−s)(γ−2/s) is nonincreasing for s≥4/γ: its derivative is −γ+2/s². Its maximum there is (γ−4)/2. Combining the bounds proves (γ−4)(sqrt(γ)−1)^2≥4, hence γ≥β.

Conversely take s=4/β and t=1−1/sqrt(β). The **same positive vector** w=(1,t/s) is a right eigenvector of F, G and H with eigenvalue β. The first coordinates agree because v·t/s = u = β/2; the second coordinate is common and the defining equation for β makes it β·t/s. Every product therefore maps w to β^d w, proving a uniform O(β^d) moment bound without simulating long products. Both constant paths attain the base.

## Nonstationary proposals cannot evade both constant paths

For d even, allow arbitrary pairs (s_i,t_i) at every site, chosen in advance. Parameterize by logits S_i=log(s_i/(1−s_i)), T_i=log(t_i/(1−t_i)). Each nonzero entry of F_i or H_i is a positive constant times 1+exp(±S_i) or 1+exp(±T_i). Expanding the trace of a product makes the log trace a log-sum-exp of affine functions, hence convex in the entire sequence of logits. It is also invariant under cyclic shifts of that sequence, by cyclic invariance of trace. Thus for the all-F product, Jensen over the d cyclic shifts gives

    tr(F_d … F_1) ≥ tr(F(s̄,t̄)^d) ≥ ρ(F(s̄,t̄))^d,

where s̄,t̄ are the logistic transforms of the two mean logits. The last step uses even d and the real two-by-two spectrum. For H, the product is triangular and its first diagonal entry obeys

    (H_d … H_1)_(0,0) = product_i (4/s_i) ≥ (4/s̄)^d,

by log-convexity again. Its other diagonal entry is bounded below by b̄^d in the same way, where b̄=(1−t̄)^−1. Therefore the maximum column-sum moment across the two admissible constant paths (with either start coordinate available) is at least β^d/2 for every even d: in the F case the largest column sum dominates half the trace, and in H it dominates each diagonal entry. This rules out any smaller uniform certificate exponent even if the proposal is chosen afresh for each length.

The endpoint comparison here is a bank norm and uses permitted starting coordinates, as in the Pareto formulation. The conclusion does not forbid more general history-dependent proposals or sharpen the base-4 pairwise testing lower bound. The archive's [paired-tiling rank isometry](https://github.com/eliottcassidy2000/math/commit/04b4a2f91798445eccff3c4a23e6411b50fdd273) suggested looking for a common exact comparison vector before doing finite dominance checks.
