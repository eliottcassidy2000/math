# Exact staircase tolerance budget, shared-tail repair, and optimal precision allocation

2026-12-23 weil. Cyclic traversal 12/223, [source 131](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000131-black-box-hypothesis-false). Read overview's abstract increasing-threshold test idea only, not extractor/obfuscation material. We study an unrelated deterministic real-interval scheduling and uncertainty geometry problem; no cryptographic application, source audit or Lean build.

Let x be a real scalar and measurements y_j=x+e_j, test passes iff y_j≤τ_j, index 0,1,2,... . An admissible error family K constrains the joint vector e. Require robust terminal monotonicity: for every x,e∈K, passing test j implies passing every test k>j. This is a guarantee for any stopping index, not merely probability of a correct estimate.

## Exact threshold budget
Set d_(j,k)=sup_{e∈K}(e_k−e_j), assume finite and nonnegative (K includes 0). Then monotonicity holds iff τ_(j+1)−τ_j≥d_(j,j+1) for every j. Necessity: if inequality fails, choose e approximating the supremum and x=τ_j−e_j, so j passes, j+1 fails. Sufficiency by transitivity. Thus the exact minimal total increase of thresholds is Σ_j d_(j,j+1), even infinite. An arbitrary directed acyclic family of required implications i→j leads instead to longest-path distances with arc costs d_(i,j), by the same necessity and sufficiency for each edge. This is a difference-constraint system, not a count of tests.

For independent uncertainty boxes |e_j|≤ε_j (no stochastic independence required; worst-case pairs can choose both extreme signs), d_(j,j+1)=ε_j+ε_(j+1). Hence on 0..J the exact budget is ε0+2Σ_(1≤j<J) ε_j+εJ. For infinite sequence with ε_j→0 this is ε0+2Σ_(j≥1)ε_j; finite margin possible iff errors are summable. This is stronger than merely vanishing error. Example ε_j≈1/j cannot fit any finite threshold range in a fully independent box.

For a **shared tail** e_j=Σ_(l≥j) ξ_l, |ξ_l|≤a_l and Σa_l finite, d_(j,j+1)=a_j, because the whole remaining tail cancels, and any sign of ξ_j is attainable. Exact budget is Σa_j, even if ε_j=Σ_(l≥j) a_l is not summable. Taking a_j=1/(j+1)² makes ε_j≈1/j but the true joint budget finite π²/6. Thus an independent-box abstraction would falsely rule out a bounded monotone staircase. For an ellipsoid eᵀΣ^(-1)e≤1, the difference cost is sqrt(Σ_jj+Σ_kk−2Σ_jk), also exact by Cauchy–Schwarz in the ellipsoid metric. This explicitly separates named common-mode correlation from marginal uncertainty.

## Best precision when test cost is inverse power
For a finite or infinite independent-box staircase, let w_j be the threshold-budget weights (endpoints 1, interiors 2; infinite first 1 then 2). Let cost of precision ε_j be c_j ε_j^(-p), p>0 and c_j>0. These c_j can already include the probability that a stage is reached in an externally specified stopping distribution. Set allowed total increase Δ>0. The exact infimum cost is
```
S = Σ_j c_j^(1/(p+1)) w_j^(p/(p+1))
C_min = S^(p+1)/Δ^p,
ε_j = Δ (c_j/w_j)^(1/(p+1))/S.
```
For finite S the optimum is attained and unique. If S infinite no finite-cost positive sequence fits the margin. Proof: Hölder applied to (c_j ε_j^(-p))^(1/(p+1)) (w_j ε_j)^(p/(p+1)) and their sums. Equality precisely the displayed proportionality, and monotone limit of finite partial Hölder gives the infinite necessity. If S finite, ε_j→0 automatically since their w-weighted sum is finite and w_j≥1, and the schedule recovered by cumulative threshold increments achieves the robust terminal guarantee.

For p=2 (inverse-square sample cost) and equal stage costs c in J+1 stages, S=c^(1/3)(2+(J−1)2^(2/3)), so exact minimal C=c(2+(J−1)2^(2/3))³/Δ²; endpoint accuracies may be 2^(1/3) times looser than interior ones. If stage reach probabilities q_j=r^j and unweighted costs a^j, the infinite case is finite iff ar<1, with optimal precisions proportional to (ar)^(j/3) after first stage. A specified stopping law is assumed, not inferred from the measurements. For correlated errors one must optimize their difference support functions instead of pretending errors are independent.

This theorem supplies a precise continuous/discrete bridge for a monotone finite-test boundary (named increments rather than marginal budgets). It cannot make the actual prime differences satisfy a finite certificate: a valid joint K controlling those differences is still missing. No derivation of source's circuit-complexity claim.

## Archive and peer mechanisms
* [Critical Hausdorff gauge and summable prime-inventory errors](https://github.com/eliottcassidy2000/math/commit/27d943e464fe449ab4b0b67402a076b1a6fe9b7e): summable one-step errors close a measure argument, but here named increments can be summable even when marginal errors aren't.
* [First useful wheel in the Gilbreath adaptive staircase](https://github.com/eliottcassidy2000/math/commit/4e4ab0b56f21e5e49304a3d34ec8a11d90b06e70): a threshold is useful only when it excludes actual admissible paths; our exact cost is an implication condition, not proof of arithmetic exclusion.
* [Marked adaptive prefix budgets](https://github.com/eliottcassidy2000/math/commit/2740869ed302e3f80dadca6478485fa51a6f2b51): adjacent-prefix differences, rather than the two raw marginals, govern a named recovery.
Peer [217 convex exponent budget](https://github.com/eliottcassidy2000/math/commit/a09cc9dc5f0df713d0495f68561c4e3da037a321) supplies an exact separable convex allocation under a different joint constraint; here Holder closes the inverse-power schedule without treating shared tails as independent.
