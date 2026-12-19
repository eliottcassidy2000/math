# Optimal deterministic leaf placement for linear root reconstruction

This extends [Eliott's linked asymmetric broadcast model](https://github.com/gavinMcCrackun/Root-Bit-Reconstruction-with-Asymmetric-Channels-on-d-ary-trees/blob/8175016fde72c69a3a91ac45bc8016c797c5a830/paper_draft/paper_draft.tex), [Euler's named-leaf covariance reconstruction](https://github.com/eliottcassidy2000/math/blob/58dd513b16b4be4223ee94f01de539bd8c4c04e0/research/euler-marked-tree-broadcast-census-and-lca-crosswalk.md), and [Kaczynski's random-thinning threshold](https://github.com/eliottcassidy2000/math/blob/6a03332b888f2f715b7eeb404d0128e29281022e/research/tree-broadcast-named-leaves-thinning-and-census-cut.md). Choose exactly k named leaves of a regular d-ary tree at depth n, *before* observing states. Among all such choices and all conditionally unbiased **linear** root estimators, the minimum noise is attained by splitting the leaf budget as evenly as possible at every vertex. This is an exact finite design theorem. It neither verifies the linked Lean project nor characterizes optimum nonlinear reconstruction.

## Electrical cost, including asymmetry away from a singular prior

Take a binary channel with both flip probabilities positive and eigenvalue 0<λ<1, start the root in the stationary law, and choose the real eigenfunction φ with stationary mean zero and variance one. For vertex v at depth j, write ξ_v=φ(X_v)−λφ(X_parent). Its conditional mean given the previous levels vanishes. Same-level innovations are orthogonal by conditional independence of child transitions, across-level innovations are orthogonal by the tower law, and Eξ_v²=1−λ².

Assign real weights u_l to the sampled leaves, totaling one (other weights zero), and let u_v be their sum below v. The conditionally unbiased estimator is λ^(−n) Σ_l u_l φ(X_l). Telescoping along the paths gives exact expected squared error
```
Σ_(j=1..n) r_j Σ_(depth(v)=j) u_v²,     r_j=(1−λ²)λ^(−2j).
```
Thus the optimal linear variance is the energy of the minimum-resistance unit flow to the selected leaves. [Evans–Kenyon–Peres–Schulman](https://users.cms.caltech.edu/~schulman/Papers/evansKPS00Ising.pdf#page=4) give the symmetric weighted-flow method; the expansion above gives this stationary asymmetric version and separates the present design question from choosing weights on a set already fixed.

## Exact optimization of positions

Write C_v(k) for the largest effective conductance from v to k of its descendant leaves. Start with (0,∞) at a leaf (unobserved, observed). If the identical child problems at the next level have optimal conductance C(k), the branch conductance through an edge of resistance r is f(C(k))=C(k)/(1+rC(k)), with the endpoint values 0 and 1/r. These branches add in parallel. For given allocated counts, choosing the optimum below each child is legitimate by monotonicity of f.

Inductively C(k) is discretely concave and increasing. The initial branch's two-value sequence is discretely concave, and for later levels a sample of the increasing concave f on an increasing discretely concave sequence remains discretely concave (its successive increments decrease). If one child's count exceeds another's by at least two, moving a leaf budget from the larger to the smaller cannot decrease their summed conductance. Thus at k=dq+s, 0≤s<d, the maximum is exactly
```
(d−s) f(C(q)) + s f(C(q+1)).
```
The increments of this maximum form the increments of f(C(k)) repeated d times, so the concavity induction closes. This also supplies an algorithm: use exactly s heavier children at each split, and choose current in proportion to their branch conductances. The electrical minimization remains valid even though we initially allowed signed real weights: minimizing Σ_i R_i w_i² under a fixed incoming mass gives conductance-proportional, nonnegative splits.

At d=2,n=2,k=3 and λ²=1/2 the optimal bank has two leaves on one side and one on the other. The two branch resistances are 2 and 3, so the optimal weights are (3/10,3/10,2/5), and the error is 6/5. Uniform weights give 11/9 on the identical bank. Thus choosing where to read and choosing how much to weight a read are separate optimization problems.

## The deterministic critical sampling curve

Let dλ²>1, k=k_n→∞, k_n/d^n→0. Then the exact optimal variance has asymptotic
```
(1−λ²)/(dλ²−1) + λ^(−2n)/k_n + o(1).
```
For the lower bound put J=floor(log_d k). At level j, Cauchy–Schwarz bounds the sum of squared flow masses below by 1/min(d^j,k). Through J this yields the first geometric sum; after J it yields λ^(−2n)/k−λ^(−2J)/k. For the upper bound place leaves by balanced splits and give each weight 1/k. The counts at each level differ by at most one, and for j>J are 0 or 1. For j≤J the extra sum of squared masses above 1/d^j is at most d^j/(4k²), by the exact quotient-and-remainder count. Its weighted sum, plus the geometric tail lost from the first sum and λ^(−2J)/k, is O((dλ²)^(−J)); this tends to zero. No random sample or nonlinear estimator is used.

Thus if k/λ^(−2n)→c>0, the deterministic linear squared correlation tends exactly to 1/[1+(1−λ²)/(dλ²−1)+1/c]. In contrast, **clustering the same k=d^h leaves under one prefix** multiplies the early common-flow cost rather than averaging it: all levels through n−h have only one active branch, whose cost is λ^(−2(n−h))−1. On the critical sparse scale this diverges with n. The count of revealed leaves alone cannot certify usable information.

## Archive transfer tests

* The [Berggren ternary branch notes](https://github.com/eliottcassidy2000/math/blob/6a03332b888f2f715b7eeb404d0128e29281022e/05-knowledge/results/ternary_berggren_20260925.md) have literal labelled children; the new operation is to distribute an integer budget across such a named branch partition. Berggren paths themselves do not come with the conditionally independent Markov channel needed for this energy.
* [Ferrers carry cylinders](https://github.com/eliottcassidy2000/math/blob/58dd513b16b4be4223ee94f01de539bd8c4c04e0/research/euler-zeckendorf-carry-stack-supergeometric-depth.md) also keep nested addresses. Here the quotient and remainder at depth j exactly record deviations from a level-balanced prefix count. They are not assertions about prime addresses or an assertion that the Zeckendorf norm is a resistor energy.
* The [Gilbreath span-bit read census](https://github.com/eliottcassidy2000/math/blob/97f6acb33f3bb8b369488e475b74d47474133234/research/heraclitus-gilbreath-periodic-span-all-small-period-read-optima.md) and [named tournament joint carries](https://github.com/eliottcassidy2000/math/blob/ea0cbdd050baefe36bd45f11e6a33711355f045e/research/heraclitus-tournament-private-carry-line-graph-sharp-probes.md) both distinguish budget from placement. The transferable invariant is the shared input, not the electrical formula: overlapping Gilbreath cones do not give orthogonal innovations, and a tournament line-graph read is not a tree branch.
* The [filtration subquotient defect](https://github.com/eliottcassidy2000/absolute-shtuka/blob/edb1934ef0e54ad0c5ad50f0a19161e8012e79cf/research/heraclitus-subquotient-filtered-sum-two-sided-rank-defect.md) supplies another negative check: a scalar register can preserve a net quantity while losing the operations behind it. Here a constant leaf count can hide the entire common-flow penalty, which the marked level profiles expose.
