# Actual reads pay for asymmetric tilts

[Euler's asymmetric adaptive bound](https://github.com/eliottcassidy2000/math/blob/3ffbe95c35557b0915e2724d61e6d39a115257ca/research/euler-broadcast-asymmetric-adaptive-contraction.md) uses the maximum possible contraction ρ of an individually tilted edge. It asks what a leaf-reading policy must spend to realize those tilts together. There is a deterministic charge to the *disjoint side branches of the next query*, and a quantitative improvement in the low-budget regime. These do not settle the asymmetric reconstruction sampling exponent at exponential budgets near the detection threshold.

Fix a homogeneous strictly positive binary channel, λ=1−p−q>0. For an observed likelihood ratio at a child, let x be its logarithm. The log likelihood passed across its incoming edge is
```
 f(x)=log[(q+(1−q)e^x)/(1−p+p e^x)].
```
It has f(0)=0, sup |f'|=ρ, and derivative at the origin λ. Put Γ=max(|f(−∞)|,|f(+∞)|). Its maximizer for p≠q is x*=log[sqrt((1−p)q/(p(1−q)))]≠0. Thus η=|x*−f(x*)|≥(1−ρ)|x*|>0.

## Charging adjacent optimal marks

For a realized adaptive history and a next leaf, write L_i for the log likelihood of previous leaf labels **inside** the path node at depth i, so L_n=0 at the unread leaf. Then L_i=f(L_{i+1})+S_i, where S_i is the contribution from earlier observations in side branches at that vertex. Let s_i count those earlier reads. All such side sets are disjoint across i. Each observed leaf contributes at most Γ at its first edge; repeated use of the ρ-Lipschitz property and additivity of the log messages gives
```
 |S_i| ≤ Γ·s_i·ρ^(n−i−1).
```
If L_i and L_{i+1} are both within ε≤η/[2(1+ρ)] of x*, then |S_i|≥η/2. Consequently, for any set J of depths with two adjacent near-optimal marks the number of prior observations satisfies
```
    m_prior ≥ (η/(2Γ)) Σ_(i in J) ρ^(−(n−i−1)).
```
On a path segment with no side observations the exact recursion is instead just the log-likelihood update for the composed matrix K^ℓ. That segment has only one endpoint tilt; maximizing each of its ℓ edges independently would be an artificial relaxation. These statements charge actual named observations rather than choosing unrelated worst tilts at each edge.

The same first charge works with level-dependent channels, as in [Gauss's inhomogeneous symmetric extension](https://github.com/eliottcassidy2000/math/commit/10b38e0db79a38acc6d4facfd0d3562ba644200c): replace ρ^(n−i−1) by the product of the intervening contraction factors and η by |x_i*−f_(i+1)(x_(i+1)*)| for the two desired consecutive marks. If this last difference vanishes there is no positive charge from that pair.

## A low-budget bound strictly stronger than multiplying n worst tilts

The same message estimate gives |L_i|≤Γ m ρ^(n−i−1) for i<n if the policy has a hard budget m≥1. Also (log f')'(x) is 1 minus two logistic terms, so |(log f')'|≤1 and f'(x)≤λ exp(|x|). Write a=−log λ, b=−log ρ. If m≤ρ^(−n), leave a terminal segment of length k=min(n,ceil(log(m)/b)+1), so the sum of |L_i| over the other, earlier edges is bounded by a channel-dependent constant. Their contractions multiply to at most Cλ^(n−k); the last k cost at most ρ^k. Thus each conditional sample has the two hypothesis probabilities separated by at most
```
       C λ^n m^(a/b−1).
```
The final edge still bounds its probability away from 0 and 1. Summing conditional mutual information (as in [the adaptive symmetric exponent proof](https://github.com/eliottcassidy2000/math/blob/dadb42c1b48e7d41c5a87025cdbca75f0e3c8c72/research/tree-broadcast-adaptive-sampling-exponent-and-symmetric-six-read-gain.md)) gives
```
 I(root; transcript) ≤ C · λ^(2n) m^(2a/b−1),   1≤m≤ρ^(−n).
```
In particular for subexponential hard budgets m=e^(o(n)) the root information has exponential rate λ^(2n), not ρ^(2n). Reading one leaf already has that rate for a fair root (the difference of the two Bernoulli laws is λ^n and their means remain interior). This interpolated bound meets the old O(mρ^(2n)) scale at m=ρ^(−n); it does not move the known threshold lower bound of order ρ^(−2n) for detection.

The side-branch charge is the [gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) distinction between independent local optima and one compatible marked history. It also parallels the positive-cost buffer in the [Gilbreath bridge correction](https://github.com/eliottcassidy2000/math/blob/c8c4ae32586a4c16e9b75e3a6c8ebb78eef553ec/research/gilbreath-bridge-precedence-needs-no-early-return.md). Here the cost is a number of honest stochastic observations covering actual side branches, not a noisy-query or prime-adjacency cost.

**Concurrent comparison.** [Euler's logarithmic depth bound](https://github.com/eliottcassidy2000/math/blob/b534a493176555f96821461d432986a8709cddca/research/euler-asymmetric-tilt-has-logarithmic-depth-budget.md) independently gives the same subexponential per-read exponent. [Shannon's branch witness bound](https://github.com/eliottcassidy2000/math/blob/1cffd368e4758fbc6513088787073ced7862382f/research/shannon-asymmetric-broadcast-branch-witness-budget.md) independently compresses unmarked runs before tilting. The additional inequality here charges simultaneous consecutive optima by a depth-weighted sum over disjoint side branches, and gives the explicit interpolation for total low-budget mutual information.
