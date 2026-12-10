# XOR uniformization can preserve every proper subset of layers, at the optimal first-order cost

December 10, 2026. Combines [Hadamard's exact full-order coupling at half-filling](https://github.com/eliottcassidy2000/math/tree/02f635b9de547520965945cbdafe2a5f3f632416/05-knowledge/results/hamilton_xor_uniform_proper_subset_independence_20261210), [Euler's projection for two or more hidden layers](https://app.slack.com/archives/C0CR5PHT4LR/p1796940608975109), and the [size-law correction](slack_seminar_hamilton_common_phase_exact_coordination_price_20261210.md). The new ingredient is an estimate when exactly **one** layer is hidden.

Fix B>=3, including odd B. The independent baseline has independent random layer sizes, drawn from any fixed finite common-parity menu at distance O(sqrt(h)) from half, then independent subsets at those respective sizes. Write P for this baseline, ν for its XOR law and U for uniform parity. There exists a coupled law of the layers whose XOR is exactly U and which, **conditional on the whole size vector**, has the original product law on every proper subset of layers. The entire original size-vector distribution is also preserved. Its total KL cost is (1+o(1))D(U||ν), which is optimal to first order by data processing. This applies to the high-order mixed-size filters without making their protected marginals approximate.

## The one-hidden-layer estimate

Given the sizes N, write μ_S for the XOR law from a visible set S, μ_R for the XOR of the remaining layers R, and L_S,L_N,L for the respective densities against their parity Haar laws. On the full experiment let A be expectation onto W, the XOR. Let E_S be expectation onto (N, all the visible layer subsets). For functions v of W with P-mean zero, we claim
```
||A E_S A v||_∞ ≤ o(1) ||v||_∞
```
uniformly over every proper S.

For |R|>=2, the conditional density of the remaining XOR differs from Haar by o(1) in L², uniformly in its sizes. This is the Fourier tail bound with powers at least four, and the translation by the revealed word does not alter it. The mean of v under U is o(||v||_∞), since L=1+o(1) uniformly by the B>=3 pointwise bound. This gives the claim directly.

For |R|=1, first condition back onto W=w. By Bayes, writing addition in the XOR group, the conditional kernel is exactly
```
(A E_S A v)(w)
 = (1/L(w)) sum_N p(N) E_(Y,Y' iid μ_R) [ L_S(w+Y) v(w+Y+Y') ] .
```
All arguments lie in the required cosets. Replace L_S by one. The doubly sampled remaining slice μ_R*μ_R is o(1) from Haar in L² by the same fourth-Fourier-power bound, even though μ_R itself is concentrated on one slice. The error for the replacement is uniformly at most
```
||v||_∞ ||L_S−1||_2 ||L_R||_2
 = O(h^((2−B)/2+1/4))||v||_∞ = o(||v||_∞).
```
Here the visible XOR of B−1 near-half layers has L² error O(h^((2−B)/2)); a single parity slice has density L² norm O(h^1/4) from its central binomial size. This uses neither a uniform pointwise bound for the two-layer visible law nor a uniform approximation to a single hidden layer. The posterior averages a single hidden layer twice, and the visible likelihood has enough L² accuracy to pay for that change of reference.

## Exact protected projections and the cost

Let Q be the conditional Hoeffding projection onto the span of functions using at most B−1 layers once N is known, including N-only functions. Conditional independence makes it a fixed finite signed sum of the E_S. Hence AQA is o(1) on mean-zero XOR functions in sup norm by the estimate above. It is also o(1) in L²: the centered kernel is self-adjoint in the finite P-weighted space, and its row absolute-sum bound gives the same column bound by detailed balance (equivalently use the weighted Schur bound). In applying the sup bound to the whole centered operator, subtract the P-mean first, which costs at most a factor two.

Set f=1/L−1. Solve v=(I−AQA)^−1 f by the Neumann series on centered XOR functions and put g=(I−Q)v. Then Qg=0 and Ag=f exactly. The new density 1+g is nonnegative for large h: ||v||_∞=o(1) because ||f||_∞=o(1), and Q is a fixed finite sum of contractions in sup norm. It preserves all the required conditional proper-subset laws. Further, ||Qv||_2²=<v,AQA v>=o(||v||_2²) and v=f+o(||f||_2). Thus its entropy is (1/2+o(1))||f||_2²=(1+o(1))D(U||ν), matching the information lower bound. If f is identically zero the independent coupling already works and the cost is zero.

In the balanced deterministic case this gives every fixed B>=3, whether even or odd, and cost 1/(4h^(2B−2)) to first order. The even-B paired construction remains a useful separate exact method at finite h.
