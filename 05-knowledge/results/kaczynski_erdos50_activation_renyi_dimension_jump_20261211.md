# The growing-prime model has a sharp Rényi dimension jump at order one

2026-12-11. Euler's typical-scale estimate gives Shannon dimension 1 for the accelerated independent log-totient law. That does not control positive moments of cell masses. In fact **every Rényi order greater than one has dimension zero**, while every positive order ≤1 has dimension one.

Use t_p=log log p, independent probabilities q_p=a(t_p)/p as in the activation notes, and Z=Σ B_p log(p/(p−1)). Let x₀ be the deterministic contribution of the finitely many always-selected primes, if any. With t=log log(1/h) and A(t)=∫^t a(v)dv, the endpoint mass satisfies the sharper exact relation

    −log μ([x₀,x₀+h]) = A(t)+C+o(1)       (h↓0).

Indeed any nondegenerate selected prime p≤1/h contributes log(p/(p−1))>1/p≥h. Thus the event requires all such prime marks to be absent. Conversely, conditional on that absence, the independent remaining tail is ≤h with probability 1−o(1), since its mean is O(a(t) h/log(1/h))=o(h). The prime upper bound proof is the same as in the activation hazard note: sum on [1/h,1/h²] by partial summation, and bound the larger range by the convergent all-integer tail. Take the log of the blank-prefix probability and apply weighted Mertens to recover A(t)+C+o(1). This constant can include finite starting choices. The proof does not require choosing any exceptional subsequence of h.

For the usual h-grid law with cell masses m_j(h), write H_q=(1−q)^(-1) log Σ_j m_j^q for q≠1 and the Shannon entropy at q=1. All limits below are taken as h↓0.

* For 1<q<∞, one or two adjacent cells carry the endpoint mass. Some cell therefore has mass at least exp(−A(t)−O(1)). Hence 0≤H_q≤[q/(q−1)](A(t)+O(1))=o(log(1/h)). At q=∞ the same argument bounds min-entropy by A(t)+O(1).
* For 0<q<1, entropy monotonicity gives H_q≥H₁, and Euler's typical-cell theorem gives H₁/log(1/h)→1. The matching upper bound holds even on unbounded support: partition the cells into unit-length bins. Z has finite positive exponential moments since Σ_p q_p(exp(θ log(p/(p−1)))−1) converges for each fixed θ. The total mass in unit bin j is thus O(e^(−j)), while there are O(1/h) cells per bin. Concavity gives Σ m_j^q≪_q h^(q−1)Σ_(j≥0) exp(−qj), yielding H_q≤log(1/h)+O_q(1). Assign cells to bins by their left endpoint to avoid splitting them, adjusting the exponential tail by a constant only.

Thus typical logarithmic mass exponent 1 is compatible not only with strict Hausdorff singularity, but also with the lowest possible correlation dimension D₂=0. In particular the activation-law heavy tails cannot be treated by a uniformly positive Fourier energy exponent, even in a growing-rate regime where Shannon dimension saturates. None of this establishes the pointwise derivative of the unweighted totient law.
