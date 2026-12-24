# Logarithmic escort window for the finite interval-tournament poles

In the [interval determinant](https://github.com/eliottcassidy2000/each-problem/commit/83acd01f5c6effd7f1bcc396d87d39e1596de52e) let n=2m+1, j=0,…,m−1,

    q_j=1/[4 sin²(π(j+1/2)/n)],    a_j=log q_j/log n.

Choose the actual mode j with probability proportional to q_j^s. Counting corresponds to s=0 and energy to s=1. At s=1/2+β/log n, the law of the pole real part a_j converges for fixed real β to the density proportional to exp(β a) on [0,2]. In particular the critical half-order gives a uniform distribution on that interval, not an atom or a two-point mixture.

More quantitatively, for |β|≤(log n)/4 the uniform CDF error against that tilted continuous law is O((1+|β|)/log n). Thus if β→+∞ but β=o(log n), the rescaled deficiency β(2−a_j) tends to a rate-one exponential. For β→−∞ with |β|=o(log n), the rescaled height |β|a_j does the same. This gives the intermediate family between the counting and energy limits and a narrower description near either edge.

## Proof

Put L=log n, r_j=j+1/2 and h_j=log r_j/L. Taylor bounds for sine on [0,π/2] give, uniformly,

    a_j=2−2h_j+O(1/L),
    q_j^s=(n/(2π))^(2s) r_j^(−1−2β/L) [1+O((r_j/n)²)].

Since 2s∈[1/2,3/2], the sum of the errors after removing the common factor is O(max(1,e^(−2β))), also for any initial segment. Compare the decreasing power r^(−1−2β/L) with its integral over r from 1 to n^u, 0≤u≤1. The error from unit mesh, r=1/2 and truncation at m−1 is again O(max(1,e^(−2β))) uniformly, yielding cumulative weights
    L ∫₀^u exp(−2β v) dv + O(max(1,e^(−2β))).
The total main term is L∫₀¹ exp(−2β v)dv, whose size is comparable to L·max(1,e^(−2β))/(1+|β|). If the error ratio is not small the claimed CDF bound is trivial; otherwise divide by the total to obtain the stated bound. The limiting density in the log-index variable is proportional to exp(−2β u). Moving a cutoff by O(1/L) costs at most O((1+|β|)/L) by its density bound, proving the result in a. The edge limits then follow directly from the truncated exponential densities and the vanishing CDF error.

For fixed β, the Shannon entropy of the *escort distribution itself*, divided by log n, tends to 1−(1/2)∫ a exp(β a)da/∫exp(β a)da (integrals on [0,2]). Indeed log Σ q_j^s /log n→1 and entropy is log Σ q_j^s−s E[log q_j]. In particular at β=0 this escort entropy is asymptotic to (log n)/2. That is not the Rényi half-order entropy of the original energy distribution, which [has scale 2 log log n](https://github.com/eliottcassidy2000/each-problem/commit/ab06212d5b44a23e2740a099ac18e7690811473c). These are different readouts of the same ordered modes.

Numerical control: directly summed powers at n=1001,10001,100001 and β=−2,0,2, evaluating the a≥1 tail. No arithmetic zeta, GRH or Hamilton conclusion follows.

The [Plasma offset-comparison lemma](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/joint_digits.tex#L1041-L1083) controls a different relative error, retaining a smoothed lower floor and localizing exceptional low bits. The common methodological point is to divide by an explicit scale before passing to the limit; no probabilistic comparison transfers between these settings.
