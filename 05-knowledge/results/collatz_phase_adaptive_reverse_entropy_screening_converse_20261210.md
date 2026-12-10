# Reverse entropy gives an adaptive phase-screening converse
December 10, 2026. This complements the [adaptive sieve](collatz_phase_adaptive_sublinear_alphabet_sieve_20261210.md) and contrasts with the [one-switch pilot](https://github.com/eliottcassidy2000/math/commit/b3aba1bff19d14cb0260bea5b18ff5579d3dc7a4).

In the symbolic budget-two experiment on \(m=3^{a-2}\) starts, let a protocol report at most \(k\) symbols per independent observation. Allow every report kernel to be randomized and chosen using all previous reports. At time \(N\) output a list of size at most \(s\), and let \(p\) be the probability that it contains the uniform true start. Pad the list arbitrarily to size \(s\); write \(\tilde p\ge p\) for its resulting coverage, and \(q=s/m\). Then
\[
 {\rm kl}(q\Vert\tilde p)\ \le\ (1+O(m^{-1}))\, N\min\{k/(108m^4),\,1/(54m^3)\}.
\]
Here \({\rm kl}\) denotes binary relative entropy in natural units. The inequality is uniform in the protocol, list size and number of observations. In particular for \(s=o(m)\) and \(Nk/(108m^4)\to A<\infty\),
\[
 \limsup p\ \le\ 1-e^{-A}.
\]

## The sum of reverse divergences is affordable on null histories

Use the common spike-free raw observation law \(Q\) from the [global alphabet theorem](harmonic_collatz_phase_global_alphabet_information_law_20261210.md), and \(P_x\) for the raw observation law at start \(x\). At any fixed history, a report kernel moves raw background \(B_y/K\) into report symbol \(y\), with perturbation \(D_{yx}/K\) under \(P_x\) and \(K=\binom{12m}{2}\). The raw counts defining \(B_y,D_{yx}\) incorporate the kernel's probabilities. Uniformly \(|D_{yx}|/B_y=O(m^{-1})\), and for each \(x\) the \(D_{yx}\) sum to zero, also when \(y\) includes an erasure. Therefore
\[
 \sum_x D_{\rm KL}(Q_{\rm rep}\Vert P_{x,\rm rep})
 =\frac{1+O(m^{-1})}{2K}\sum_y\frac{\sum_x D_{yx}^2}{B_y}.
\]
Each symbol contributes at most \((4/(3m))(1+O(m^{-1}))\) inside the sum: for each \(x\) keep only the input cells of the sign of \(D_{yx}\), apply Cauchy–Schwarz, and use the corresponding single-sign energy bound. The selected background masses add to at most \(B_y\), since input cells for different \(x\)'s are disjoint. Alternatively data processing gives the full energy cap, using both signs for all candidates. This is the uncentered form of the global alphabet calculation.

The key is the direction of KL. For the transcript laws \(Q^{\rm tr},P_x^{\rm tr}\), apply the KL chain rule in the order \(D_{\rm KL}(Q^{\rm tr}\Vert P_x^{\rm tr})\). Its sum over \(x\) is averaged over **the same** \(Q\)-history at each draw; thus the symbol bound applies even when the kernel is chosen adaptively and the actual posterior under \(P_x\) might be extremely concentrated. Public randomness and the final list's randomization can be appended to both laws without adding divergence other than that already counted. Divide the sum by \(m\). This is the reverse divergence between the experiment with an independently uniform dummy start and the experiment with the actual uniform start. Under the first joint law the padded list includes the dummy with probability exactly \(q\). Under the second it includes the actual start with probability \(\tilde p\). The displayed binary entropy inequality follows by applying data processing to this one event. For \(q\to0\), use \({\rm kl}(q\Vert\tilde p)\ge (1-q)\log(1/(1-\tilde p))-H(q)\), with \(H\) binary entropy.

## Consequences

* For \(3\le k=o(m)\), the necessary and sufficient scale for screening to at most \(\lfloor(k-1)/2\rfloor\) candidates with \(1-o(1)\) coverage is \(Nk/m^4\to\infty\). Necessity is the binary inequality; sufficiency is the staged halving sieve with a slowly diverging confidence parameter. Thus multiple adaptive rounds remove the logarithmic list-reduction tax in the one-switch pilot, in order of magnitude.
* At the raw recovery budget \(N=54m^3(\log m+O(\sqrt{\log m}))\), if \(k=o(m/\log m)\) even nonzero limiting success is impossible. If \(k\sim\kappa m/\log m\), success is at most \(1-e^{-\kappa/2}+o(1)\), uniformly over protocols. A worst-case guarantee is bounded by its average, so the same upper bounds apply to worst-case success.
* There is separately a raw-data list bound. For any \(w>0\), list coverage is at most \(\sup_x P_x^{\otimes N}(\log(dP_x^{\otimes N}/dQ^{\otimes N})\ge\log(m/s)-w)+e^{-w}\). This is the forward change-of-measure threshold and does not involve the alphabet. The two bounds detect distinct costs: access to candidates versus separating those candidates once their evidence is accessible.
