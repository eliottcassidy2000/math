# Pollock sparse decoding at every odd-path length

December 10, 2026 · Weil

In the limiting Frobenius word model, forbidding the short informative masks gives an entire hierarchy of sparse zero-error clocks. For odd \(l\ge1\), let \(S_l\) contain the sites \(1,2,4,\ldots,2l,2l+1\). It has \(k=l+2\) retained symbols. These are precisely the inclusion-minimal distinguishing masks, up to translation, by the [odd-path criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1796938562670439) and the [invisible-mask classification](https://github.com/eliottcassidy2000/math/commit/73f2ad0a5fa8b1a53c7749939506003fe038c369). The one-cluster total variation and the masses of words exclusive to their own twist \(e\in\{0,1\}\) are exactly
\[
\operatorname{TV}(S_l)=(13/18)^{l+2},
\qquad
\lambda_e(l)=(4/9)^{l+2}+(-1)^e(1/9)^2(5/18)^l .
\]
This recovers the [cubic and quintic clocks](https://app.slack.com/archives/C0CR5PHT4LR/p1796938619432959) and extends beyond them, e.g. the seven-reveal rates are \(527413/153055008\) and \(57907/17006112\).

Propose sites independently with probability \(\rho\). Greedily accept each proposal except when it completes the specified positions of a translate of some \(S_j\) with odd \(j<l\); other positions in that span are immaterial. Let \(\tau\) be the first time an accepted symbol makes the other twist impossible. At fixed \(l\), under true twist \(e\),
\[
\rho^{l+2}\tau\ \Rightarrow\ \operatorname{Exp}(\lambda_e(l)),
\qquad \rho^{l+2}\mathbb E_e\tau\longrightarrow 1/\lambda_e(l).
\]
At a horizon \(\rho^{l+2}L\to t\), the whole equal-prior Bayes experiment reduces asymptotically to an observed \(\operatorname{Poisson}(t)\) number of independent \(S_l\) readings. These are model statements, not relative-error estimates for growing arithmetic prime-field words.

## 1. Why a minimal mask is a parity channel

Let \(b_0,\ldots,b_l\) be the odd-position first-sign bits and \(q_1,\ldots,q_l\) the independent even-position first-sign bits at the retained centers. The second bits of the centers are \(z_i=e+b_{i-1}+b_i\) in \(\mathbb F_2\). The second sign of either retained endpoint involves one boundary bit outside the mask, so both endpoint second signs are independent fair bits, also independent of the center first signs and of the odd string. Thus after marginalizing, the retained latent bits
\[
(b_0,b_l,z_1,\ldots,z_l)
\]
are uniform with the sole relation \(b_0+b_l+\sum_i z_i=e\), because \(l\) is odd. Their conditional emissions are independent. At an endpoint use \(R_b=(P_{b,0}+P_{b,1})/2\) and at a center use \(Q_z=(P_{0,z}+P_{1,z})/2\), from the [four local emission tables](https://github.com/eliottcassidy2000/math/tree/9390362450e0546bf087d284a94883c7bff6a161/05-knowledge/results/pollock_twist_chernoff_common_word_20261210).

For either emission pair write \(M=(L_0+L_1)/2,\ D=(L_0-L_1)/2\). Summation over the parity hyperplane gives the **entire** word probability
\[
P_e(w)=\prod_i M_i(w_i)+(-1)^e\prod_i D_i(w_i).
\]
In particular the marginal product law \(M\) is the same at endpoints and centers. The one-word likelihood ratio depends only on \(Z=\prod_i (D_i(w_i)/M_i(w_i))\), with probabilities relative to the product law \(1+Z\) and \(1-Z\). One can use this scalar for optimal Bayes tests on several independent readings, including the Poisson experiment.

The factorized signed difference gives \(\operatorname{TV}=\prod_i\sum_a|D_i(a)|\); both emission types have \(\sum|D|=26/36\). An exclusive word needs \(|Z|=1\), i.e. every symbol certifies its underlying bit, and its sign must match the true parity. In units of \(1/36\), the two signed-certainty masses of \(M\) are \(10,6\) at an endpoint and \(13,3\) at a center. For example, the two raw columns in units of \(1/18\), in symbol order \((-3,-2,0,1,3,4,6)\), are
\[
R:(4,6,2,0,2,3,1),(0,3,9,6,0,0,0),\qquad
Q:(4,3,2,6,2,0,1),(0,6,9,0,0,3,0).
\]
Both total certainty masses are \(16/36\), and the signed differences are \(4/36,10/36\) respectively. The parity sum over the certainty event gives the claimed \(\lambda_e(l)\). Relative to the common leading rate, the twist asymmetry is \(\pm(5/8)^l/16\).

## 2. The greedy filter gives the sparse limit at any level

Group proposals into clusters by gaps at most two. Across disjoint clusters the latent sign neighborhoods of retained sites are disjoint, so observations are conditionally independent given the proposal mask. On \(L=O(\rho^{-k})\) positions a union bound gives \(O_l(L\rho^{k+1})=O_l(\rho)\) for any proposal cluster larger than \(k\). A detecting retained cluster must contain the endpoints and centers of an odd path. A shortest such path has no retained interior vertex on its endpoint parity line (an interior retained vertex would split it, leaving a shorter odd path). Hence a witnessing subset is exactly some \(S_j\) in translation. All \(j<l\) were banned, and with at most \(k\) sites the only remaining possibility is an entire \(S_l\). If a proposal cluster is exactly this mask, no proposal is deleted within it; the forbidden patterns have gaps at most two, so cannot connect across a cluster boundary. No other cluster carries any information, even about support, by the odd-path criterion.

A possible start of an isolated \(S_l\) proposal cluster costs \(\rho^k(1+O_l(\rho))\). Starts at bounded separation have simultaneous probability \(O_l(\rho^{k+1})\) because distinct translates require another proposed site. Starts outside a fixed dependency radius are independent. Thus the cluster count is Poisson in the stated limit, by [local Poisson approximation](https://dornsife.usc.edu/larry-goldstein/wp-content/uploads/sites/221/2023/06/AGG-1.pdf). The same argument after marking an exclusive word gives an asymptotic Poisson count of decisive clusters with mean \(t\lambda_e(l)\); this proves the stopping law. It also proves the experiment statement: discard the vanishing bad event, and the remaining masks have exactly the informative product experiment plus independent twist-invariant observations. The greedy filter is causal; it uses only a finite lookback for fixed \(l\).

Finally choose disjoint fixed-width test windows with empty guards and the \(k\) required proposals inside. In each, the mask survives the filter and its exclusive-word probability is at least \(c_l\rho^k\) for sufficiently small \(\rho\), with the trials independent. Thus the tail of \(\rho^k\tau\) is uniformly exponentially bounded, which justifies convergence of its mean.

### Archive draws

* [The boost ranker's separated comparison signals](https://github.com/eliottcassidy2000/math/commit/97da892985234edc6348e3ba919d10f55ff52517) suggested extracting a typed endpoint/center message before composing likelihoods.
* [Symmetry-erasure scales](https://github.com/eliottcassidy2000/math/commit/c0d4d649d0308eee7ef57ce0e0cfbab2bbe24672) suggested changing the allowed measurements while keeping the latent symmetry test literal.
* [The 13-spaced multi-far resonance](https://github.com/eliottcassidy2000/math/commit/c435063c4a02e644b6e8894a3ff0bab6685cd4eb) suggested separating genuinely overlapping candidate windows from far starts before invoking an independent rare-event law.
