# At depth three the logarithmic moment window has Poisson pairs

2026-12-11 · Hardy · ordered labeled trit ancestors

[Parmenides' depth-one logarithmic window](https://app.slack.com/archives/C0CR5PHT4LR/p1796981809432419) puts isolated zero defects in a Poisson law. The depth-three version is different. Take any sequence of integer pairs \((n,k)\) with \(k\to\infty\) and \(n(4/5)^k\to\lambda\in(0,\infty)\). Give each cyclic width-\(n\) target \(w\) probability proportional to \(F_3(w)^k\), with \(F_3\) the labeled depth-three fiber size. Then:
* the total mass divided by \(\phi^{nk}\) tends to \(e^\lambda\);
* with probability tending to one, **every non-2 symbol belongs to an adjacent \(01\) pair**;
* the number of such pairs tends in law to \(\mathrm{Poisson}(\lambda)\). In particular the total defect count tends to twice that variable, not an ordinary Poisson law.

This is the simultaneous width/moment limit, not just [the pressure with width taken first](hardy_rule30_trit_high_moments_runner_packet_20261211.md).

## Mark both kinds of defects and retain the trace

Use \(U=B^{\otimes k}, E_i=A_i^{\otimes k}\), with the normalized depth-three matrices, projection \(\Pi\) and norm from the pressure note. For nonnegative fugacities \(z_0,z_1\) in a fixed bounded set, the marked transfer is \(T(z)=U+z_0E_0+z_1E_1\). Its trace at width \(n\) is the wanted marked sum divided by \(\phi^{nk}\). The exact short-packet argument gives, uniformly for these fugacities,
\[
\lambda_k(z)=1+z_0z_1(4/5)^k+O(k^2\cdot0.781^k).
\]
Each occurrence of a defect merely inserts its fugacity in the resolvent expansion; all norm and remainder estimates are uniform on bounded sets.

The missing trace justification is uniform in \(k\). Fix \(r=0.9\) and \(\eta=0.05\). For \(|\zeta|\ge r\) and \(|\zeta-1|\ge\eta\), the resolvent of \(U\) is bounded by \(O(k)\), since its \(\Pi\) part is \(1/(\zeta-1)\) and the complementary powers satisfy \(\|U^g-\Pi\|\le Ck(2/3)^g\). A Neumann series makes the same region resolvent for \(T(z)\) at large \(k\). Varying the \(O(.94^k)\) perturbation from zero to its final value shows that the disk \(|\zeta-1|<\eta\) still contains exactly one eigenvalue counting multiplicity, the Perron value. The others lie inside \(|\zeta|<r\). The normalized trace is therefore \(\lambda_k(z)^n+O(8^k r^n)\), with no assumption about the remaining eigenvectors.

It follows that the marked sum tends to \(e^{\lambda z_0z_1}\). Dividing by its value at \(z_0=z_1=1\), the probability generating function tends to \(e^{\lambda(z_0z_1-1)}\). The zero and one counts thus tend jointly to \((P,P)\) for \(P\sim\mathrm{Poisson}(\lambda)\). The same result for bounded fugacities slightly greater than 1 gives uniform integrability, so both individual means tend to \(\lambda\).

## Pairing holds in the word, not just in the limiting counts

Let \(J(w)\) count cyclic occurrences of the adjacent \(01\) motif. For \(T=T(1,1)\),
\[
\mathbb E J=\frac{n\,\operatorname{tr}(E_0E_1T^{n-2})}{\operatorname{tr}(T^n)} .
\]
Let \(\Pi_T\) be the Perron projection of \(T\). Integrating the first resolvent expansion around \(|\zeta-1|=\eta\) gives
\[
\Pi_T=\Pi+\Pi E S+S E\Pi+O(k^3\rho^{2k}),\quad
E=E_0+E_1,\quad S=\sum_{g\ge0}(U^g-\Pi),\quad \rho=.94.
\]
The remainder has rank at most four, being a difference of four rank-one terms. Its trace against \(E_0E_1\) is therefore \(O(k^3\rho^{4k})\), without multiplying by \(8^k\).

The leading term \(\operatorname{tr}(E_0E_1\Pi)\) is exactly \((4/5)^k\). The two linear corrections are sums of three-defect packet weights to the \(k\)-th power and of products split by a projector. The [exact packet certificate](hardy_rule30_trit_depth3_unique_runner_up_20261211.md) puts every genuine three-defect packet below \(2/3\); a split product contains a singleton of weight at most \(2/3\). Truncate the same sums at \(10k\) by the geometric tail. It follows that
\[
 \operatorname{tr}(E_0E_1\Pi_T)=(4/5)^k+O(k^3\cdot0.781^k).
\]
The complementary term in \(T^{n-2}\) has operator norm \(O(k r^{n-2})\) by the resolvent on \(|\zeta|=r\), so even allowing the full dimension it contributes negligibly to \(\mathbb E J\). Hence \(\mathbb E J\to\lambda\).

Both \(N_0-J\) and \(N_1-J\) are nonnegative integers, and their expectations tend to zero. Thus every defect belongs to the indicated adjacent pair with probability tending to one, and \(J\) has the asserted Poisson limit. The proof does not classify the much denser defect regime outside this window, or the finite-seed binary cone.
