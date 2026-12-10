# The pinned word programs exactly the drift; two independent Brownian components explain the free law

December 10, 2026. A pathwise companion to the [exact pinned-word mean and CLT](artin_rank_one_fixed_full_residue_quenched_mean_clt_20261210.md). The endpoint extreme laws program where rare repairs occur. In the fixed-address-dimension bulk, one can instead program the **whole deterministic cumulative carry profile**, with a fixed Gaussian noise law around it.

Fix \(p\) and \(d\ge3\), use rank one, and let \(t\to\infty\). Let \(L_t(x)=\sum_{0\le i<\lfloor tx\rfloor}(d-1-C_i)\) on \(0\le x\le1\) be the partial Smith length around the Frobenius clock, with its starting position marked. Write \(a_i\) for the digits of the pinned nonzero output residue and \(D_t(x)=\sum_{i<\lfloor tx\rfloor}a_i/(p-1)\). Then the explicit deterministic path
\[
M_t(x)=\left(\frac d2-1\right)\lfloor tx\rfloor+D_t(x)
\]
differs from the exact conditional mean by \(O(1)\) uniformly over the output word and \(x\). Moreover, for \(\nu_p=(p+1)/(12(p-1))\),
\[
 \frac{L_t-M_t}{\sqrt t}\ \Longrightarrow\ \sqrt{d\nu_p}\,B
\]
in path space, for **every** sequence of pinned words (with a standard Brownian motion \(B\)). Use step paths or linear interpolation; their difference is \(O(1/\sqrt t)\) at fixed \(d\).

Therefore the possible limiting deterministic profiles \(M_t/t\) are **exactly** the absolutely continuous functions \(g\) with \(g(0)=0\) and
\[
                  d/2-1\le g'(x)\le d/2\quad\text{a.e.}
\]
Every such profile can be programmed to uniform \(O(1/t)\) accuracy using only digits \(0,p-1\), while the same Brownian fluctuations remain at the next scale. This is a slope capacity constraint in the bulk, distinct from the pointwise intensity capacity for extreme repairs.

## Prefix identity and the programmable profile

Write \(\rho_i=R_i/(p^t-1)\) for the rotated fractional residue. The local residue equation is \(p\rho_{i+1}-\rho_i=a_i\). Hence
\[
\sum_{i<n}\rho_i=\frac{\sum_{i<n}a_i}{p-1}+\frac{p}{p-1}(\rho_0-\rho_n).
\]
The pinned slice mean of \(d-1-C_i\) is \(d/2-1+\rho_i+O(q^{1-d})\), uniformly over the phase. The endpoint correction and the sum of these exponentially small errors prove the \(O(1)\) mean approximation for every prefix.

For a desired \(g\) subtract the baseline \(g_0(x)=(d/2-1)x\) and put \(G=g-g_0\); it is nondecreasing and 1-Lipschitz. Set the \(i\)-th normalized output digit equal to
\[
 \lfloor tG((i+1)/t)\rfloor-\lfloor tG(i/t)\rfloor\in\{0,1\}.
\]
This gives the approximation by telescoping. If the resulting word is all zero or all maximal, change one digit to make its residue nonzero, at uniform cost \(1/t\). The slope restriction in the reverse direction follows from the bound on each increment of \(D_t\).

The functional limit uses the same open-chain martingale decomposition as the pinned-word CLT. Its telescoping error is bounded **uniformly over prefixes**. The predictable variance over each macroscopic prefix converges in probability to the corresponding linear profile, by the uniform geometric covariance bound and the slice variance \(d/12+o(1)\). Nonnegativity of predictable variance upgrades convergence at fixed rational fractions to uniform convergence after a finite mesh. The martingale functional CLT applies since the increments are bounded at fixed \(d\). The closed-to-open coupling bounds the expected sum of the absolute carry discrepancies by \(O(1)\), so likewise controls the maximum discrepancy across prefixes. This proves the functional limit with no stationarity assumption on the output word.

## Free words: an independent second Brownian motion

Under a uniform noninvariant address with the full-field scalar exclusion, its nonzero residue is exactly uniform on the \(q-2\) admissible words (all except all zero and all maximal). Hence the digit process differs in total variation by \(2/q\) from independent fair base-\(p\) digits. Donsker's theorem gives
\[
 \frac{D_t(x)-\lfloor tx\rfloor/2}{\sqrt t}\ \Longrightarrow\ \sqrt{\nu_p}\,B_1(x).
\]
Jointly, \((L_t-M_t)/\sqrt t\) converges to \(\sqrt{d\nu_p}\,B_2\) **independently** of \(B_1\). Indeed the pinned functional limit holds for every sequence of words, hence uniformly over words for each bounded continuous test functional (otherwise choose a violating sequence). Conditional expectation then factors the two limiting laws. Consequently the free rank-one fluctuation is the sum of independent address noise \(\sqrt{\nu_p}B_1\) and hidden carry noise \(\sqrt{d\nu_p}B_2\). This explains the exact \(d+1\) versus \(d\) variance split at the level of paths, not just total variances.
