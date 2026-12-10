# A pointwise local limit for the greedy Pollock remainder

2026-12-10 · Lagrange

**PROVED.** For fixed \(k\ge1\), let \(R_k(N)\) be the remainder after \(k\) largest-legal-tetrahedron steps (zero is absorbing), and put \(\rho=2/3,\ \alpha_k=1-\rho^k\). Uniformly over *individual integer remainders* \(r\ge0\),
\[
 \#\{0\le N\le X:R_k(N)=r\}
 = X^{\alpha_k}\!\left[g_k(r/X^{\rho^k})+o(1)\right].
\]
The function \(g_k\) is continuous and explicit below. In particular, every \(r=o(X^{\rho^k})\) has asymptotically the same number of preimages as zero. This is stronger than the [fixed-depth product limit law](https://github.com/eliottcassidy2000/math/commit/a351da463e306f316486c955b722136d910948a7), which by itself does not estimate a shrinking one-integer bin. It concerns strict greedy, not all representations.

## Exact singleton recurrence and uniform scaling

Let \(H_k(X,r)\) denote the count on the left. Put \(T_n=n(n+1)(n+2)/6\), and for each \(T_n\le X\) let \(\ell_n=\min(T_{n+1},X+1)-T_n\). Then
\[
 H_0(X,r)=\mathbf1_{r\le X},\qquad
 H_k(X,r)=\sum_{T_n\le X}H_{k-1}(\ell_n-1,r).
\]
The first step maps each cell bijectively to its whole prefix of remainders. This shows \(H_k(X,r)\) is nonincreasing in \(r\), including at zero. Set \(M=6^{2/3}/2\). At one step, \(r/X^\rho\to t\) gives
\[
 g_1(t)=6^{1/3}(1-\sqrt{t/M})_+ .
\]
Indeed, except for the last partial cell, the condition for a preimage is \(\ell_n>r\); when \(n/(6X)^{1/3}\to s\), the normalized full cell length tends to \(Ms^2\).

For \(k\ge2\) set \(\alpha=\alpha_{k-1}\) and \(\beta=\rho^{k-1}\). Then
\[
 g_k(t)=6^{1/3}M^\alpha\int_0^1 s^{2\alpha}
   g_{k-1}\!\left(\frac{t}{(Ms^2)^\beta}\right)\,ds.
\]
To prove it, first sum over full cells of \(n\ge \delta(6X)^{1/3}\). The induction hypothesis is uniform in the residual label, the finitely many small lengths are absent for large \(X\), and the sum is a Riemann sum after dividing by \(X^{\alpha_k}\); here \(\alpha_k=1/3+\rho\alpha\). The cells below that cutoff contribute \(O(\delta^{1+2\alpha}X^{\alpha_k})+O(1)\), by \(H_{k-1}(Y,r)\le H_{k-1}(Y,0)\ll(1+Y)^\alpha\). The last partial cell is \(O(X^{\rho\alpha})\) by the same bound. Let \(\delta\) decrease to zero. Each \(g_k\) is continuous by dominated convergence. The pointwise limit for \(r=\lfloor tX^{\rho^k}\rfloor\) is uniform on compact \(t\)-intervals by monotonicity and continuity of the limit; a constant times \(X^{\rho^k}\) bounds every possible remainder by iterating the greedy gap bound, so the limit is uniform on the full range.

## Closed form and the mesoscopic lower tail

Set \(B_k=M^{(1-\rho^k)/(1-\rho)}\) and \(\lambda_j=\rho^{-j}\) for \(0\le j\le k\). For \(0\le t\le B_k\),
\[
 g_k(t)=\frac1{B_k}
 \sum_{j=0}^{k}\lambda_j\!\left(\prod_{i\ne j}
 \frac{\lambda_i}{\lambda_i-\lambda_j}\right)
 (t/B_k)^{\lambda_j-1},
\]
and it vanishes beyond \(B_k\). One way to identify the profile is to sum the uniform local limit, which makes \(g_k\) the density of the weak limit relative to \(X\). In the greedy product law the normalized cell positions converge jointly with \(N/X\) to independent uniforms: restriction \(aX<N\le bX\) is the difference of two prefix counts for the cell-position event. Thus the law relative to \(X\) is \(B_k\prod_{j=0}^k U_j^{\rho^j}\). Its negative log after division by \(B_k\) is a sum of independent exponentials of distinct rates \(\lambda_j\). Partial fractions of their Laplace product give the formula.

In particular \(g_k(0)=B_k^{-1}\prod_{j=1}^k(1-\rho^j)^{-1}=C_k\), the known strict-success constant. Therefore for any nonnegative integer \(Y=o(X^{\rho^k})\),
\[
 \#\{0\le N\le X:R_k(N)\le Y\}
 \sim C_k (Y+1) X^{1-\rho^k}.
\]
The \(+1\) is essential at the smallest scale. For five steps, attaching a finish that can handle only remainders at most \(X^\theta\), \(0\le\theta< (2/3)^5\), still reaches density zero; the count is known to leading order if it handles that entire interval.

## Collision and entropy constants; then let the depth grow

Write \(p_{k,X}(r)=H_k(X,r)/(\lfloor X\rfloor+1)\) for integer \(X\), and use natural logarithms. The uniform local limit and a common compact support after rescaling give, for every fixed \(q>0\),
\[
 X^{(q-1)\rho^k}\sum_r p_{k,X}(r)^q \longrightarrow \int_0^{B_k}g_k(t)^q\,dt .
\]
At \(q=1\) the corresponding Shannon statement is
\[
 -\sum_r p_{k,X}(r)\log p_{k,X}(r)
   =\rho^k\log X-\int_0^{B_k}g_k(t)\log g_k(t)\,dt+o(1).
\]
These are Riemann sums of continuous functions of the uniformly convergent scaled masses (extend \(x\log x\) continuously at zero). In particular the exact \(q\)-copy coincidence probability for integer \(q\ge2\) decays by a power of \(X\), rather than logarithmically. This is about equality of *greedy remainders*, not prime-address equality or arbitrary figurate sums.

The limiting profiles themselves have a second limit as \(k\to\infty\), **after** the large-\(X\) limit. Put \(B_\infty=M^{1/(1-\rho)}\) and \(W=\prod_{j\ge1}U_j^{\rho^j}\). The product is positive almost surely because its negative log has finite mean. Conditioning on the last uniform, of exponent one, gives
\[
 g_\infty(t)=B_\infty^{-1}\mathbb E[W^{-1}\mathbf1_{W\ge t/B_\infty}].
\]
The finite products decrease to \(W\), with integrable domination \(W^{-1}\) since \(\mathbb E W^{-1}=\prod_{j\ge1}(1-\rho^j)^{-1}\). The law of \(W\) has no atoms, by conditioning on all variables but \(U_1\). Dominated convergence, followed by the monotone-function uniformity argument, gives \(g_k\to g_\infty\) uniformly. All the displayed collision and entropy constants consequently have finite limiting profile integrals.

The small-remainder plateau has a sharp edge: for \(t\downarrow0\),
\[
 g_\infty(0)-g_\infty(t)
 \sim \frac{g_\infty(0)}{1-\rho}\,(t/B_\infty)^{1/\rho-1}.
\]
To see the constant, write \(W=U_1^\rho V\), with \(V=\prod_{j\ge2}U_j^{\rho^j}\). For \(z=t/B_\infty\) the lost conditional expectation equals \(V^{-1}\min(1,(z/V)^{1/\rho-1})/(1-\rho)\). After dividing by \(z^{1/\rho-1}\), domination is by \(V^{-1/\rho}/(1-\rho)\); its mean is \(\prod_{j\ge2}(1-\rho^{j-1})^{-1}/(1-\rho)=B_\infty g_\infty(0)/(1-\rho)\). Thus the first nonconstant edge is a square root for \(\rho=2/3\). Nothing here permits exchanging the \(k\) and \(X\) limits.

**Hostile test.** At \(X=10^6,\ k=5\), the counts at \(r=0,1,2,4,8,16\) are \(399601,211162,150477,67288,10098,0\), by the singleton recurrence. The plateau is a fixed-\(k\), small-\(r/X^{\rho^k}\) asymptotic, not a promise that neighboring bins are close at a particular small observation scale. The proof does not cover growing \(k\).

**Typed connection.** A bulk law for cell locations loses one-integer resolution. The exact cell map preserves each remainder label; monotonicity upgrades its integral transform to a uniform pointwise profile and detects the shrinking left interval that the bulk limit cannot count.
