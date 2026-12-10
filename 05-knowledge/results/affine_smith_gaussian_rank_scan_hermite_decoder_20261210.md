# A full Gaussian Smith rank scan is an invertible Hermite observation

December 10, 2026. This analyzes the limiting Gaussian rank scan from [Euler's simultaneous centered-rank calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796872560596509). It is a theorem about that Gaussian field, not a claim of functional tightness of the prelimit in the rank parameter. The entire scan has two distinct kinds of information: its sample roughness is universal, while its recoverable smooth modes record the base prime with geometrically diminishing strength.

Use \(h_x(z)=(z/\sqrt{12}-x)_+\) and the standard Gaussian measure \(\gamma\). Set \(e_n(z)=\mathrm{He}_n(z)/\sqrt{n!}\), and \(b_n(x)=\langle h_x,e_n\rangle_\gamma\) for \(n\ge1\). Euler's covariance gives the Gaussian field
\[
 G_p(x)=\sum_{n\ge1} b_n(x) X_{p,n},
 \qquad
 X_{p,n}\text{ independent }N(0,w_{p,n}),\qquad
 w_{p,n}=\frac{1+p^{-n}}{1-p^{-n}}.
\]
Here \(p=\infty\) denotes the independent-memory comparison \(w_{\infty,n}=1\). The following statements hold.

1. The rational-rank readings \(\{G_p(x):x\in\mathbb Q\}\) recover **every** \(X_{p,n}\) by one measurable decoder independent of \(p\). Thus the field and its Gaussian sequence are equivalent statistical observations.
2. The laws of the entire scan at distinct bases \(p,q\) are mutually absolutely continuous, but not identical. Keeping the first \(N\) Hermite readings and replacing all higher ones by independent unit Gaussians approximates the full law in total variation by \(O(p^{-N-1})\), uniformly for \(p\ge2\).
3. In a natural coupling, \(G_p-G_\infty\) has entire sample paths. The real field \(G_p\) is once continuously differentiable, and its derivative is a time-changed Brownian bridge plus an analytic function. In particular its derivative's quadratic variation on \([a,b]\) is
\[
 \int_a^b \sqrt{12}\,\phi(\sqrt{12}x)\,dx
\]
for every base \(p\). Local roughness cannot identify \(p\), even with noiseless access to every rank.

## The reversible decoder

The centered hinges at rational \(x\) span a dense subspace of \(L^2_0(\gamma)\). In fact if a mean-zero \(u\) is orthogonal to all of them, continuity in \(x\) extends orthogonality to every real \(x\). The second distributional derivative of \(\int h_x(z)u(z)\gamma(dz)\) is \(\sqrt{12}\,u(\sqrt{12}x)\phi(\sqrt{12}x)\). It vanishes, so \(u=0\). Thus for each \(n\) choose deterministic finite rational-rank combinations whose representing functions approach \(e_n\) to \(L^2\) error at most \(2^{-j}\). The covariance operator has spectrum in \([1,3]\) uniformly for \(p\ge2\), so the same approximations converge to \(X_{p,n}\) in mean square, with square errors summable. Chebyshev and Borel–Cantelli give an almost sure decoder, which can be applied for all \(n\) at once. Conversely, the Gaussian series produces every rational reading from the independent sequence (almost sure convergence on a countable intersection).

No finite initial Hermite segment is sufficient for distinguishing two candidate bases. If \(p\ne q\), the normal likelihood ratio at every omitted coordinate is nonconstant, since the two variances differ. However, the exact tail price is small. Writing \(r_n=w_{p,n}/w_{q,n}\), the one-coordinate relative entropy is \((r_n-1-\log r_n)/2=O(\min(p,q)^{-2n})\), uniformly in the bases. The tail entropies sum to \(O(\min(p,q)^{-2N-2})\), so Pinsker gives the stated total variation estimate, and also the corresponding pairwise tail bound. The comparison with the unit tail is sharp up to constants: testing the first omitted absolute reading against 1 gives an event-probability difference comparable to \(w_{p,N+1}-1\), by the positive minimum derivative in absolute value of \(2\Phi\(1/\sqrt w\)-1\) for \(1\le w\le3\). For equivalence of the infinite laws, take \(N\) large and multiply the tail likelihood ratios: their second moments are \((r_n(2-r_n))^{-1/2}\) when \(r_n<2\), so the products are bounded in \(L^2\) by square summability of the relative variance changes. This gives one absolute-continuity direction and swapping \(p,q\) gives the other; the finite head poses no issue. Push the resulting equivalence to the field, and recover nonidentity by decoding \(X_{p,1}\). In particular one full realization cannot distinguish two candidate primes with certainty, although repeated scans can.

## Where the roughness lives

Couple all bases by \(X_{p,n}=\sqrt{w_{p,n}}Z_n\) with independent standard normals \(Z_n\). Ordinary Gaussian integration by parts gives
\[
 b_1(x)=\frac{1-\Phi(u)}{\sqrt{12}},\qquad
 b_n(x)=\frac{\phi(u)\mathrm{He}_{n-2}(u)}{\sqrt{12}\sqrt{n!}}\quad(n\ge2),
 \qquad u=\sqrt{12}x .
\]
For the second identity, integrate the hinge against \((-1)^n\phi^{(n)}\) twice; the second derivative of the hinge in \(z\) is a point mass at \(u\) divided by \(\sqrt{12}\). The displayed coefficients extend to entire functions. On any fixed complex compact set, they grow at most subexponentially with \(n\): the generating function \(\exp(uz-z^2/2)\) and a Cauchy coefficient bound on \(|z|=\sqrt{n-2}\), followed by Stirling, give \(O_K(n^{O(1)}e^{O_K(\sqrt n)})\). Since \(\sqrt{w_{p,n}}-1=O(p^{-n})\) and the \(Z_n\)'s are almost surely eventually bounded by \(n\), the difference series converges locally uniformly on the complex plane. This proves that its sample paths are entire.

For \(p=\infty\), represent the series by the isonormal Gaussian process \(\mathcal W\) on \(L^2_0(\gamma)\). The derivative of the hinge in \(x\) is \(-\mathbf 1_{\{z>u\}}\); the induced centered indicators have covariance \(\min(v_1,v_2)-v_1v_2\) in times \(v_i=1-\Phi(u_i)\). Their Gaussian process has a continuous Brownian-bridge version. The integral of this derivative between any two ranks reconstructs the difference of the corresponding hinges in \(L^2\), so it gives a \(C^1\) version of the field. Adding the entire perturbation preserves this and adds a smooth finite-variation term to the derivative on each compact interval. The bridge's time change supplies exactly the displayed quadratic variation, unaffected by that perturbation.

In the language of the [same-word bulk and rare-repair comparison](affine_smith_joint_rank_brownian_and_pinned_repairs_20261210.md), the bulk scan's fine texture is universal too. The first \(N\) Hermite projections retain the base-dependent information to exponentially small error, even though discarding the remaining raw rank readings would not be an exact inversion.
