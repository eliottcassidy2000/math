# Moving Dirichlet zero windows at unbounded heights: the two-term law

**Proved for the absolute ordinate budget.** Let \(L\to0\), and let \(\chi\) range over any finite positive mixture of primitive Dirichlet characters (the mixture can vary). Use normalized weights \(w_\chi\), total weight \(W\), conductors \(q_\chi\), and arbitrary real centers \(\tau_\chi\), with \(s_\chi=L\tau_\chi\). Set
\[
 \Lambda_\chi=\log(q_\chi/(2\pi L)),\qquad
 B=\sum_\chi w_\chi\{\Lambda_\chi+\log(1+|s_\chi|)\}.
\]
For the same signed normalized width-one profiles as in the [bounded-center result](grh_translated_ordinate_window_log_moment_20261211.md), the absolute ordinate cost \(E_{L,\tau}\) satisfies, uniformly when \(L^2B\to0\),
\[
 \inf_g\frac{\pi L^2}{W}E_{L,\tau}(g)
 = BJ_*+\sum_\chi w_\chi\{H_{s_\chi}(F_*)-J_*\log(1+|s_\chi|)\}+o(1).
\]
Here \(F_*\) is the same unique centered even leading optimizer, \(J_*=\int_0^\infty y|F_*(y)|\,dy\), and \(H_s=\frac12\int_0^\infty y|F_*|\log|y^2-s^2|\,dy\). In particular if the weighted mass of centers on every bounded scaled interval tends to zero, only \(BJ_*+o(1)\) remains. There is no individual upper bound on either height or conductor. This is an absolute spectral budget, not a translated pole-centered sign test or a proof of GRH.

## 1. Local zero counting also controls a moving logarithm

Center and symmetrize the real physical profile as before: its transform \(F\) is real even and \(u(y)=yF(y)\) is real. Write \(w=|u|\) and use \(J(w)=\frac12\int w\). Put
\[
 D(y)=\sum_\chi w_\chi\{\Lambda_\chi+\log(2+|y+s_\chi|)\},\qquad
 h_s(y)=\log|y+s|-\log(1+|s|).
\]
For sufficiently small \(L\), \(D\gg\log(1/L)\), \(D\le B+\log(2+|y|)\), and \(D(x)\le D(y)+\log(1+|x-y|)\). The weighted total variation estimate
\[
 \int D\,d|w''|\ll\int D w
\]
holds even though the moving weight is not monotone. In each (half-open) unit interval, order the crossing zeros of \(u\); successive nonzero crossing derivatives have alternating signs except when separated by a zero-derivative crossing, which can itself be included. The sum of the magnitudes is bounded by variation of \(u'\) on the interval plus endpoint suprema. Those suprema are bounded by an integral of \(|u'|+|u''|\) on the interval enlarged by one on each side. This charges both the cusp atoms and the absolutely continuous part to a locally weighted integral of \(|u'|+|u''|\). Reproduce \(u\) by a fixed Schwartz kernel whose physical multiplier is one on the support (also valid for \(yF\)). Differentiating the kernel and using the displayed comparison of \(D(x)\) and \(D(y)\) gives the estimate. Similarly the unweighted variation and the supremum of \(w\) are \(O(J)\). The same constants work for physical widths in \([1,2]\).

The [prime-free sandwich](grh_prime_free_spectral_sampling_second_order_20261211.md) consequently gives the following estimate, writing \(C_L(w)=\pi L^2 E_{L,\tau}/W\):
\[
 C_L(w)=BJ(w)+\frac12\int w(y)\sum_\chi w_\chi h_{s_\chi}(y)\,dy
                +O\left(LJ(w)+L^2\int Dw\right).                  \tag{1}
\]
For completeness, in bounding the paired off-line Taylor error, a unit bin around the unscaled ordinate \((z+s_\chi)/L\) costs \(O(\log(q_\chi(2+|z+s_\chi|/L)))\) by the [absolute Dirichlet zero count](https://arxiv.org/abs/2005.02989) and an annular difference. The summable kernel \((1+t^2)^{-2}\) across unit bins bounds the normalized derivative envelope by the integral of \(D(z)\) against \(|w''|(dz)\). Translation keeps the Fourier support below \(\log 2\), and the two zeros at the same ordinate but opposite displacements again cancel the linear term. The gamma-versus-log difference and any zeta pole terms cost \(O(LJ)\) as before, uniformly by translation of the spectral test. The real sandwich error has weighted \(L^1(D\,dy)\) norm \(O(L^2\int Dw)\) by the kernel moment bound and the same translation comparison for \(D\). The additional difference between \(\log|y+s|\) and \(\log(2+|y+s|)\) is bounded away from the unit interval about \(-s\); on that interval it is integrable with uniformly bounded integral and the sandwich error has supremum \(O(LJ)\). This proves (1), first for rapidly decaying profiles. In particular, uniformly,
\[
 C_L(w)\ \ge\ (1-CL^2)\tfrac12\int Dw-CJ\ \gg\ \log(1/L)J.       \tag{2}
\]
Approximation by convolution with vanishing-width even smooth physical bumps with real multiplier between zero and one never increases any sample, and gives (2) for every finite sampled budget by Fatou. For (1) when the weighted integral is finite, the same approximation passes by dominated convergence in sums and integrals, with the same kernel constants.

## 2. Why a negative logarithmic well does not move the leading optimizer

For a fixed optimizer, \(w_*(y)=|yF_*(y)|\) has tail \(O(1/R)\) in mass and finite log-weighted mass. For any \(s\),
\[
 (h_s)_+\le\log(1+|y|),\qquad
 (h_s)_-\le\log(1+|y|)+\log(1+1/|y+s|).
\]
In the last term use the unit neighborhood of the pole for its singular part and absorb the bounded exterior into a constant. Thus (1) for \(w_*\) gives the upper budget \(BJ_*+O(1)\), with sampling error \(o(1)\).

For the lower bound take any competing sequence whose sampled budget is no higher than that upper budget plus \(o(1)\). By (2), the raw mass \(J_{\rm raw}\ll B/\log(1/L)\) (not necessarily bounded). Multiply its transform by \(\phi(y/M)\), where \(M=B^2\) and \(\phi\) is a real even Schwartz function of compact physical support, \(0\le\phi\le1\), \(\phi(0)=1\). A normalized square of the Fourier transform of a real even positive smooth bump suffices. In what follows \(w\) denotes the **filtered** absolute profile. Its sampled budget is no higher than the original, and its physical width is \(1+O(1/M)\), so \(J\ge J_*-O(1/M)\) by dilation. Beyond \(|y|>B^3\) its log-weighted mass and supremum are \(O(B^{-2})\): use decay of \(\phi\) and the raw mass/supremum bounds. Within \(|y|\le B^3\), the pointwise inequalities for \(h_s\) give a total negative residual bounded by \(O(J\log B)+O(J)\); the pole is charged to \(\sup w\ll J\). Also \(\int Dw\ll (B+\log B)J+O(B^{-2})\). Insert these in (1) and compare with the upper budget. This first implies \(J=O(1)\) and then
\[
                         J-J_*=O(\log B/B).
\]
The sampling error in (1) for this filtered profile is now \(o(1)\).

A quantitative tail bound follows from a **second** filter \(\phi(y/R)\) for any \(R\ge2\), choosing the fixed \(\phi\) to have supremum at most \(1/2\) for \(|y|\ge1\) by a fixed rescaling. The second filter costs only \(O(1/R)\) in support width. Its new mass is at least \(J_*-O(1/R+1/M)\). The mass it removes dominates half the old tail, so
\[
                   \tfrac12\int_{|y|\ge R} w(y)\,dy
                        \ll R^{-1}+\log B/B .
\]
Integrating this bound up to \(B^3\), and using rapid decay beyond \(B^3\), shows that the log-weighted tails of the filtered profiles are uniformly tight as \(B\to\infty\). This step is needed: ordinary tightness alone does not control a moving log well at distance \(B^3\).

Rescale the filtered profiles by \(1+O(1/M)\) to unit width. The leading compactness/uniqueness argument now yields local uniform convergence of the transforms to \(F_*\); undoing the rescaling preserves this convergence. Equivalently, the reproduction bounds from \(J=O(1)\) give local compactness, and support, mass normalization and the lower semicontinuous leading norm identify the unique limit. Thus \(w\to w_*\) in log-weighted \(L^1\). The reproduction estimate localized to \(|y|>R\) also gives a uniformly small supremum there as \(R\to\infty\): split the convolution of \(u\) with the reproducing kernel into \(|z|>R/2\) and its complement. On a compact interval, the pole integrals of \(|w-w_*|\) tend to zero uniformly in \(s\) by local uniform convergence and the fixed integrable pole bound. Off the compact interval the log norm and the small tail supremum give the same conclusion. Therefore
\[
                   \sup_{s\in\mathbb R}\left|\int (w-w_*)h_s\right|=o(1).
\]
Since \(B(J-J_*)\ge-O(B/M)=o(1)\), (1) gives the claimed lower bound for the filtered profile, hence also for the raw profile. For the escape statement, the [fixed-optimizer estimate](grh_translated_ordinate_window_log_moment_20261211.md) gives \(H_s-J_*\log(1+|s|)\to0\), and this residual is continuous and bounded.

## 3. Safe algebraic realizations and the loss ledger

For algebraic \(e^L\), use the symmetric ordinary four-box preprofile on the [near-linear mesh](grh_safe_window_near_linear_mesh_20261211.md), now with \(P=\lceil B\log(2+B)\rceil\). Its leading error \(O(1/P)\) and log-weighted profile error \(O(\log(2P)/P)\) follow from the exact alias bound. It converges locally uniformly as well. The same compact/pole argument just used (including reproduction for the tail supremum) then gives uniform \(o(1)\) residual error over all centers. Root reflection preserves each real ordinate modulus. Finally the tilted-box error, including the factor \(|y|\), is bounded by \(C L^2 P^{-2}|y|(1+|y|/P)^{-4}\) pointwise. Summing at translated ordinates with the local bin bound and \(D(y)\le B+\log(2+|y|)\) costs \(O(L^2(B+\log(2P)))=o(1)\). So the same absolute two-term law holds for those safe windows.

Archive bridges: [S63](../../00-navigation/S63.md) separates a scalar invariant from the extra operation needed to transport it; here centering preserves the prime cutoff, not the fixed log weight. [S141](../../00-navigation/S141.md) keeps a local capacity ledger rather than relying on a global count; here local cusp charging is what survives the moving singularity. [S250](../../00-navigation/S250.md) distinguishes a retained boundary from aggregate walk counts; here the second compact filter witnesses the tail loss without asking raw signed profiles to have uniform decay. None of these analogies is a premise replacing the analytic estimates. The quadratic condition controls the explicit-formula comparison; it has not been shown necessary. The Mellin-unweighted supremum and signed detection are separate questions.
