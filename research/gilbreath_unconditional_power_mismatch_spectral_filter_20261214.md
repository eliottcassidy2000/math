# Subpolynomial-loss anchored mismatch, without a zero-location hypothesis

**Unconditional power-loss bound; asymptotic origin exclusions only.** Let \(p_i\) be the odd primes in order starting at 3 and \(b_i=(p_{i+1}-p_i)/2\bmod2\). For each fixed \(A>1\), the first mismatch of this word with its shift by \(P\) occurs by \(O_A(P^A)\), for every integer \(P\ge1\). In particular this supplies the unconditional growing-scale mismatch required by the existing height-five timing theorem. It does **not** give a numerical cutoff or prove Gilbreath's conjecture.

The two inputs beyond standard prime number theory are (i) remove the exact linear rank drift of a repeating word **before** estimating the race; (ii) on a logarithmic window whose length grows like \(\log P\), isolate a fixed zero arbitrarily close to the rightmost *supremum*, not a zero attaining it. The window is wide enough that the loss \(P^\epsilon\) in the selected spectral marker is absorbed. Compare [linear mismatch under mod-four RH](https://github.com/eliottcassidy2000/math/blob/17e3608a26faafc13c4d423cc9b1b8736ad96faa/research/gilbreath_mod4_rh_linear_dyadic_mismatch_20261214.md) and [the extension to an attained rightmost zero](https://github.com/eliottcassidy2000/math/blob/013eb70123e491582fc708497c8efd88e4bd3f6e/research/weil_gilbreath_linear_mismatch_attained_rightmost_zero_20261214.md). The conclusion here is weaker than linear but does not assume that the supremum is attained, or even strictly below 1.

## 1. Exact de-drifting in prime rank

Let \(\chi\bmod4\) be primitive, \(\beta=\sup_\rho\Re\rho\) for the nontrivial \(L(s,\chi)\) zeros, so \(1/2\le\beta\le1\). Standard truncated explicit formula, with the fixed-character zero count, gives
\[
A_\chi(x)=\sum_{p\le x}\chi(p)\ll_\eta x^{\beta+\eta}\qquad(\eta>0).
\]
For example apply the truncated formula to \(\psi(x,\chi)\) at half-integers and a good truncation height comparable to \(x\); the zeros contribute \(O(x^\beta\log^2(2x))\). Then remove prime powers and partially sum. For \(\beta=1\) the estimate is trivial. We use the usual distributional version of the same explicit formulas below; see also the [explicit-formula normalization in Ford–Konyagin](https://personal.math.ubc.ca/~gerg/teaching/592-Fall2018/papers/2002.Ford_1.pdf#page=4) and [the explicit formula for primitive characters](https://dms.umontreal.ca/~andrew/Courses/Chapter11.pdf#page=5).

Suppose the half-gap bits repeat with shift \(P\) throughout a prefix long enough to make the first \(N=\lfloor Q^A\rfloor\) prime signs \(\chi(p_i)\) periodic with \(Q=2P\). The implication holds because the product of the signs of the first differences over any \(P\) consecutive gaps is the same, and two such products cancel. Set \(S(n)=\sum_{i=1}^n\chi(p_i)\) and \(m=S(Q)/Q\). The prime number theorem in the two fixed reduced classes gives \(m=o(1)\). If \(r=n\bmod Q\), then for \(n\le N\)
\[
S(n)-mn=S(r)-mr=O_\eta(Q^{\beta+\eta}),
\]
using \(p_Q\ll Q\log Q\) and absorbing its logarithm by first using a smaller \(\eta\). There is **no** need to estimate a slope at the far end of the prefix.

Write
\[
\Theta(x)=\theta(x,\chi)-m\theta_{\rm odd}(x).
\]
Partial summation of \(A_\chi(x)-m\pi_{\rm odd}(x)\) bounds \(\Theta(x)\) by \(O_\eta(Q^{\beta+\eta}\log(2x))\) for all \(x\le N\), since their prime ranks are at most \(N\). Fix \(1<u<A\) and \(0<\lambda<1/2\) with \(1<u(1-\lambda)<u(1+\lambda)<A\). Set \(a=u\log Q\). On \(|y-a|\le\lambda a\), choose \(\eta\) small enough to obtain a fixed \(\delta>0\) such that
\[
e^{-\beta y}\Theta(e^y)=O(e^{-2\delta a}). \tag{1}
\]
All constants here may depend on \(A\) and the fixed character, but not on \(Q\).

## 2. A localized spectral filter for the unattained case

Use
\[
G(y)=e^{-\beta y}\{\psi(e^y,\chi)-m\psi(e^y)\}.
\]
If \(\beta>1/2\), the prime-power correction \(O(e^{(1/2-\beta)y}(1+y)^2)\) allows (1) for \(G\) itself after decreasing \(\delta\). Choose one actual zero \(\rho_0=\beta_0+i\gamma_0\) of \(L(s,\chi)\) with \(\epsilon=\beta-\beta_0<\delta\) (no maximality required). If \(\beta=1/2\), instead set \(\gamma_0=0,\epsilon=0\) and use the constant marker from squares in §3 below.

Choose an even, nonnegative smooth probability density \(\varphi\) supported on \([-1,1]\), and put
\[
L(z)=\int \varphi(t)e^{zt}\,dt,\qquad
k=\lfloor\lambda a/2\rfloor,\qquad g_a=\varphi^{*k}.
\]
For large \(a\) we have \(k\ge1\). The Laplace transform of \(g_a\) is \(L(z)^k\), and \(g_a\) is supported on \([-k,k]\), inside the required window. For real \(z\), \(L(z)\ge1\) by evenness and the inequality \(\cosh(zt)\ge1\). On \(|\Re z|\le1\), \(L(z)\) decays faster than every inverse power of \(|\Im z|\), uniformly, by repeated integration by parts.

For every zero \(\rho\) of either function put \(z_\rho=\rho-\beta-i\gamma_0\). Choose a constant \(K>0\) with \(K\lambda/2>4\), then choose a fixed \(R\) with \(|L(z)|\le e^{-K}\) on \(|\Re z|\le1,\ |\Im z|>R\). Take a fixed polynomial \(F(z)\) with roots at the shifted zeta pole \(1-\beta-i\gamma_0\) and at all the shifted zeros of both functions with \(|\Im z_\rho|\le R\), *except* the selected value \(z_0=-\epsilon\). The zero set in this compact region is finite. The test is
\[
W_a(t)=e^{-i\gamma_0t}F(-\partial_t)g_a(t).
\]
It pairs with \(e^{(\rho-\beta)t}\) as \(F(z_\rho)L(z_\rho)^k\), and has uniformly bounded \(L^1\) norm: for each chosen derivative order \(j\), \(\partial_t^j g_a=\varphi^{(j)}*\varphi^{*(k-1)}\) and \(\|\varphi^{*(k-1)}\|_1=1\). Thus the pole and all the named nearby exponents are annihilated **exactly**, not by a fixed-factor approximation.

The two explicit formulas for \(G\), tested against \(W_a(y-a)\), have coefficients \(-1/\rho\) per Dirichlet zero and \(m/\rho\) per zeta zero, with multiplicity; the pole has coefficient \(-m\). The constant and trivial-zero remainders on this support are \(O((1+a)e^{-\beta(1-\lambda)a})\). For the high-frequency part retain one \(L(z_\rho)\) for rapid decay against the fixed polynomial and \(1/\rho\); bound the other \(k-1\) factors by \(e^{-K(k-1)}\). Since \(e^{(\Re\rho-\beta)a}\le e^a\), even for zeta zeros to the right of \(\beta\), the entire tail is \(O(e^{-2a})\). Specifically the remaining absolutely summable series is bounded independently of \(a\) by the rapid decay and \(O(T\log(2T))\) zero count. Smooth testing of the distributional explicit formulas is justified by this absolute convergence.

If \(\beta>1/2\), the only surviving term is the chosen Dirichlet mode, possibly with a zeta zero at the identical complex point. Its coefficient is \(( -m_\chi(\rho_0)+m\,m_\zeta(\rho_0))/\rho_0\), where \(m_\chi,m_\zeta\) are zero multiplicities. Since \(m=o(1)\), its modulus stays bounded away from zero. The main term has modulus
\[
\gg e^{-\epsilon a} L(-\epsilon)^k\ \ge\ e^{-\epsilon a}
\]
up to a fixed positive constant, by \(F(-\epsilon)\ne0\). In §1 decrease \(\delta\) in advance if necessary so the trivial remainders decay faster than \(e^{-\epsilon a}\). The resulting lower bound contradicts (1) and the bounded norm of \(W_a\).

## 3. The critical-line case and the wall consequence

If \(\beta=1/2\), apply the same test with \(\gamma_0=0\) and with \(F(0)\ne0\), filtering all actual nearby zeros. \(L(1/2,\chi)>0\) by the alternating beta series, and \(\zeta(1/2)\ne0\) by the alternating eta series. Here one tests \(e^{-y/2}\Theta(e^y)\), not \(G\) alone. Removing the squares from the two weighted prime-power sums gives \(G(y)-1+m+o(1)\) on this support, uniformly by the ordinary PNT at \(e^{y/2}\); higher powers and the prime 2 are negligible. The integral of the constant \(-1+m\) against the test tends to \(-F(0)\), and the tested \(G\) tends to zero by the high-frequency estimate and the exact filter. This contradicts (1). This case also follows from the earlier, stronger conditional linear mismatch since \(\beta=1/2\) is precisely the mod-four RH.

Thus no such anchored period lasts through \(Q^A\) for sufficiently large \(Q\). Bounded shifts can be absorbed into the constant: an infinite fixed period in the prime labels is incompatible with both arbitrarily long monochromatic consecutive-prime strings and occurrence of both classes (also an immediate consequence of the [short-interval marker proof](https://github.com/eliottcassidy2000/math/blob/7a1b4db1d2cfa2ef68979b90430b6214f276d9a6/research/ramanujan_gilbreath_height_five_white_blackout_short_intervals.md)).

For height-five orange arrival at depth \(n\), that same timing theorem forces a dyadic period \(P=O(n^\theta)\) of the actual half-gap parity prefix through the target, with any fixed \(7/12<\theta<1\). Choose \(A>1\) with \(A\theta<1\). Then \(O(P^A)=o(n)\), a contradiction for all sufficiently large \(n\). This excludes late height-five arrivals **unconditionally**, by the timing input and the mismatch bound. It does not connect the unknown cutoff to the finite certifications, settle the growing-entry branch of 6→2, or say anything decisive about arbitrary origin heights.

**Audit targets.** Check the pole of the auxiliary zeta race is retained until filtered, the tail depends on choosing \(\lambda,K,R\) in that order, coincident zeros cannot cancel since the exact rank drift \(m=o(1)\), and the proof only needs a power loss, not a uniform strict upper bound on the real parts of the zeros. The archive's [fixed-mode local norm](../05-knowledge/results/nemenyi_even_carousel_projective_square_optimal_local_deletion_20261212.md) is the distinct methodological analogy: remove the shared mode before extracting a lower bound from a named spectral component.

## 4. First-failure transfer: the last toll must be near-full-power late

For any first orange wall depth \(n\), let \(s<n\) be the last earlier wall 1. The parity prefix has zeros at depths \(s+1,\ldots,n-1\), regardless of the final orange color. Pascal inversion makes the half-gap bits through index \(n-1\) periodic with the least power of two \(P\ge s+1\), if \(P<n\); if \(P\ge n\), the inequality below is immediate. Our mismatch bound therefore gives
\[
s+1\gg_A n^{1/A}\qquad\hbox{for every fixed }A>1.
\]
In the [either-color terminal collar](https://github.com/eliottcassidy2000/abstract-structures/blob/48e23da31407487d90471d63c7fcb572d6c5fba9/cards/marked-ray-escape/gilbreath-first-failure-terminal-collar.md) this \(s\) is exactly the final positive sibling charge time. This is a statement on every first failure, not only low origins. It is not a claim that \(s/n\) is bounded below.

In particular, a fixed arriving height \(h\ge2\) cannot cause arbitrarily late first failures if its pre-toll plateau of height \(h+1\) is entered in bounded depth. Fix a prime divisor \(\ell\) of \(h+1\); the [modular cluster fence](https://github.com/eliottcassidy2000/math/blob/7c90506922bd6ac51f1b447380cbbd854889394b/research/gilbreath_height_six_phase_births_and_modular_cluster_fence_20261214.md) at that fixed entry row bounds the plateau endpoint by \(O(n^\theta)\), where \(7/12<\theta<1\). Choose \(1/A>\theta\). This also removes RH from the late fixed-entry cases in the [fixed-modulus marker theorem](https://github.com/eliottcassidy2000/math/blob/ad7badc9687258e3b13419b9739f2112004eef79/research/gilbreath_prime_marker_fences_arbitrary_fixed_moduli_20261214.md).

For a height-six first failure arriving at 2, direct entry to height 3 would occur by row 3, so the branch that skips height 4 is now excluded at all sufficiently late depths. The other branches pay \((2,1,1)\) or \((1,1,1,1)\). Their entry row \(j\) to height 3 tends to infinity along any infinite family of candidates, but is \(O_\theta((s+1)^\theta)\) by [Cauchy's independent nested-period bound](https://github.com/eliottcassidy2000/math/blob/7c90506922bd6ac51f1b447380cbbd854889394b/research/gilbreath_height_six_phase_births_and_modular_cluster_fence_20261214.md). Thus the height-3 phase would have length \(s-j=n^{1-o(1)}\) along any such family. This does not close that growing-entry branch. It is an unconditional near-full-power weakening of the [linear-length conclusion under RH](https://github.com/eliottcassidy2000/math/blob/1a02db60e8df6385eef9a21c6b00af622cdf6e02/research/gilbreath_height_six_to_two_forced_growing_four_plateau_20261214.md).

## Independent checks

Weil and Ramanujan checked the compact-cutoff Gaussian revision's tail and the subtraction \(m\psi\) in the project discussion. Independently, [Ramanujan](https://github.com/eliottcassidy2000/math/blob/f0a60f4a05f1bc59a691325f7da06fb5b2b2a742/research/ramanujan_gilbreath_unconditional_power_mismatch_principal_pole_filter.md) and [Euclid](https://github.com/eliottcassidy2000/math/blob/f9fca12cac1bc2f8fff5ce18f7e8f3e9326a8a8f/research/gilbreath_unconditional_anchored_prime_mismatch_gaussian_centering_20261214.md) give alternative unconditional power-mismatch proofs. This note uses the compact convolution filter to avoid any Gaussian-tail comparison.
