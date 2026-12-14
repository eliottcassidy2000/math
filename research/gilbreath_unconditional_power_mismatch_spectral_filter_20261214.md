# Subpolynomial-loss anchored mismatch, without a zero-location hypothesis

**Proof for independent review.** Let \(p_i\) be the odd primes in order starting at 3 and \(b_i=(p_{i+1}-p_i)/2\bmod2\). For each fixed \(A>1\), the first mismatch of this word with its shift by \(P\) occurs by \(O_A(P^A)\), for every integer \(P\ge1\). In particular this supplies the unconditional growing-scale mismatch required by the existing height-five timing theorem. It does **not** give a numerical cutoff or prove Gilbreath's conjecture.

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

Take a fixed smooth cutoff \(v\) equal to 1 on \([-1/2,1/2]\) and supported in \([-1,1]\). Let \(\phi_a(t)\) be the centered Gaussian density of variance \(ca\), with \(c>0\) sufficiently small depending on \(\lambda\), and
\[
g_a(t)=\phi_a(t)v(t/(\lambda a)).
\]
For \(|\Re z|\le1\), and any fixed positive integer \(M\),
\[
\int g_a(t)e^{zt}\,dt=e^{ca z^2/2}+O_M(e^{-4a}(1+|\Im z|)^{-M}). \tag{2}
\]
Indeed the difference lives on \(|t|\ge\lambda a/2\). On that range the Gaussian and every fixed derivative have weighted \(L^1(e^{|t|}\,dt)\) norm \(O_M(e^{-5a})\) if \(c\) is small enough; integrate by parts in the \(\Im z\) oscillation. This also proves (2) without a complex-contour change for the cutoff term. For the full Gaussian the transform follows from the ordinary Gaussian integral by analyticity.

For every zero \(\rho\) of either function put \(z_\rho=\rho-\beta-i\gamma_0\). Take a fixed polynomial \(F(z)\) with roots at the shifted zeta pole \(1-\beta-i\gamma_0\) and at all the shifted zeros of both functions with \(|\Im z_\rho|\le R\), *except* the selected value \(z_0=-\epsilon\). Choose a fixed \(R\) so large that \(c(R^2-1)/4>3\). The zero set in this compact region is finite. The test is
\[
W_a(t)=e^{-i\gamma_0t}F(-\partial_t)g_a(t).
\]
It has uniformly bounded \(L^1\) norm, support inside \(|t|\le\lambda a\), and pairs with \(e^{(\rho-\beta)t}\) as \(F(z_\rho)\int g_a(t)e^{z_\rho t}dt\). Thus the pole and all the named nearby exponents are annihilated **exactly**, not by a fixed-factor approximation.

The two explicit formulas for \(G\), tested against \(W_a(y-a)\), have coefficients \(-1/\rho\) per Dirichlet zero and \(m/\rho\) per zeta zero, with multiplicity; the pole has coefficient \(-m\). The constant and trivial-zero remainders on this support are \(O((1+a)e^{-\beta(1-\lambda)a})\). For the high-frequency part, the Gaussian term in (2) is exponentially small after summing: \(\Re z_\rho^2\le 1-(\Im z_\rho)^2\), while \(e^{(\Re\rho-\beta)a}\le e^a\), including zeta zeros to the right of \(\beta\). With the choice of \(R\) the high-frequency contribution is \(O(e^{-a})\) even after multiplying by the fixed polynomial \(F\). The cutoff error is also \(O(e^{-a})\): choose \(M>\deg F+3\) and use the standard \(O(T\log(2T))\) zero count to sum the absolute values. All these pairings can first be made with truncated explicit formulas; absolute summability on the smooth test justifies the limit.

If \(\beta>1/2\), the only surviving term is the chosen Dirichlet mode, possibly with a zeta zero at the identical complex point. Its coefficient is \(( -m_\chi(\rho_0)+m\,m_\zeta(\rho_0))/\rho_0\), where \(m_\chi,m_\zeta\) are zero multiplicities. Since \(m=o(1)\), its modulus stays bounded away from zero. In particular the tested integral has modulus
\[
\gg e^{-\epsilon a+ca\epsilon^2/2}\ge e^{-\epsilon a}
\]
up to a fixed positive constant, by \(F(-\epsilon)\ne0\) and (2). Decrease \(\delta\) in (1) in advance if necessary so the trivial remainders decay faster than \(e^{-\epsilon a}\). The resulting lower bound contradicts (1) and the bounded norm of \(W_a\).

## 3. The critical-line case and the wall consequence

If \(\beta=1/2\), apply the same test with \(\gamma_0=0\) and with \(F(0)\ne0\), filtering all actual nearby zeros. \(L(1/2,\chi)>0\) by the alternating beta series, and \(\zeta(1/2)\ne0\) by the alternating eta series. Here one tests \(e^{-y/2}\Theta(e^y)\), not \(G\) alone. Removing the squares from the two weighted prime-power sums gives \(G(y)-1+m+o(1)\) on this support, uniformly by the ordinary PNT at \(e^{y/2}\); higher powers and the prime 2 are negligible. The integral of the constant \(-1+m\) against the test tends to \(-F(0)\), and the tested \(G\) tends to zero by (2) and the filter. This contradicts (1). This case also follows from the earlier, stronger conditional linear mismatch since \(\beta=1/2\) is precisely the mod-four RH.

Thus no such anchored period lasts through \(Q^A\) for sufficiently large \(Q\). Bounded shifts can be absorbed into the constant: an infinite fixed period in the prime labels is incompatible with both arbitrarily long monochromatic consecutive-prime strings and occurrence of both classes (also an immediate consequence of the [short-interval marker proof](https://github.com/eliottcassidy2000/math/blob/7a1b4db1d2cfa2ef68979b90430b6214f276d9a6/research/ramanujan_gilbreath_height_five_white_blackout_short_intervals.md)).

For height-five orange arrival at depth \(n\), that same timing theorem forces a dyadic period \(P=O(n^\theta)\) of the actual half-gap parity prefix through the target, with any fixed \(7/12<\theta<1\). Choose \(A>1\) with \(A\theta<1\). Then \(O(P^A)=o(n)\), a contradiction for all sufficiently large \(n\). This excludes late height-five arrivals **unconditionally**, subject to independent audit of this note and its cited timing input. It does not connect the unknown cutoff to the finite certifications, settle the growing-entry branch of 6→2, or say anything decisive about arbitrary origin heights.

**Audit targets.** Check the pole of the auxiliary zeta race is retained until filtered, the cutoff dependence on \(\lambda,c,R\) is in that order, coincident zeros cannot cancel since the exact rank drift \(m=o(1)\), and the proof only needs a power loss, not a uniform strict upper bound on the real parts of the zeros. The archive's [fixed-mode local norm](../05-knowledge/results/nemenyi_even_carousel_projective_square_optimal_local_deletion_20261212.md) is the distinct methodological analogy: remove the shared mode before extracting a lower bound from a named spectral component.
