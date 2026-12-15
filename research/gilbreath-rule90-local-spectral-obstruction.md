# A logarithmic lower bound for nonzero cells in actual prime Rule 90 rows

**PROVED, using the cited analytic estimates.** Write \(p_1=3,p_2=5,\ldots\) for the odd primes, \(c_j=\chi_4(p_j)\) for their signs, and \(b_j=(p_{j+1}-p_j)/2\bmod 2\) for the half-gap bits. For every fixed \(0<\delta<1\), for all sufficiently large \(N\), uniformly over integer shifts \(1\le P\le N^{1-\delta}\),
\[
 \#\{1\le j\le N-P:b_j\ne b_{j+P}\}\gg_\delta \log N. \tag{1}
\]
No hypothesis on the positions of zeros is required for (1). For dyadic \(P\) this counts the odd entries at depth \(P\) in the absolute-difference triangle of the first \(N\) half-gaps. Indeed parity turns each step into adjacent XOR, the sheared Rule 90 update \(I+S\), and \((I+S)^P=I+S^P\) over \(\mathbb F_2\). In unscaled even gaps these entries are 2 modulo 4.

This supplies the rate missing from the [power-band argument](gilbreath_mismatch_in_every_fixed_log_rank_band_20261214.md). The [fixed-window proof under an attained zero supremum](gilbreath_off_anchor_logarithmic_mismatch_floor_attained_edge_20261214.md) already gives (1) in that case. Its limiting spectral profile can vanish if the supremum is unattained. The new step is to isolate one actual zero by annihilating *infinitely many* competing frequencies on a short interval, using their zero-density bound. This extends the [finite polynomial filter](gilbreath_unconditional_power_mismatch_spectral_filter_20261214.md).

## A local theorem in the complementary case

Put \(S(n)=\sum_{j\le n}c_j\), and let \(\beta\) be the supremum of real parts of nontrivial zeros of \(L(s,\chi_4)\). Suppose \(\beta>1/2\), allowing \(\beta=1\). There exists \(r>0\) such that the following holds for every fixed \(\epsilon>0\) and \(0<\delta<1\). Let \(T\) be sufficiently large, \(h=(\log T)^{-r}\), and take **any** real interval \(I\subset[T,2T]\) of length \(hT\). Then
\[
 \inf_{m,v\in\mathbb R}\max_{n\in I\cap\mathbb Z}|S(n)-mn-v|
       \gg T^{\beta-\epsilon}. \tag{2}
\]
Every sign template of integer period \(Q\le T^{1-\delta}\) has at least \(\gg T^{\beta-\epsilon}\) disagreements with \((c_n)_{n\in I}\). In particular (2) and this Hamming bound hold on every fixed relative interval \([aT,bT]\), \(0<a<b\), by taking a subinterval and decreasing \(\delta\) if needed. Constants and thresholds can depend on the fixed parameters. This theorem is an implication for \(\beta>1/2\). The proof of (1) below covers the remaining case separately.

### Analytic inputs

Choose \(1/2<\sigma<\min(\beta,4/5)\). For both \(L(s,\chi_4)\) and \(\zeta(s)\), the number of nontrivial zeros of real part \(>\sigma\) and ordinate of magnitude \(\le U\), counted with multiplicities, is \(O_\sigma(U^a)\) for some \(a<1\) and \(U\ge2\). This follows from [Montgomery, chapter 12](https://link.springer.com/book/10.1007/BFb0060851), as [stated in (1.33), p. 27](https://pure.manchester.ac.uk/ws/portalfiles/portal/274923527/FULL_TEXT.PDF#page=27), with fixed modulus 4. The principal character includes the zeta zeros in the open strip. Take \(3(1-\sigma)/(2-\sigma)<a<1\), absorbing logarithms.

We also use the standard [zeta explicit formula and prime number theorem with remainder](https://dms.umontreal.ca/~andrew/Courses/Chapter10.pdf), and the [fixed-character zero count, explicit formula and prime number theorem in progressions](https://dms.umontreal.ca/~andrew/Courses/Chapter11.pdf#page=4), §§11.7–11.8 for the formulas. In particular, the full zero count through height \(U\) is \(O(U\log(2U))\). The usual fixed-modulus prime number theorem error is smaller than any fixed inverse power of the logarithm relative to the main term. No uniformity in the modulus is used.

### A compactly supported test

Fix \(a<b<1\) and choose \(0<r<(b-a)/(ab)\). Fix an actual zero \(\rho_0\) of \(L(s,\chi_4)\) with \(\beta_0=\Re\rho_0>\max(\sigma,\beta-\epsilon/2)\). Let \(\mathcal Z\) be the distinct zeros of the two functions of real part \(>\sigma\), omitting \(\rho_0\), and include the pole 1 as an extra point. Define
\[
 F(z)=\prod_{\lambda\in\mathcal Z}\left(1-\frac{z}{\lambda-\rho_0}\right).
\]
The product converges locally uniformly and \(F(0)=1\). For every finite partial product as well as the limit,
\[
 |F(z)|\le \exp(C(1+|z|^a)).
\]
Indeed the number of distances \(|\lambda-\rho_0|\le t\) is \(O(t^a)\), zero below some positive radius. Partial summation of \(\log(1+|z|/t)\) gives the bound by integration against \(|z|/(t(t+|z|))\).

For \(0<w<1\), convolve the uniform probability measures on
\([-d w j^{-1/b},d w j^{-1/b}]\) for \(j=1,2,\dots\), choosing \(d>0\) so their half-widths sum to \(w\). The convolution exists as the law of an absolutely convergent random series. Its Fourier transform is a product of sinc factors. If \(w|\xi|\) is large, \(\gg(w|\xi|)^b\) initial factors have absolute value at most \(1/2\), by the bound \(|\sin x/x|\le 1/|x|\). Thus it has a smooth density \(g_w\) supported in \([-w,w]\), with
\[
 |\widehat g_w(\xi)|\ll \exp(-c(w|\xi|)^b).
\]
For finite partial products apply \(F(-\partial_t)\) to \(g_w\), then take the limit. Fourier inversion with the preceding bounds gives convergence of every derivative uniformly, hence a smooth function \(f_w\) with the same support constraint. For each fixed derivative order \(j\),
\[
 \|f_w^{(j)}\|_\infty\ll_j w^{-1-j}\exp(C w^{-ab/(b-a)}).
\]
To see this, maximize \(C|\xi|^a-(c/2)(w|\xi|)^b\), retaining the other half of the negative exponent for integration. Set \(W_w(t)=e^{-\rho_0t}f_w(t)\). Its bilateral Laplace transform satisfies
\[
 H_w(s)=\int W_w(t)e^{st}\,dt
       = F(s-\rho_0)\int g_w(t)e^{(s-\rho_0)t}\,dt.
\]
Integration by parts proves the identity for the finite products and uniform convergence gives the limit. Thus \(H_w(\rho_0)=1\), and \(H_w(\lambda)=0\) for every designated competitor. At \(w=h/20\), every fixed derivative norm of \(W_w\) is \(T^{o(1)}\), since \(r ab/(b-a)<1\). On any fixed vertical strip, integration by parts gives \(|H_w(s)|\ll_j T^{o(1)}(1+|\Im s|)^{-j}\) for each fixed \(j\).

### Proof of the affine obstruction

Suppose an affine approximation has error \(D\le T^{\beta-\epsilon}\) on the integer ranks of \(I\). If necessary take smaller \(\epsilon>0\). Comparison at the endpoints gives \(m=o(1)\) by the fixed-modulus prime number theorem with remainder and \(D=o(hT)\). Put \(X=p_{\lfloor\operatorname{mid}(I)\rfloor}\), so \(X\asymp T\log T\). All primes with \(|\log(p/X)|\le w=h/20\) have ranks in \(I\). Indeed each side has at most \((1+o(1))wX/\log X\le(1+o(1))hT/10\) primes by the ordinary prime number theorem with remainder.

Test the centered prime-power measure by
\[
 J=\sum_{n\ge1}\Lambda(n)(\chi_4(n)-m) W_w(\log(n/X)).
\]
Mellin inversion on \(\Re s=2\) uses the integrand
\[
 \left(-L'/L(s,\chi_4)+m\zeta'/\zeta(s)\right)X^s H_w(s).
\]
Shift to \(\Re s=-1/4\). There is no trivial zero in this strip, since \(\chi_4\) is odd and \(\zeta(0)\ne0\). The usual good horizontal heights for both logarithmic derivatives can be taken simultaneously by avoiding the \(O(\log U)\) zero ordinates in a bounded range around height \(U\) by \(\gg1/\log U\). The log-derivative bounds in the cited explicit formulas and the rapid vertical decay justify the shift, with new vertical integral \(O(X^{-1/4}T^{o(1)})\). The pole at 1 is killed exactly. All zeros with real part \(\le\sigma\) together contribute \(O(X^\sigma T^{o(1)})\), by the full zero count and the transform bound with \(j=3\). Consequently
\[
 J=(-\operatorname{mult}_{L}(\rho_0)+m\operatorname{mult}_\zeta(\rho_0))X^{\rho_0}
       +O(X^\sigma T^{o(1)}).
\]
Even a coincident zeta zero cannot cancel the selected term because \(m=o(1)\). Thus \(|J|\gg X^{\beta_0}\).

On the other hand all powers of exponent at least two contribute \(O(X^{1/2}T^{o(1)})\). On the primes the centered signs have partial sums from the start of the support bounded by \(2D+O(1)\), since the intercept cancels. The variation and supremum of \((\log x) W_w(\log(x/X))\) are \(T^{o(1)}\). Partial summation now gives \(|J|\ll (D+1+X^{1/2})T^{o(1)}\), a contradiction. This proves (2).

### From an affine obstruction to periodic templates

A period \(Q\) can be bigger than the target Hamming distance. Bounding the unfinished period by \(Q\) would therefore lose the result. Instead partition the ranks of \(I\) into complete periods and one remainder. Some complete period has prime span \(\ll Q\log T\), since the full prime span is \(O(hT\log T)\) by the same prime number theorem with remainder. On this particular period every partial sum of the actual signs is \(O(T^{\beta-\eta})\) for some \(\eta=\eta(\delta)>0\).

To prove this last bound, put \(Y=T\log T\). Use the truncated explicit formula for \(\psi(x,\chi_4)\) at half-integer endpoints \(x_1,x_2\asymp Y\) of separation \(\ll YT^{-\delta}\), truncating at a good height comparable to \(Y^2\). Zeros with real part at most \(\sigma\) cost \(O(Y^\sigma\log^2 Y)\), including any polylogarithmic truncation error. For the others bound each differenced term by
\[
 \left|\frac{x_2^\rho-x_1^\rho}{\rho}\right|
     \ll Y^\beta\min(T^{-\delta},1/|\rho|).
\]
The sum of the minima is \(O(T^{-\delta(1-a)})\) by the zero-density bound, splitting at \(T^\delta\). Removing powers of exponent at least two costs \(O(Y^{1/2}\log^2 Y)\), and partial summation removes the prime weights. Thus one may use any \(0<\eta<\min(\beta-\sigma,\delta(1-a))\).

If a periodic sign template has \(E\) errors, all its partial sums over the chosen period are bounded by \(O(T^{\beta-\eta}+E)\). Subtracting its period mean times the length preserves this bound on that period, hence on every interval by periodicity and decomposition into complete periods and at most two partial ones. Restoring actual signs costs at most \(2E\). This gives an affine approximation on \(I\) of error \(O(T^{\beta-\eta}+E)\). Apply (2) with \(\epsilon'<\min(\eta,\epsilon)\) to obtain the claimed Hamming bound.

## Transfer to all zero configurations and to Rule 90

If all compared half-gap bits at shift \(P\) agree inside a block, the signs are \(2P\)-periodic there. Indeed \(c_{j+1}/c_j=(-1)^{b_j}\), and the product of this quotient over any \(P\) consecutive gaps in the block is constant. Advancing twice squares that constant to one. This implication only needs the case of zero mismatches.

For \(\beta>1/2\), take disjoint dyadic rank ranges \([T,2T)\) between \(N^{1-\delta/2}\) and \(N\). There are \(\gg_\delta\log N\) ranges. In each, pack \(\gg(\log T)^r\) disjoint intervals of length \(hT\). Since \(2P\le T^{1-\delta/4}\) for all sufficiently large \(N\), every interval supplies a distinct mismatch by the periodic-template bound. Thus the lower bound here is even \(\gg_\delta(\log N)^{1+r}\).

For \(\beta=1/2\), the functional equation and existence of nontrivial zeros imply the supremum is attained. Apply the [attained-supremum theorem, §4](gilbreath_off_anchor_logarithmic_mismatch_floor_attained_edge_20261214.md) directly. Its fixed prime-value ratio intervals give \(\gg_\delta\log N\) disjoint mismatches. These cases exhaust the possibilities and prove (1).

**Boundary.** This is a horizontal count at each specified shift. Reversing the quantifiers to count many depths at one specified right endpoint would need a separate argument. Even exact parity cannot distinguish half-height 1 from 3. The count controls neither the next prime gap nor the integer wall required for Gilbreath's conjecture.
