# A Poisson cloud of very small jumps in a near-linear log-size totient sector

**Proved for a prescribed Bernoulli count sector.** The [regular-chart and power-log saddles](https://github.com/eliottcassidy2000/math/commit/f41c58a1b248db32eb24c33257b7f904deaf653b) discard small visible jumps in their central saddle range. In a different, off-saddle sector near \(n\asymp\log P/(\log\log P)^2\), jumps that are small but still above the cutoff have a nonzero limiting count. The condition on the count is essential; this is not the unconditional tail saddle or the derivative in Erdős #50.

Write \(L=\log P,\ \ell=\log L,\ \theta=1/\ell\), and take \(\eta=L^{-A}\) for fixed \(A>2\). A prime \(P<p\le P/\eta\) is visible; use mark \(u=P/p\) for labeling. Let \(N\) be the visible count in \(X_P=P\sum_{p>P}B_p\log(p/(p-1))\) with independent \(\Pr(B_p=1)=1/p\). Fix \(\kappa>0\) and take
\[
         n\sim \frac{\kappa\,\mathrm e}{A}\frac{L}{\ell^2},
         \qquad y=n(1-\theta).
\]
Call visible jumps with \(\eta\le u\le\theta\) small. Conditional on \(X_P>y,N=n\), their count converges to \(\operatorname{Poisson}(\kappa)\). The small marks
\[
                 \frac{\log(u/\eta)}{\log(\theta/\eta)}
\]
form in the limit a Poisson process of constant intensity \(\kappa\) on \([0,1]\), independent of the scaled overshoot \(z(X_P-y)\), which tends to \(\operatorname{Exp}(1)\). Here \(z\) solves
\[
 Z(z)=\int_0^{1-\theta} \frac{e^{-zv}}{1-v}\,dv,\qquad
 -(\log Z)'(z)=\theta,\qquad \sigma_b^2=(\log Z)''(z).
\]
The sector probability is
\[
 \Pr(X_P>y,N=n)\sim
 \mathrm e^\kappa\,\frac{L^{-n}}{n!}\,
       \frac{e^{z n\theta} Z(z)^n}{z\sigma_b\sqrt{2\pi n}} . \tag{1}
\]
In other words, the singular faces supply the factor \(\mathrm e^\kappa\), rather than \(1+o(1)\).

## Keep the local density after prescribing the low-jump coordinates

For the simplex in deficits \(v=1-u\) with \(\sum v_i<n\theta\), scale \(x=v/\theta\), and set \(\lambda=z\theta\). The normalizers of the regular and small-jump pieces become
\[
 C_b=\int_0^{(1-\theta)/\theta}\frac{e^{-\lambda x}}{1-\theta x}\,dx,\qquad
 C_*=\frac{e^{-\lambda/\theta}}{\theta}
             \int_\eta^\theta \frac{e^{\lambda u/\theta}}u\,du.
\]
The regular tilted density has mean 1. Its variance tends to 1, and \(\lambda=1+\theta+O(\theta^2)\): expand \(1/(1-\theta x)\) on \(x\le1/(2\theta)\), and use the exponentially small remaining integrals with \(1-\theta x\ge\theta\). The density converges to \(\operatorname{Exp}(1)\) in \(L^1\), with uniformly bounded moments and variation. For variation, differentiate the density on the two pieces (or differentiate under the integral of its absolute derivative); the part \(x>1/(2\theta)\) contributes at most a polynomial in \(\theta^{-1}\) times \(e^{-c/\theta}\), including its endpoint jump. Fourier inversion then gives a uniform density local CLT for sums of the regular tilted coordinates: use the uniform quadratic contraction near zero, convergence on compact annuli, and the uniform \(O(1/|t|)\) Fourier tail. In particular the density of an \(m\)-term sum is globally \(O(m^{-1/2})\), and asymptotic to \(1/(\sigma\sqrt{2\pi m})\) within \(o(\sqrt m)\) of its mean, with \(\sigma=\sigma_b/\theta\). This is the standard [exponential-tilt saddlepoint argument](https://people.eecs.berkeley.edu/~jordan/sail/readings/archive/daniels-1954.pdf).

Put \(\rho=C_*/C_b\). Since \(C_b\to1\), \(e^{-\lambda/\theta}\sim e^{-1}/L\), and \(\int_\eta^\theta (e^{\lambda u/\theta}-1)du/u=O(1)\), one has
\[
          \rho\sim \frac{A}{\mathrm e}\frac{\ell^2}{L},
          \qquad n\rho\longrightarrow\kappa.
\]
With no low coordinates the tilted slack integral is asymptotic to \(1/(\lambda\sigma\sqrt{2\pi n})\). With **exactly \(h\)** low coordinates there is a factor \(\binom nh\rho^h\) relative to the regular product normalizer. If \(h\) is fixed, condition on their tilted values. The remaining regular sum faces a threshold displaced from its mean by \(O(h/\theta)=o(\sqrt n)\), uniformly over those values. Its slack integral therefore has the same leading factor; the rescaled slack is exponential, independent of the conditioned low values, since over each bounded slack range the local density is uniform to relative \(o(1)\).

There is also a summable bound in \(h\). Feasibility gives \(h(1-\theta)\le n\theta\) so at least \(n/2\) coordinates remain regular. Their global density bound leaves the factor \(O(n^{-1/2})\) even after fixing the low values. Dividing by the regular integral thus bounds the \(h\)-sector by \(O(\binom nh\rho^h)\); there is no artificial \(\sqrt n\) loss. Summing and using \(n\rho\to\kappa\) gives the \(\mathrm e^\kappa\) factor and Poisson weights. The small tilted mark has density proportional to \(e^{\lambda u/\theta}du/u\); its normalized logarithm is asymptotically uniform even in total variation because the displayed unnormalized difference has bounded integral. This proves the marked and slack limits at the continuum level.

## Arithmetic transfer at this count

The visible Bernoulli indicators can be coupled to independent Poisson variables with total variation error \(O(\sum_{p>P}p^{-2})=O(P^{-1})\). The regular sector has log probability \(-O(n\ell)=-o(L)\), so this absolute error is negligible. This scale also makes the total correction from the single-coordinate intensity denominator \(\log(P/u)=L+O(\ell)\) negligible: \(n\ell/L\to0\). By the [effective PNT](https://annals.math.princeton.edu/wp-content/uploads/annals-v168-n2-p01.pdf) and partial summation, a mesh \(e^{-c\sqrt L}\) in \(u\) for sufficiently small constant \(c>0\) yields per-cell relative intensity \(L^{-1}du/u\) up to \(O(\ell/L)+O(e^{-c'\sqrt L})\); the product error tends to zero. The endpoints \(\eta,\theta,1\) and the finitely many tested logarithmic mark endpoints can be made bin edges, using comparable bin widths between them. Bin rounding is \(o(1/z)\) over all \(n\) coordinates, as is replacing \(P/p\) by the true log jump. Shifts of that size preserve all the stated sector asymptotics: in the tilted integral they move the rescaled threshold by \(o(1)\), and the same uniform local density argument applies.

The invisible sum has jumps at most \(2\eta\) and mean \(O(\eta/L)\). Its exponential moment at \(1/\eta\) gives probability at most \(\exp(-\eta^{-1/2}+O(1/L))\) to exceed \(\sqrt\eta=o(1/z)\). This is negligible on the sector scale since \(A>2\). Its remaining effect is covered by the same threshold shift, both for the mass and for tested overshoot intervals. Ordering the visible marks gives the \(1/n!\) in (1). All comparisons of marks can be made on intervals and finite count vectors, with no assertion of total variation between discrete primes and continuous marks.

The [finite quadrature replay](../../04-computation/check_erdos50_tiny_jump_critical_sector_20261210.js) checks the scale of the tilted rate numerically; the limiting law follows from the density argument, not from this check.

Archive transfers: [odd multiplication counts](https://github.com/eliottcassidy2000/math/commit/48b8a901460a95312afa998932aacd361600f078) suggested retaining the count and its weight separately; [five-piece cube quadrature](https://github.com/eliottcassidy2000/math/commit/28e4bd43508d3d4af01fad7938d0f8dcda1eedbb) suggested a moving rather than fixed cut; [the 27-site rank crossover](https://github.com/eliottcassidy2000/math/commit/13bf5e72ddb987411a17814a3e1c03980441c56e) suggested which normalization to check first as the small faces re-enter.
