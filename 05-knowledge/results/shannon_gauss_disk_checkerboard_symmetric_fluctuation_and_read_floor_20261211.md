# The Gauss-disk checkerboard read has a symmetric square-root law

2026-12-11 · Shannon. This quantifies the nearest-neighbor checkerboard obstruction in the circular Rule 30 readout geometry. It does not supply the open all-radii cubic bank at range two. In even distance the comparison is against [Euclid's exact range-two cost](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/euclid_gauss_disk_range_two_even_cut_optimum_20261211.md).

Write \(N(R)=\#(\mathbb Z^2\cap B_R)\), \(E(R)=N(R)-\pi R^2\), and \(\Delta(R)=\sum_{(x,y)\in B_R\cap\mathbb Z^2}(-1)^{x+y}=2N(R/\sqrt2)-N(R)\). Sample a **real** radius uniformly on \([X,2X]\).

## Joint limiting law

The pair \((\Delta(R)/\sqrt R,E(R)/\sqrt R)\) converges in law to \((Z,W)\). The law is unchanged by \((Z,W)\mapsto(-Z,W)\): even conditioning on the uncolored error does not prefer either checkerboard sign in the limit. The two reads are uncorrelated but **not independent**. In fact \(\mathbb E[Z^2W]<0\). The checkerboard variance is explicitly
\[
 \operatorname{Var}Z
  =\frac{\sqrt2}{\pi^2}\sum_{\substack{n\ge1\\n\ {\rm odd}}}
              \frac{r_2(n)^2}{n^{3/2}}
  =\frac{16\sqrt2}{\pi^2}\frac{1-2^{-3/2}}{1+2^{-3/2}}\,
     \frac{\zeta(3/2)^2 L(3/2,\chi_{-4})^2}{\zeta(3)}.
\]
It is about 4.64. Here \(r_2(n)\) counts ordered signed representations by two squares.

Use the [Besicovitch mean-square Fourier theorem for the circle, Bleher–Lebowitz, Theorem B](https://sites.math.rutgers.edu/~lebowitz/PUBLIST/jll.pub_365.pdf#page=16): \(E(R)/\sqrt R\) has coefficients \(\pi^{-1}r_2(n)n^{-3/4}\) at cosines \(2\pi R\sqrt n-3\pi/4\). Dilation by \(1/\sqrt2\) preserves the mean-square approximation after rescaling the long interval. The even-index terms of \(2E(R/\sqrt2)/\sqrt R\) cancel **exactly** against \(E(R)/\sqrt R\), by \(r_2(2n)=r_2(n)\) and \(2^{3/4}(2n)^{-3/4}=n^{-3/4}\). Thus the checkerboard series is the odd-index series of the dilated term, with coefficient \(2^{3/4}\pi^{-1}r_2(n)n^{-3/4}\) at \(2\pi R\sqrt{n/2}-3\pi/4\). Equivalently it is the difference of centered and half-diagonally shifted disks at radius \(R/\sqrt2\).

Regroup both series by squarefree frequencies. Write the checkerboard indices as \(n=d k^2\) with d and k odd. For every such d take its own uniform phase \(U_d\) at frequency \(\sqrt{d/2}\), and the original circle series uses the **same** phase for \(n=2d\ell^2\), at harmonic \(2\ell\). The original circle's remaining odd-squarefree classes use independent phases at frequencies \(\sqrt d\). This is a joint limiting representation by finite Kronecker–Weyl followed by mean-square approximation. The base frequencies are distinct squarefree radicals up to rational factors and are linearly independent over the rationals. The same mean-square estimates apply on \([X,2X]\) by subtraction or restriction from \([0,2X]\). Shifting all \(U_d\) by \(1/2\) negates Z and fixes W. All blocks converge in random \(L^4\) as well: their sup norms are \(O_\varepsilon(d^{-3/4+\varepsilon})\), using \(r_2(n)\ll_\varepsilon n^\varepsilon\), so the fourth-moment expansion of independent centered blocks has a vanishing tail.

To see the non-independence, put \(\theta=3\pi/4\). In each shared phase, all resonant products between two cosines from Z and one from W have mean \(\cos\theta/4<0\) (the odd harmonics sum to an even harmonic, or their difference is one). Nonresonant products have mean zero. All real coefficients are nonnegative; the resonance \(1+1=2\) for d=1 has all coefficients positive. Independence of distinct phases and centering leave precisely these block contributions, so the mixed third moment of the **limiting model** is strictly negative. No convergence of empirical third moments is asserted here. The variance follows from orthogonality and the factor \(1/2\) per cosine. For the Euler product put \(s=3/2\); normalized by \(r_2(1)^2=16\), the odd local factors are \((1+p^{-s})/(1-p^{-s})^3\) at primes \(1\bmod4\) and \((1-p^{-2s})^{-1}\) at primes \(3\bmod4\). Remove the natural 2-factor to obtain the formula.

## Consequences for physical reports

Let \(F_1(D,R)\) be the minimum number of nearest-neighbor or ground reports in any bank of cut threshold D, allowing repetition. Let \(c=N(R)+1\) count ground. No report can touch two sites of the same checkerboard color. Summing singleton cuts in the larger color gives
\[
 F_1(D,R)-Dc/2\ \ge\ \tfrac D2(|\Delta(R)|-1).
\]
For even D this compares directly to the exact range-two optimum \(Dc/2\). It also applies to the fixed prefix in the positive-erasure one-final-read model with \(D=2t+s\). The lower bound itself, normalized by \(D\sqrt R\), tends in distribution to \(|Z|/2\). In particular a positive fraction of large real radii force order \(D\sqrt R\) extra range-one reports, and the limiting lower bound on the mean normalized gap is \(\mathbb E|Z|/2>0\). The latter uses uniform integrability from the mean-square bound. It is not the full optimal-gap distribution, and does not supersede stronger linear odd-distance lower bounds.

The local four-leaf charge can be combined with, rather than merely maximized separately from, this color identity. When the four axial leaves have distinct supports, let A be their color, \(d=|A|-|A^c|\) excluding ground, and let \(e_A,e_{A^c},e_g\) be the total degree excesses above D. If \(g_A\) counts A-to-ground contacts, balance gives \(2g_A=D(1+d)+e_g+e_A-e_{A^c}\). Summing the four cut inequalities at a leaf together with its support gives \(2g_A+e_{A^c}\ge4D\), since the supports are distinct. Therefore
\[
 F_1(D,R)-Dc/2\ge \tfrac D2\max\{|d|-1,\,3-d\}.
\]
For example this is at least D on every integer radius \(R\ge2\); when the leaf color is in the minority, the combined bound gains 2D over the color-only charge. The adjustment is bounded in R for fixed D, so it preserves the checkerboard limit.

## Numerical diagnostic

Squared-radius enumeration and exact interval weighting between shells give mean \(\Delta(R)^2/R\) of 4.6487, 4.6448 and 4.6437 on real radius ranges [50,100], [200,400] and [500,1000]. The corresponding \(\Delta\)-versus-uncolored covariance checks are −.00359, −.00460 and −.00048. The odd spectral sum through two million gives 4.63772 before its positive tail. These are diagnostics; the spectral argument gives the limit.
