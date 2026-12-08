# Signed frequency energy of the prime-only dyadic carry

Follow-up to the [dyadic packets](tournament_grh_dyadic_carry_packets_20261208.md). We change the observation rule again: one band energy at each exact dyadic station replaces the within-octave phase search. The band energy has an explicit limit on certified bands, and it detects off-line zeros beyond them. This does not bound all bands.

Let \(W(u)=(1-u/2)_+-2(1-u)_+\) and \(M(s)=(2^s-2)/(s(s+1))\). Define
\[
U_P(v)=e^{-v/2}\sum_p \chi(p)\log p\,
   \bigl(2^{-1/2} W(pe^{-v}/2)-W(pe^{-v})\bigr).
\]
It is the consecutive log-dyadic difference of the normalized *primes-only* response. Define its signed Gaussian frequency response and band energy at the exact station \(t=j\log2\):
\[
Z_P(t,\omega)=\int_{\mathbb R}\frac{e^{-h^2/(2t)}}{\sqrt{2\pi t}}\,
               U_P(t+h)e^{-i\omega h}\,dh,\qquad
{\cal E}_I(t)=\sqrt{\frac t\pi}\int_I |Z_P(t,\omega)|^2\,d\omega.
\]
The Gaussian acts on the signed response before the modulus. The frequency width is \(t^{-1/2}\); the log-height observation width is \(\sqrt t\). These are different from the spatial width of the shrinking packets in the earlier criterion.

## 1. Removing prime powers costs no surviving band energy

Let \(U\) use \(\Lambda(n)\chi(n)\) in place of the prime sum. Consider first the normalized undifferenced square contribution. By the prime number theorem in progressions and partial summation with the piecewise-linear \(W\), it is
\[
\frac12\,{\bf1}_{\chi^2\ {\rm principal}}M(1/2)
   +O_\chi(e^{-c_\chi\sqrt v})
\]
as \(v\to\infty\); the implied constant and \(c_\chi>0\) may depend on fixed conductor. The formula follows by replacing the prime count weighted by \(\log p\) by Lebesgue measure up to \(p\le\sqrt{2e^v}\), with \(u=p^2/e^v\). The carry kills the constant exactly, including when \(\chi\) is quadratic or principal. Powers of exponent at least three contribute \(O((1+v)^2 e^{-v/6})\) by the elementary bound that their prime bases are at most \((2e^v)^{1/3}\). The entire prime-power carry is bounded for all real \(v\) and vanishes sufficiently far to the left. In the Gaussian integral split at \(|h|=t/2\): the tail is exponentially small and the center gives \(Z_P-Z=O_\chi(e^{-c'_\chi\sqrt t})\), uniformly in \(\omega\). The same replacement is negligible in the full-band energy norm by Plancherel, since this is the Gaussian-weighted local norm of the carry in \(v\).

## 2. Exact from the explicit formula

Put \(\rho=\beta+i\gamma\), \(x_\rho=\beta-1/2\), and \(a_\rho=-m_\rho M(\rho)(2^{\rho-1/2}-1)\) for distinct nontrivial zeros with multiplicity \(m_\rho\). The standard Dirichlet explicit formula after Gaussian smoothing gives
\[
Z_P(t,\omega)
=\sum_\rho a_\rho e^{(\rho-1/2)t}
             \exp\!\left(\tfrac t2(\rho-1/2-i\omega)^2\right)
  +O_{\chi,I}(e^{-c_\chi'\sqrt t})\qquad(\omega\in I).
\]
Indeed the normalized carry introduces \(2^{s-1/2}-1\), and the centered modulation introduces the displayed Gaussian factor. Shift from \(\Re s>1\) to \(-1/4\). The principal pole at 1 is canceled by \(M(1)\); the left contour has real exponential rate \(-3/4+(3/4)^2/2=-15/32\); the possible pole at 0 gives a polynomial factor in \(t,\omega\) times an exponential with rate at most \(-3/8\). The zero sum is absolutely summable at every fixed \(t\); in fact \(\sum |a_\rho|<\infty\) by the usual \(O_\chi(T\log(2+T))\) count and \(M(\rho)=O((1+|\gamma|)^{-2})\). See [Li's Dirichlet explicit formulas](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-48/issue-2/Explicit-formulas-for-Dirichlet-and-Hecke-L-functions/10.1215/ijm/1258138394.pdf).

The real growth exponent of a summand is
\[
R_\rho(\omega)=x_\rho+\tfrac12 x_\rho^2-\tfrac12(\gamma-\omega)^2.
\]
When \(x_\rho<0\) it is negative for every \(\omega\). When \(x_\rho=0\) it is a frequency packet of width \(t^{-1/2}\). When \(x_\rho>0\) there is an open detectable interval around \(\gamma\). The old \(\log 2\) carry multiplier cannot vanish for this last case.

## 3. Visible growth versus certified cancellation

**Detection.** For a bounded nondegenerate closed interval \(I\), let \(B_I=\sup_{\rho,\ \omega\in I}R_\rho(\omega)\). If \(B_I>0\), then
\[
\lim_{t=j\log2\to\infty}\frac{\log {\cal E}_I(t)}{2t}=B_I.
\]
Upper bound: take absolute values *after* forming the spectral expression; the summable coefficient bound suffices. Lower bound: only finitely many ordinates can compete at a positive rate on \(I\). Pairwise rate ties occur at at most one frequency per pair of different ordinates. For equal ordinates the function \(x+x^2/2\) is strictly increasing on the strip, so no tie for distinct zeros. On a small open interval within \(I\) choose a unique leader with rate arbitrarily close to \(B_I\) and a strictly positive uniform separation from every other exponent. Its modulus dominates there, regardless of phase. This gives the lower bound for all sufficiently large \(t\), not just a subsequence, and does not require a rightmost zero. In particular, a zero to the right of the line cannot be hidden by signed interference if one integrates across any neighborhood of its ordinate.

**Cancellation on a certified band.** Suppose the interval \(I\) is at distance strictly greater than \(\sqrt5/2\) from the ordinates of all right-of-line zeros. Then their contribution is exponentially small: \(x+x^2/2\le5/8\). The signed frequency energy is bounded and converges:
\[
\lim_{t\to\infty}{\cal E}_I(t)
=\sum_{\beta=1/2,\ \gamma\in I^\circ}|a_\rho|^2
  +\tfrac12\sum_{\beta=1/2,\ \gamma\in\partial I}|a_\rho|^2.
\]
To prove this, the remaining left-of-line zeros also cause no limiting mass: for each fixed such zero its scaled \(L^2\) norm is bounded by \(|a_\rho|e^{t(x_\rho+x_\rho^2/2)}\to0\), and the coefficient sum dominates. For line zeros each normalized Gaussian has scaled \(L^2\) norm at most 1. The overlap of Gaussians with distinct fixed ordinates is at most \(\exp(-t|\gamma-\gamma'|^2/4)\); then truncate the absolutely summable coefficients before taking the limit. Thus no spacing conjecture is invoked, even at multiple zeros. The archimedean and prime-power errors vanish in the scaled norm. For example the [Platt–Trudgian certification](https://arxiv.org/abs/2004.09765) makes the zeta assertion unconditional on every closed band within \([-3\cdot10^{12}+2,3\cdot10^{12}-2]\), for arbitrarily large prime sampling heights.

Consequently GRH is equivalent to bounded \({\cal E}_{[k,k+1]}(j\log2)\) for every integer \(k\) and fixed primitive character. The constants may depend on conductor and band. This is an arithmetic-average reformulation: not uniform in \(\chi,t,\omega\) simultaneously. Also no samples at secondary dyadic phases are required.

## 4. What to bound on the prime side

If \(V(u)=2^{-1/2}W(u/2)-W(u)\) and \(b_p=\chi(p)\log p\), expand before squaring:
\[
{\cal E}_I(t)=\sqrt{\frac t\pi}
 \iint g_{\sqrt t}(h)g_{\sqrt t}(h')U_P(t+h)
         \overline{U_P(t+h')}
    \left[\int_I e^{-i\omega(h-h')}\,d\omega\right]dh\,dh'.
\]
Here \(U_P(v)=e^{-v/2}\sum_p b_p V(pe^{-v})\). The bracket is the signed sinc kernel times the center-frequency phase, not a nonnegative pair count; the full quadratic form is nonnegative. Taking absolute values pairwise erases both \(V\)'s opposed pieces and the signed sinc. The model and residual for the compact window may not be reused without applying this same two-height kernel to both. A concrete sufficient estimate is \(O_{\chi,k}(1)\) for this quadratic form on every unit band at the dyadic stations, including the actual prime-pair residual. Proved above on bands protected from right-of-line zeros, but no arithmetic estimate on arbitrary bands is supplied.

For \(I=\mathbb R\), Plancherel gives the particularly simple exact identity
\[
{\cal E}_{\mathbb R}(t)=\frac1{\sqrt{\pi t}}\int_{\mathbb R}
 e^{-h^2/t}|U_P(t+h)|^2\,dh.
\]
It is another sufficient single budget; under GRH it tends to \(\sum_{\beta=1/2}|a_\rho|^2\). For that assertion one can apply the unsmoothed explicit formula, whose zero series is absolutely and uniformly convergent after normalization on GRH because \(M(\rho)=O(\gamma^{-2})\); or use the Gaussian overlap with full frequency integration. This average tends to a constant even though the unaveraged energy generally oscillates.
