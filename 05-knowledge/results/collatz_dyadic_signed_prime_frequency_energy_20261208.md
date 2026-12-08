# Signed prime energy after a frequency window

**Status.** Exact packet and pair identities, an unconditional zero-detection criterion, and a low-frequency cancellation formula obtained from the known Dirichlet theorem. No independent proof of the critical-line bound is asserted. The [Lean verification](https://math.mit.edu/~drew/shortgrh/) concerns Dirichlet L-functions, not arbitrary automorphic L-functions.

This continues the [Collatz doubling and cutoff bounds](collatz_dyadic_uniform_dirichlet_euler_jets_20261208.md) and complements the [difference-gap model](tournament_grh_prime_pair_model_original_window_20261208.md) and [gamma parity model](tournament_grh_mirror_gamma_energy_20261208.md). The correlations below use the actual prime weights, not a Hardy–Littlewood replacement.

## 1. Put both scales in the same frequency register

Fix a primitive Dirichlet character \(\chi\), allowing the primitive principal character of conductor 1. Take \(W\) real, smooth, nonzero and compactly supported in \((1,2)\); write \(\widehat W(s)=\int_0^\infty W(u)u^{s-1}du\) for its Mellin transform. Define
\[
A(X,t)=\sum_n\Lambda(n)\chi(n)W(n/X)(n/X)^{-it},\qquad
D(X,t)=A(2X,t)-2A(X,t).
\]
Use the local phase at **each** scale. Its principal main term \(X\widehat W(1-it)\) cancels for every \(t\), not just at zero. If instead \(A(2X,t)\) is phased using \(n/X\), a factor \(2^{-it}\) remains on it and the main term no longer cancels for generic \(t\).

Readdress \(n\) in the smaller packet as \(k=2n\). Then
\[
D(X,t)=\sum_{2X<k<4X}b_X(k)(k/(2X))^{-it},\qquad
b_X(k)=W(k/(2X))\left(\Lambda(k)\chi(k)-2{\bf1}_{2\mid k}\Lambda(k/2)\chi(k/2)\right).
\]
This is an even/odd packet comparison. The two terms inside a common address are both supported only at powers of 2. Aside from these, the larger scale lives on odd addresses and the smaller scale on even addresses. The decomposition is exact but does not make their frequency readouts orthogonal.

For a bounded interval \(I\) of positive length, set \(K_I(v)=\int_I e^{-itv}dt\). The energy after the frequency window is
\[
E_I(X)=\int_I |D(X,t)|^2\,dt
=|I|\sum_k|b_X(k)|^2+
2\Re\sum_{k>\ell} b_X(k)\overline{b_X(\ell)}\,K_I(\log(k/\ell)).
\]
Denote the second term by \(R_I(X)\). This is the signed pair statistic: form the complex cross term **before** taking the real part. Replacing either the weights or the kernel by absolute values discards the target cancellation. The same identity holds for an apodized frequency window on replacing the indicator of \(I\) by its taper in the transform.

At fixed conductor the prime number theorem gives, with \(B=\int W(u)^2du>0\),
\[
\sum_k|b_X(k)|^2=6BX\log X+O_W(X)+o_\chi(X).
\]
Indeed the large-scale diagonal contributes \(2BX\log X+O_W(X)\), the small-scale diagonal contributes \(4BX\log X+O_W(X)\), and the overlap has only boundedly many powers of two of bounded weight. Higher prime powers contribute \(O_W(\sqrt X\log^3(2X))\). To obtain the \(O(X)\) remainder in the leading prime term use partial summation with the classical PNT error. By [Montgomery–Vaughan's mean-value estimate](https://personal.science.psu.edu/rcv4/personal/Publications/s2-8-1-73.pdf) and the frequency spacing \(\gg X^{-1}\), on an interval of length \(T\),
\[
E_I(X)=\left(T+O(X)\right)\sum_k|b_X(k)|^2
\]
in the sense of an additive error \(O(X\sum_k|b_X(k)|^2)\), independent of the band's center. Thus \(T\gg X\) with \(T/X\to\infty\) is a diagonal regime. It is not the estimate on a fixed-width band.

## 2. A fixed band still sees every off-line zero

On the octave \([2^j,2^{j+1}]\) define
\[
\mathcal E_j(I)=\int_{2^j}^{2^{j+1}} E_I(X)\frac{dX}{X}.
\]
Let \(\beta_*=\sup_\rho\Re\rho\), over the nontrivial zeros of \(L(s,\chi)\). Then for **any** fixed bounded interval \(I\) of positive length, even if it excludes frequency zero,
\[
\limsup_{j\to\infty}\frac{\log_2\mathcal E_j(I)}{2j}=\beta_* .
\]
The upper bound follows from the smooth explicit formula, derived here by Mellin inversion:
\[
D(X,t)=\sum_{\rho} m_\rho(2-2^\rho)X^\rho\widehat W(\rho-it)+O_{\chi,W,I}(1).
\]
The sum is over distinct zeros with multiplicities \(m_\rho\). For \(\Re s>1\) invert \(-L'/L(s,\chi)(2^s-2)\widehat W(s-it)X^s\), then shift to \(\Re s=-1/2\). The pole of a principal \(L\)-function at 1 is killed; a trivial zero at 0 contributes \(O(1)\). On the left line the functional equation and the absolutely convergent log derivative at \(\Re(1-s)=3/2\) give \(O(\log(q(2+|\Im s|)))\) for the log derivative. Move the horizontal sides along heights separated from the zeros using the standard unit-height zero count and local log-derivative expansion. Rapid Mellin decay then justifies the shift and the absolutely convergent sum, uniformly for bounded \(t\).

For the lower bound, suppose \(\mathcal E_j(I)\ll 2^{2j\theta}\) for some \(\theta<\Re\rho_0\). For any \(g\in L^2(I)\), blockwise Cauchy–Schwarz shows that
\[
\int_1^\infty\int_I D(X,t)\overline{g(t)}\,dt\ X^{-s}\frac{dX}{X}
\]
is holomorphic for \(\Re s>\theta\). For \(\Re s>1\), this is
\[
-\frac{L'}{L}(s,\chi)(2^s-2)\int_I\widehat W(s-it)\overline{g(t)}\,dt
\]
minus an entire correction from \(0<X<1\). The correction is compactly supported away from zero: the first possible nonzero von Mangoldt term is \(n=2\) and the larger packet has \(n<4X\). At \(\rho_0\) choose \(g(t)=\widehat W(\rho_0-it)\). Its squared norm is positive because the nonzero entire transform cannot vanish on an interval. Also \(2^{\rho_0}\ne 2\) since \(\Re\rho_0<1\). Hence the putative holomorphic function has a nonremovable pole. The argument avoids any assumption that distinct zero ordinates are isolated after reduction modulo the dyadic sampling frequency.

Consequently the estimate \(\mathcal E_j(I)\ll_{\chi,W,I,\epsilon} 2^{(1+\epsilon)j}\), for every \(\epsilon>0\), is equivalent to the critical-line assertion for this character. **Only an upper bound on the signed off-diagonal sum is needed:** since the diagonal is \(O(X\log X)\), an upper bound
\[
\int_{2^j}^{2^{j+1}} R_I(X)\,\frac{dX}{X}\ \ll_{\chi,W,I,\epsilon}\ 2^{(1+\epsilon)j}
\]
suffices. One need not prove an asymptotic or control the absolute values of individual signed pairs. This is a specific arithmetic target for an independent argument, not a bound deduced from the packet encoding.

## 3. What the signed term does using the established Dirichlet theorem

On the critical line the smooth explicit formula gives \(E_I(X)=O_{\chi,W,I}(X)\). Thus, for any fixed band, the actual pairs cancel the entire \(6B|I|X\log X\) diagonal, up to \(O_{\chi,W,I}(X)\):
\[
R_I(X)=-|I|\sum_k |b_X(k)|^2+O_{\chi,W,I}(X).
\]
More generally, for a fixed-width window centered at \(t_0\), the same argument gives \(O_{\chi,W,|I|}(X\log^2(2+|t_0|))\) for the energy, by summing \((1+|\gamma-t|)^{-A}\) against the unit-height zero count. The logarithm includes a fixed conductor constant.

The order-\(X\) remainder has an exact nonzero mean on logarithmic scales:
\[
\lim_{Y\to\infty}\frac1Y\int_1^{e^Y}\frac{E_I(X)}{X}\frac{dX}{X}
=\sum_{\gamma} m_\gamma^2 |2-2^{1/2+i\gamma}|^2
  \int_I|\widehat W(1/2+i(\gamma-t))|^2dt>0 .
\]
The absolute uniformly convergent Hilbert-valued series for \(X^{-1/2}D\) allows termwise Cesàro averaging. Different ordinates are orthogonal in the infinite logarithmic mean, but equal ordinates are grouped first, so multiplicities are squared. On a single octave a pair has the exact overlap \(\int_{j\log2}^{(j+1)\log2}e^{i(\gamma-\eta)y}dy\). A nonzero dyadic alias \(\gamma-\eta=2\pi k/\log2\) is killed on integrating the whole octave, although it would not be killed by sampling at \(2^j\) alone. No cancellation of every off-diagonal zero pair on a single octave is claimed.

Thus the frequency window and dyadic packet construction preserve a positive order-\(X\) signal even after cancellation of the larger prime diagonal. The original independent-proof problem is to establish the one-sided aggregate pair bound in §2 without using known zero confinement.

## 4. Prime-only packets retain the criterion; squares shift the mean

Replace every \(\Lambda(n)\) in the packets by \((\log n){\bf1}_{n\text{ prime}}\), and call the resulting difference \(D_{\rm p}\). By Chebyshev, \(\sum_{k\ge2,\,p^k\le4X}\log p=O(\sqrt X)\), so \(D-D_{\rm p}=O_W(\sqrt X)\) uniformly in \(t\). The square-root octave criterion is therefore unchanged by removing all higher prime powers, by the triangle inequality in the octave Hilbert space. The exact growth exponent is unchanged as well: if \(\beta_*>1/2\), the error cannot affect that exponent, and when \(\beta_*=1/2\) the mean computed below gives a positive lower bound along some octaves.

At the finer order-\(X\) energy scale, however, prime squares matter. Let \(d_2=1\) when \(\chi^2\) is principal and \(0\) otherwise. The fixed-modulus prime number theorem, applied to \(\chi(p)^2\log p\), gives
\[
X^{-1/2}(D(X,t)-D_{\rm p}(X,t))
 \longrightarrow \frac{d_2}{2}(\sqrt2-2)\widehat W(1/2-it)
\]
uniformly on bounded frequency windows. Indeed the prime-square part of \(A(X,t)\) is a prime sum with weight \(W((p/\sqrt X)^2)(p/\sqrt X)^{-2it}\); the substitution \(u=(p/\sqrt X)^2\) gives \(\widehat W(1/2-it)/2\) in its main term. All powers of exponent at least three have total weight \(O(X^{1/3}\log X)=o(\sqrt X)\). Therefore, under the known Dirichlet theorem, the log-mean formula in §3 for prime-only energy is exactly the same except that the central coefficient uses \(m_0+d_2/2\) instead of \(m_0\), taking \(m_0=0\) if there is no central zero and including the term at zero when this new coefficient is nonzero. The other ordinates are unchanged. In particular prime squares are negligible for deciding the exponent, but not for predicting the quadratic-character frequency profile.
