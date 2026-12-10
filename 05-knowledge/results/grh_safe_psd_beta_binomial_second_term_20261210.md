# Safe algebraic PSD windows attain both semicircle terms

**Proved.** Among centered positive log profiles whose Fourier transforms are nonnegative, the optimal absolute spectral budget has the explicit two-term value
\[
       \inf_{\rm PSD} L^2 E_L
        =32\alpha\log(1/L)+32\beta+
          32\alpha(\log8-\gamma_{\!E}+1/2)+o(1),
\]
with \(\alpha=W/\pi,\ \beta=\pi^{-1}\sum_i a_i\log(q_i/(2\pi))\) as in the [uniform two-term theorem](grh_adaptive_signed_uniform_two_term_budget_20261210.md). The same asymptotic is attainable by **algebraic safe windows that are themselves PSD**, not merely from a signed root-reflected density. The physical carrier is a beta-binomial grid autocorrelation. The result does not claim this PSD restriction is best among all windows, or a finite sign cutoff.

## 1. The explicit logarithmic moment

The [PSD semicircle theorem](grh_narrow_window_semicircle_spectral_budget_20261210.md) identifies the unique centered extremizer with transform \([2J_1(ay)/(ay)]^2\), \(a=1/4\), and \(J=32\). Use [the equal-argument Weber–Schafheitlin integral](https://dlmf.nist.gov/10.22.E57):
\[
 I(s)=\int_0^\infty x^{-s}J_1(x)^2\,dx
   =\frac{\Gamma(s)\Gamma((3-s)/2)}
          {2^s\Gamma((1+s)/2)^2\Gamma((3+s)/2)} .
\]
Here differentiation near \(s=1\) is justified by Bessel behavior at zero and infinity. Thus \(I(1)=1/2\), and \(I'(1)/I(1)=-\log2+\gamma_{\!E}-1/2\). Substituting \(x=ay\) yields \(H=32(\log8-\gamma_{\!E}+1/2)\). The uniform sampling estimate and compactness in the two-term theorem apply with the PSD class closed under weak convergence after centering. Near-optimal PSD profiles have only the one possible continuum limit; hence this is the PSD second-order lower bound.

## 2. A positive half-profile with unit-circle roots

Fix \(n\) grid intervals and set \(w=L/(2n+4)\). On the centered half-grid \((k-n/2)w\), \(0\le k\le n\), use the weights
\[
       w_k=\frac{(3/2)_k(3/2)_{n-k}}{k!(n-k)!\,C_n^{3/2}(1)} .
\]
They are positive rationals of sum one. These are precisely the beta-binomial law with parameters \(n,3/2,3/2\): sample \(Z\) with beta law, then \(k\) binomial with parameter \(Z\). Thus \(k/n\) tends to the semicircle distribution on an interval, with mean coupling distance \(O(n^{-1/2})\).

Let \(P_n(z)=\sum w_k z^k\). The two-factor generating series \((1-z e^{i\theta})^{-3/2}(1-z e^{-i\theta})^{-3/2}\) gives
\[
       e^{-in\theta}P_n(e^{2i\theta})=C_n^{3/2}(\cos\theta)/C_n^{3/2}(1).
\]
Orthogonality with positive weight \(1-x^2\) on \((-1,1)\) gives \(n\) distinct zeros there, hence all \(n\) roots of \(P_n\) lie on the unit circle. In particular this PSD family needs no root reflection.

Convolve the half-grid with two centered width-\(w\) exponential probability boxes of tilts \(2,3\). Let the full profile be its autocorrelation, translated to \([0,L]\). It is a nonnegative probability density whose centered Fourier transform is a square modulus, and its support width is exactly \(2(n+2)w\). Its Mellin polynomial factors are the grid polynomial and its reciprocal read at \(e^{(\sigma-s)w}\), so all their zeros are on \(\Re s=\sigma=3/2\). The four box factors have zero lines \(\sigma\pm2,\ \sigma\pm3\), none in the actual detection strip \(1<\Re s<3/2\). The strip, not the entire left half-plane, is what the [converse argument](grh_fixed_arbitrarily_narrow_differential_window_20261210.md#4-converse-for-this-same-fixed-window) needs. The base is positive on the real axis, so the real differential multiplier has the required negative sign below \(\sigma\). Distinct box tilts \(\pm2,\pm3\) give piecewise exponentials by partial fractions, so its derivative kernel has algebraic values whenever the argument and \(e^L\) are algebraic.

## 3. Quantitative convergence up to the second term

Take \(n\asymp \lambda^{100}\), \(\lambda=\log(1/L)\). The beta-binomial coupling gives error \(O(Y/\sqrt n)\) for the half-grid transform on \(|y|\le Y=\lambda^{10}\) in the full normalized frequency \(y\); the \(n/(n+2)\) scale correction is smaller. Ordinary width-\(w\) boxes cost \(O((Y/n)^2)\) in modulus. Integrated against \(y(1+|\log y|)\) on this interval the total is \(o(\lambda^{-1})\).

For completeness the principal-zone bound follows directly from the grid coefficients. On the left half \(k\le n/2\), the sizes of \(w_k,\Delta w_k,\Delta^2w_k\) are respectively
\[
 O(n^{-3/2}(k+1)^{1/2}),\quad O(n^{-3/2}(k+1)^{-1/2}),
 \quad O(n^{-3/2}(k+1)^{-3/2})
\]
away from endpoint jump conventions, and symmetrically on the right. This follows from \(b_k=(3/2)_k/k!\), \(b_k/b_{k-1}=1+1/(2k)\), the product \(b_k b_{n-k}\), and \(C_n^{3/2}(1)\asymp n^2\). For phase \(\theta\in[-\pi,\pi]\) with \(n|\theta|\gg1\), cut off \(K\asymp1/|\theta|\) entries at both ends. Their mass is \(O((K/n)^{3/2})\). Two discrete summations by parts in the middle bound it by \(O(w_K/|\theta|+(|\Delta w_K|+\sum_{\rm middle}|\Delta^2w|)/|\theta|^2)\), of the same order. This proves \(O((1+n|\theta|)^{-3/2})\) for the half-grid on the principal zone. The full grid square modulus is therefore \(O((1+y)^{-3})\), and its weighted contribution beyond \(Y\) in that zone is \(O(Y^{-1}\log(2+Y))\). In remote alias zones the four ordinary sinc factors multiply this principal profile by \(O(k^{-4}\min((|u|/n)^4,1))\) in the \(k\)-th alias zone; their total weighted cost is \(O(n^{-1}\log(2+n))\).

Replacing the ordinary boxes by their exponential variants costs \(O(Ln\log(2+n))\) by the compact box transform estimate in the uniform theorem. Thus \(J=32+o(1/\lambda)\) and \(H\to32(\log8-\gamma_{\!E}+1/2)\). The shifted differential factors are uniform by the same moderate-weight tilt bound, so (1) of that theorem gives the stated two terms for the actual ordinate sum. This construction keeps both nonnegative spectra and the safe Mellin strip, which are separate predicates.
