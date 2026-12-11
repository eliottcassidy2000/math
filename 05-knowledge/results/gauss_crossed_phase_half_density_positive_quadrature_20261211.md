# A positive phase quadrature at half the reconstruction density

[Shannon's positive Gauss–Legendre test](https://github.com/eliottcassidy2000/math/blob/41be44fa579e66a3c07227e43b3b48930c592b12/05-knowledge/results/shannon_one_sided_rh_gauss_legendre_log_knots_20261211.md) preserves one sign on a near-linear log clock. The [pointwise envelope reconstruction](https://github.com/eliottcassidy2000/math/blob/a77ff314444ff10fbfdedf8338a0bd81f792fa64/05-knowledge/results/gauss_crossed_phase_sharp_block_sampling_20261211.md) costs \(X\log X/(\pi a)\) nodes on \([X,2X]\) for the smoother \(E_a(t)=\exp[-2\cosh(at)]\). To test one sign, one does not need to reconstruct the function between nodes. Below the Laplace transform is approximated with nonnegative quadrature weights on \((1/(2\pi a)+o(1))X\log X\) nodes per dyadic block. For \(a=\pi\) this gives \(1/(2\pi^2)\) as the leading block coefficient for the RH test. The inequality at these nodes remains open. [Shannon independently found the same half-density window construction and envelope lower bound](https://github.com/eliottcassidy2000/math/blob/67d63197ce2d0de31b5355112bc4f0f2a60a24a5/05-knowledge/results/shannon_one_sided_rh_half_nyquist_positive_grid_20261211.md) in the parallel pass. Section 4 strengthens the lower bound to smooth phases of *exactly unit modulus*, for both integration and reconstruction.

## 1. A bank of positive Gaussian-ended windows

Take dyadic \(X_i=2^i\) with a fixed sufficiently large starting index. Write \(\sigma_i=\sqrt{X_i/\log X_i}\), let \(\Phi\) be the standard normal cumulative distribution, and put
\[
 w_i(x)=\Phi((x-X_i)/\sigma_i)-\Phi((x-X_{i+1})/\sigma_{i+1}).
\]
The windows telescope exactly to the initial Gaussian step, up to an arbitrarily late terminal step. For \(X=X_i\) write \(D=20X/\sqrt{\log X}\), \(W=a^{-1}\log(30X)\), \(Q=W+20\sqrt{\log X}\), \(h=2\pi/Q\). Retain the nodes \(y=jh\) in \([X-D,2X+D]\) and use weights \(h w_i(y)\). They are nonnegative for all sufficiently large i: monotonicity of \(\Phi\) shows \(w_i(x)\ge0\) when \(x\ge X-X\sigma_i/(\sigma_{i+1}-\sigma_i)\), and this boundary lies well left of the retained window. The node count is \((X+2D)Q/(2\pi)+O(1)\).

Let \(|\widehat f(t)|\le E_a(t)\) in the convention \(\widehat f(t)=\int f(x)e^{-itx}dx\). For every compact set of complex z with \(|\Re z|<1\), we have the uniform quadrature error
\[
 \int_{\mathbb R} w_i(x)e^{zx}f(x)\,dx
   =\sum_{y\ {\rm retained}} h w_i(y)e^{zy} f(y)+O(e^{-4X}).
 \tag{1}
\]
The error is analytic in z, and summable locally normally across the blocks.

**Proof of (1).** First truncate \(\widehat f\) at \(|t|\le W\). The discarded inverse transform is uniformly \(O_a(e^{-30X}/X)\), since \(2\cosh(a|t|)\ge e^{a|t|}\). The \(e^{zx}\)-weighted absolute mass of the window, either in the integral or on the scaled grid, is \(O(e^{3X})\) for \(|\Re z|\le1\): use \(|w_i|\le1\) on the padded block, and the Gaussian tails outside it. More precisely outside the block the tails are bounded by \(2e^{-(X-x)^2/(2\sigma_{\max}^2)}\) on the left and \(2e^{-(x-2X)^2/(2\sigma_{\max}^2)}\) on the right, where \(\sigma_{\max}\le\sqrt{2X/\log X}\). Starting at distance D, integrating or summing those tails with \(e^{|x|}\) costs \(O(e^{-20X})\). This follows by expanding the exponent at distance D: the Gaussian penalty there is at least \(100X\), and its slope there is at least \(10\sqrt{\log X}\), which dominates the linear weight. Thus the spectral truncation and the spatial truncation both cost much less than the displayed error.

For one retained Fourier tone \(e^{itx}\), the exact window transform, by integration by parts, is
\[
 A_i(s)=\int_{\mathbb R}w_i(x)e^{sx}\,dx
       =\frac{e^{sX_{i+1}+\sigma_{i+1}^2 s^2/2}
                    -e^{sX_i+\sigma_i^2s^2/2}}{s},
\]
with the removable value at s=0. Poisson summation gives the full trapezoidal read as \(\sum_{\ell\in\mathbb Z} A_i(z+it-i\ell Q)\). The central term is the integral. For \(|t|\le W\) and z in the specified compact set, the other terms have imaginary part of absolute value at least \(10\sqrt{\log X}+(|\ell|-1)Q\) for sufficiently large i. Their Gaussian exponent is at most \(-50X+O(X/\log X)\) before the \(e^{\Re z X_{i+1}}\) factor, and the extra \((|\ell|-1)Q\) makes their sum uniformly \(O(e^{-20X})\). Integrate the estimate in t against the truncated \(\widehat f/(2\pi)\), whose L1 norm is bounded. This proves (1). Unlike pointwise cardinal reconstruction, quadrature only has to suppress aliases of the integral's zero frequency, so its clock spacing is \(2\pi/Q\) rather than \(\pi/Q\).

## 2. One sign on this bank is equivalent to RH

Let f be the real zeta crossed phase with smoother \(E_a\), \(0<a\le\pi\), and let \(B=1-\sup_\rho\Re\rho\) for the nontrivial zeta zeros. The [zero barrier](https://github.com/eliottcassidy2000/math/commit/1a807aae6d302729709ee94f142bafc2f33c3faf) says that the transform \(L(z)=\int_0^\infty e^{zx} f(x)dx\) is analytic to the left of B and has poles at real parts approaching B from the right, or on B. It is analytic in a neighborhood of the *real* point B. Equivalently one can check this directly from the crossed ratio and absence of real nontrivial zeta zeros, subtracting the negative-half-line integral, which is analytic for \(\Re z\ge0\) because the kernel has unconditional negative-side exponential decay. The removable ratio at s=1 causes no real pole. The positive-side continuum bound under RH follows by contour shift below height 1/2.

Suppose an eventual sampled upper bound \(f(y)\le C_b e^{-by}\) holds for every \(b<1/2\). If RH fails, choose \(B<b<1/2\). For sufficiently late blocks the series
\[
 D(z)=\sum_i\sum_{y\ {\rm retained}} h_i w_i(y)e^{zy}\,[C_b e^{-by}-f(y)]
\]
has nonnegative coefficients as a general Dirichlet series. It initially converges for \(\Re z<B\), using the continuum estimates strictly below the barrier (or boundedness for \(\Re z<0\) when B=0). The part containing \(C_b e^{-by}\) is analytic for \(\Re z<b\). By (1), the remaining series is the continuous \(L(z)\), up to an analytic function in a neighborhood of B: the windows telescope to \(\Phi((x-X_{i_0})/\sigma_{i_0})\), whose difference from the positive-half-line indicator has Gaussian tails; the quadrature errors are locally normally summable. All initial exchanges follow by absolute convergence on \(\Re z<B\), since the padded block tails are exponentially small and the interior weights are at most one. Thus \(D(z)\) must have convergence abscissa exactly B, as convergence strictly farther would contradict the poles with real parts arbitrarily close to B. But it is analytic at the real point B, impossible for a Dirichlet series with nonnegative coefficients. The latter fact follows by Taylor expansion about a real point slightly left of the convergence boundary: every derivative coefficient there is nonnegative, so a disk crossing the boundary would imply convergence at a real point to its right by monotone summation. This contradiction proves RH. Replacing f by −f proves the lower-bound form; RH implies either test by the continuum bound. No pointwise interpolation of the sampled sign is needed.

## 3. Envelope-only lower bound for block integration

The factor of two has a matching elementary lower bound for estimating an **unweighted block integral** under the same spectral envelope. This lower bound is not a lower bound for every possible arithmetic proof. Given N arbitrary sample nodes, choose a real trigonometric polynomial P of period X, degree \(r=\lceil N/2\rceil\), vanishing at the nodes, and normalized to mean square one over a period. Write \(\psi(x)=\sin(\pi(x-c)/X)/(\pi(x-c)/X)\), where c is the block midpoint. The nonnegative function \(P^2\psi^2\) has block integral at least \(4X/\pi^2\). Its Fourier support fits in \([-\Lambda,\Lambda]\) with \(\Lambda=(4r+2)\pi/X\). The Fourier coefficients of \(P^2\) have absolute value at most one by Cauchy–Schwarz, and the triangular translates of \(\widehat{\psi^2}\) overlap at most three at a time with maximum height X. Multiply by \(E_a(\Lambda)/(3X)\) to fit below the envelope. If \(N\le(1/(2\pi a)-\epsilon)X\log X\), the resulting nonnegative test has zero samples but block integral \(\exp[-o(X)]\) or larger. Therefore such a bank cannot uniformly guarantee exponentially small block-integration error from the envelope alone. This aligns with the positive quadrature constant above and contrasts with the larger density needed for pointwise reconstruction.


## 4. Lower bounds even at exactly unit spectral modulus

The envelope lower bounds for both block integration and pointwise recovery still hold if one requires
\[
 \widehat f(t)=E_a(t)e^{i\phi(t)},\qquad \phi\text{ real, odd and smooth}.
\]
One can even take the phase compactly supported. Thus knowing the spectral *magnitude exactly* cannot improve either local constant on its own. This is still not a lower bound for the specific arithmetic phases, which have much more structure than these smooth multipliers.

**Two-phase reduction.** Suppose \(g\) is real and odd, its Fourier transform is smooth and supported in \([-\Lambda,\Lambda]\), and \(|\widehat g|\le E_a\). Then \(\widehat g=i E_a H\) for smooth odd real \(|H|\le1\). The two phases \(\phi_\pm=\pm\arcsin(H/2)\) are real, odd, smooth, and compactly supported. Their corresponding functions have difference g because \(e^{i\phi_+}-e^{i\phi_-}=iH\). When g is zero at the sample nodes these two phases give identical data. A large pointwise or block-integral difference forces large error on one of them, although the supplied spectral magnitudes agree everywhere.

**To build g.** In this part choose the odd real sine polynomials \(P(x)=\sum_{j=1}^r c_j\sin(j\pi x/X)\) with \(r=N+1\). Their dimension exceeds N, so make P vanish at all sampling nodes. Normalize so \(X^{-1}\int_X^{2X}P(x)^2dx=1\), hence \(\sum_j c_j^2=2\). Let \(\psi_X(x)=\int_{-1/4}^{1/4}\varrho(u)\cos(ux/X)\,du\), for a fixed even nonnegative smooth bump of integral one. Its Fourier transform is smooth with support \(|t|\le1/(4X)\) and supremum \(O(X)\); on the block \(\psi_X\ge\cos(1/2)>0\).

- For the pointwise lower bound take \(g_0=P\psi_X\). It is real odd, it has a block maximum in absolute value at least \(\cos(1/2)\), and its bandwidth is \(\pi r/X+O(1/X)\). The separated Fourier translates and coefficient bound give \(\|\widehat g_0\|_\infty=O(X)\). Rescale by \(E_a(\Lambda)/(C X)\) for a sufficiently large fixed C. If \(N\le(1/(\pi a)-\epsilon)X\log X\), the resulting g still has block maximum of order at least \(\exp[-o(X)]\).
- For the integral lower bound take \(g_0=-\sin(\pi x/X)P(x)^2\psi_X(x)\). It is odd and is nonnegative on the chosen block. Since \(\|P\|_\infty^2\le2r\), deleting endpoint intervals of lengths \(X/(16r)\) costs at most \(X/4\) of its squared mass. On the rest \(-\sin(\pi x/X)\gg1/r\), so \(\int_X^{2X}g_0\gg X/r\). Its bandwidth is \((2r+1)\pi/X+O(1/X)\), and \(\|\widehat g_0\|_\infty=O(X)\) by the coefficient bound for \(P^2\) and the separated Fourier translates. Apply the same rescaling. At \(N\le(1/(2\pi a)-\epsilon)X\log X\), the integral difference remains at least \(\exp[-o(X)]\). The polynomial loss in r is negligible.

Hence the calibrated factor-of-two obstruction is already present with smooth unimodular phases and exact real-valued sampling, without treating magnitude variation as hidden information.


The replay compares the window transform against its trapezoidal read for 45 Gaussian-width and complex-tone combinations.

```js
function Phi(x){
 if(x>9)return 1;if(x< -9)return 0;
 const N=256,h=Math.abs(x)/N;let z=1+Math.exp(-x*x/2);
 for(let j=1;j<N;j++)z+=(j%2?4:2)*Math.exp(-((j*h)**2)/2);
 return .5+Math.sign(x)*h*z/(3*Math.sqrt(2*Math.PI));
}
let checked=0,worst=0;
for(const [L,R,sig,tau] of [[2,5,.35,.51],[3,7,.42,.6],[6,11,.7,.93]])
for(const alpha of [-.12, .05, .18])for(const w of [0,.27,1.5,3,4]){
 let h=2*Math.PI/(Math.abs(w)+36),re=0,im=0;
 for(let j=Math.ceil((L-9*tau)/h);j*h<=R+9*tau;j++){
  const t=j*h,p=h*Math.exp(alpha*t)*(Phi((t-L)/sig)-Phi((t-R)/tau));
  re+=p*Math.cos(w*t);im+=p*Math.sin(w*t);
 }
 function z(a,v){const e=Math.exp(alpha*a+v*v*(alpha*alpha-w*w)/2),ph=w*a+v*v*alpha*w;return [e*Math.cos(ph),e*Math.sin(ph)];}
 const [ar,ai]=z(L,sig),[br,bi]=z(R,tau),n=alpha*alpha+w*w;
 const exact=[((br-ar)*alpha+(bi-ai)*w)/n,((bi-ai)*alpha-(br-ar)*w)/n];
 worst=Math.max(worst,Math.hypot(re-exact[0],im-exact[1]));checked++;
}
if(worst>1e-7)throw Error(worst);
console.log({checked,worst});
```
