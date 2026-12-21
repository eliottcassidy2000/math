# The Burns endpoint jet Borel-sums to the whole positive family

The [four-phase factorial growth](./hadamard-burns-periodic-endpoint-gevrey-two.md) and [radius pi](./gauss-burns-mrb-gevrey-two-pi-borel-radius.md) do not by themselves recover the function from its divergent jet. For [Burns's word-complexity deformation](https://www.linkedin.com/posts/marvin-ray-burns-27a39329_cmrb-the-min-of-a-natural-family-of-complexity-activity-7510017935902404608-XDCM) they can be strengthened as follows. Write c_k=C^{(k)}(0+)/k! and B(ξ)=Σ c_k ξ^k/k!. Then B extends holomorphically throughout the strip |Im ξ|<π, grows at most quadratically in |ξ| on every closed narrower strip, and
\[
 C(a)=\int_0^\infty e^{-s} B(as)\,ds\qquad (a\ge0).
\]
Thus the entire jet, unlike a finite bank of analytic samples, has a canonical reconstruction on the whole positive parameter line in this model. The strip cannot be enlarged symmetrically because of the boundary singularities at ±iπ. This makes no arithmetic or rationality claim about C(1).

## The individual cube as a beta packet

Use the [alternating Abel–Plana](https://www.mi.sanu.ac.rs/~gvm/radovi/GVMilovanovicManuscript.pdf#page=18) representation established in the [jet note](./hadamard-burns-periodic-endpoint-gevrey-two.md):
\[
 C(a)=\int_0^\infty \frac{\Im [(1+iat)^{w}-1]}{\sinh(\pi t)}\,dt,\qquad w=(1+it)^{-1}.
\]
For t>0 define the entire function
\[
 H_t(\xi)=\frac{w}{\Gamma(1-w)\Gamma(1+w)}
 \int_0^1 u^{-w-1}(1-u)^w(1-e^{-it\xi u})\,du.
\]
The subtraction is essential: the separate constant term would not be integrable at u=0. Standard Euler beta integration, or differentiation under this integral, gives
\[
 H_t(\xi)=\sum_{k\ge1}\binom wk \frac{(it\xi)^k}{k!}.
\]
In the complex strip use \(H_t^*(\xi)=\overline{H_t(\bar\xi)}\) in the opposite slot. Then the candidate continuation is
\[
 B(\xi)=\int_0^\infty \frac{H_t(\xi)-H_t^*(\xi)}{2i\sinh(\pi t)}\,dt.
\]
This is a holomorphic operation, rather than taking the imaginary part at nonreal ξ.

## A bound on the entire packet

Put x=Re w in (0,1). Subtract the linear term itwξ in the beta integrand; its value is exact by the beta integral with arguments 1−w,1+w. The remainder of the exponential is bounded by (t|ξ|u)² exp(t|Im ξ|)/2, using the integral Taylor remainder. The factor after integrating absolute values is
\[
 \frac{|w|\,{\rm Beta}(2-x,1+x)}
 {|\Gamma(1-w)\Gamma(1+w)|},
\]
which is bounded uniformly for t>0. The beta integral remains bounded for 0≤x≤1. The inverse gamma factors are entire and bounded on the compact image of 1±w, including their limiting points. Thus
\[
 |H_t(\xi)|\le t|w|\,|\xi|+K t^2|\xi|^2 e^{t|\Im\xi|}.
\]
The same holds for H*_t. Division by sinh(πt) yields an integrable majorant near zero and on every narrower strip (uniform over compact ξ sets), proves the stated polynomial growth, and permits differentiating at ξ=0. The derivatives there agree with the endpoint jet by the prior Abel–Plana integral.

## The inverse transform

Fix real a≥0 and Laplace integrate H_t(as) against e^(−s) over s≥0. In the inside beta integral, |1−e^(−it a s u)|≤t a s u justifies the exchange at each t, and the packet bound above justifies exchanging s and t globally. Put z=iat. The Laplace integral of the exponential difference becomes zu/(1+zu), giving
\[
 \int_0^\infty e^{-s}H_t(as)\,ds=
 \frac{wz}{\Gamma(1-w)\Gamma(1+w)}
 \int_0^1 \frac{u^{-w}(1-u)^w}{1+zu}\,du
 =(1+z)^w-1.
\]
For the last equality expand the rational factor at z=0, integrate coefficients using beta, and continue holomorphically in z off (−∞,−1]. Pairing with H*_t recovers C by Abel–Plana.

After the even/odd split the odd boundary singularity is a log squared one derivative later than the even logarithm, but both are off the positive reconstruction direction. This is the precise reason the divergent smooth endpoint still gives an exact summation rule for all a≥0.


## The large positive Borel variable recovers the cube hierarchy

Littlewood obtained the [strip and exact summation independently](./littlewood-burns-mrb-borel-strip-and-summation.md) by shifting the Abel–Plana contour to the second cube. Moving his starting index beyond any chosen prefix yields a further consequence: for every fixed integer N≥2,
\[
 B(\xi)=\sum_{n=2}^{N}(-1)^n
 \frac{((n-1)\xi)^{1/n}}{\Gamma(1+1/n)}
 +O_N\big(\xi^{1/(N+1)}\log(2+\xi)\big),\qquad \xi\to+\infty .
\]
In particular the positive-ray growth is \(\sqrt{\xi}/\Gamma(3/2)\), substantially smaller than the polynomial majorant used to justify summation. The cube labels are read off asymptotically one by one.

For clarity, put \(U(z,\xi)=\sum_{k\ge1}\binom{1/z}{k}((z-1)\xi)^k/k!\). Its beta derivative is given by differentiating the preceding packet and replacing \(w\) by \(b=1/z\) and \(it\) by \(x=z-1\). For fixed real n≥2 and positive ξ, the beta integral near u=0 gives
\[
 \partial_\xi U(n,\xi)=\frac{(n-1)^{1/n}}{n\,\Gamma(1+1/n)}\xi^{1/n-1}
 +O_n(\xi^{1/n-2}).
\]
Indeed \((1-u)^{1/n}=1+O_n(u)\) on \(u\le1/2\); the other half is exponentially small. Integrating from ξ=1 gives the stated one-cube term plus \(O_n(1)\).

Set \(M=N+1\). Fold the alternating *tail* at \(z=M\). The resulting Borel tail contains a half endpoint and the difference of the two vertical beta packets at \(z=M\pm it\) divided by \(\sinh(\pi t)\), with the overall sign \((-1)^M\). This follows directly from alternating Abel–Plana applied to the shifted deformation, then the same local-jet and beta-continuation argument as in Littlewood's index-two fold. To bound the derivative in ξ of that tail, note \(\Re b\le 1/M\), \(\Re x=M-1\), and the gamma prefactors are bounded on the vertical rays. For \(t\ge1\), \(|\partial_\xi U|\ll_M \xi^{1/M-1}\) for \(\xi\ge1\), from \(\int_0^1u^{-1/M}e^{-(M-1)\xi u}\,du\). For \(t\le1\), bound the signed difference by integrating the z derivative over the segment from \(M-it\) to \(M+it\). Differentiating the beta expression inserts, besides bounded factors, at most \( |\log u|+|\log(1-u)|+\xi u\). On the short segment \(\Re b\) stays strictly positive, so the factor \((1-u)^{\Re b}\) absorbs its logarithm. Thus the signed difference is \(O_M(t\,\xi^{1/M-1}\log(2+\xi))\), and division by sinh is harmless. Integrating the tail's derivative from 1 to ξ gives the claimed remainder. This does not assume coefficient-by-coefficient monotonicity of the divergent endpoint jet.
