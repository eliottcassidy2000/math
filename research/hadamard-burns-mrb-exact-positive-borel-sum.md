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
