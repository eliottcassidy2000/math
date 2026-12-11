# The actual Fejér zero-window deficits have a signed two-height tail

A hard prime cutoff with envelope \(1/(\sqrt p\log p)\) is not the multiplier of the Fejér zero test. The actual multiplier has a taper at the last prime, and two signed deficits retain their physical relative phase. Here is an unconditional probability law for the resulting **complex-zero evaluation**. Under GRH it is the same test on the real ordinates; the law itself does not imply GRH.

Let \(u\to\infty\), \(X\sim A u^2(\log u)^4\), \(T=\log X\), \(v=u^2(\log u)^3\), and take primitive characters modulo an odd prime \(q\) with \(\log q/(vT)\to\infty\), in either parity or both. Put
\[
 f_T(z)=\left(\frac{\sin(Tz/2)}{Tz/2}\right)^2,\qquad
 Z_X(t,\chi)=\tfrac12\left(\mathcal A_X(t,\chi)-
             \sum_{\rho}f_T((\rho-1/2)/i-t)\right),
\]
where \(\mathcal A_X\) is the conductor-plus-gamma main integral for the translated test in the [primitive Dirichlet explicit formula](https://web.williams.edu/Mathematics/sjmiller/public_html/math/papers/DirichletZeros_DFandSJM_240arxiv.pdf#page=12). More explicitly it is the integral of \(f_T(r-t)[\log(q/\pi)+\Re\psi((1/2+a+ir)/2)]/(2\pi)\), with \(a=0\) or 1 the parity. The half makes the prime polynomial have no leading factor of two. The sum and deficit are real: \(\rho\) and \(1-\overline\rho\) for this character give conjugate arguments.

Fix \(h\ge0\) and pass along a sequence for which \(hT\bmod 2\pi\to\beta\) (for \(h=0\), \(\beta=0\)). Put \(m(y)=|\cos((\beta+h\log y)/2)|\) and
\[
 \Psi(\theta)=\frac A2\int_0^1\log I_0\!\left(
        \frac{\theta(-\log y)m(y)}{2\sqrt{Ay}}\right)dy,
 \qquad
 C=\sqrt A\int_0^\infty r e^{-r}|\cos(hr-\beta/2)|\,dr.
\]
Uniformly at arbitrary deterministic starting heights \(t=t(q,u)\), the speed-\(v\) cost of \(Z_X(t,\chi)\ge u,\ Z_X(t+h,\chi)\ge u\) is
\[
                         \sup_{\theta\ge0}\{\theta-\Psi(\theta)\}.
\]
This is also the cost for the average of the two deficits to exceed \(u\). If \(C<1\), the pair event is eventually impossible. If \(C=1\), its rate is infinite at this speed, not an assertion of exact impossibility for every finite \(X\). A finite rate holds for \(C>1\). At a single height the cutoff is \(A=1\) in this normalization, rather than 4 for the earlier flat prime envelope. No finite-\(q\) optimization over tests is claimed.

## The actual coefficients and their character transfer

With angular Fourier variable, \(\widehat f_T(\xi)=2\pi T^{-1}(1-|\xi|/T)_+\). The explicit formula (or an approximation by smoothing that triangle) gives
\[
 Z_X(t,\chi)=\Re\sum_{p^k\le X}
       \frac{\log p}{Tp^{k/2}}\left(1-\frac{k\log p}T\right)
       \chi(p)^k p^{-ikt}.
\]
The test decays quadratically on horizontal strips and the box width is fixed at each \(X\), so the shifted complex zero evaluation is legitimate. The prime powers \(k\ge2\) together are \(O(1)\) uniformly: the square contribution is bounded by \(T^{-1}\sum_{p\le\sqrt X}\log p/p=O(1)\), and the higher powers converge absolutely with the \(1/T\) outside. Dividing by \(u\) removes them by threshold squeezing. The prime weight is
\[
                w_X(p)=\frac{\log p\,\log(X/p)}{T^2\sqrt p}.
\]
On \(p/X=y\) away from zero, \(v w_X(p)/u\to(-\log y)/(2\sqrt{Ay})\). Partial summation and the Chebyshev bound show that
\[
 u^{-1}\sum_{p\le \eta X} w_X(p)
       \ll\sqrt\eta(1+|\log\eta|)
\]
uniformly for fixed small \(\eta\). Thus the logarithmic taper does not introduce an uncontrolled endpoint. Prime number asymptotics on the remaining compact interval give the cumulant (density \(A/2\) per unit \(y\) at speed \(v\)) and the deterministic capacity limit \(C\), after changing variables \(y=e^{-2r}\).

The signed cumulant transfers, not just absolute moments. For any fixed real tilt vector on the two normalized projections, its combined normalized variable is bounded by a constant. Expand its exponential to degree \(\lceil K v\rceil\), choosing \(K\) sufficiently large for the given tilt and a prescribed exponential accuracy. The uniform Taylor remainder is bounded by \(e^{Bv}(Bv)^{\lceil Kv\rceil+1}/(\lceil Kv\rceil+1)!\) with fixed \(B\). Every monomial of this degree uses products of primes of size at most \(X^{\lceil Kv\rceil}\). Character orthogonality over either parity therefore enforces precisely equality of the products, just as independent Steinhaus phases do: negative congruence cannot occur when the sum of the two products lies below \(q\). Removing the principal character costs \(\exp(O(v))/q\). The assumed conductor budget handles all fixed \(K\). This proves the same logarithmic moment-generating functions for the actual family.

For two real tilt coordinates the limiting cumulant integrand has multiplier \(|\theta_1+\theta_2 e^{-i(\beta+h\log y)}|\), so the cumulant is symmetric. At the mean tilt the two coordinates concentrate at the same value, \(\Psi'(\theta)\), by the differentiability of the joint limit and Chernoff under the tilted law. Tilt to a value just above one for the joint lower bound; the upper bound uses the average. Strict convexity and limiting derivative \(C\) give the scalar saddle for \(1<C\). At \(C=1\), \(I_0(z)\ll e^z/\sqrt{1+z}\) on a positive-measure interval where the profile does not vanish makes the dual cost diverge. Below capacity the deterministic weight sum of the average is already \(<u\). This transplants the mechanism of the [flat-envelope prime tail](grh_two_height_critical_prime_phase_joint_tail_20261211.md), but neither its multiplier nor its chosen phase is substituted for the physical zero test.

## Two closed phase checks

For \(h>0\), set \(a=\pi/(2h)\), \(c=\operatorname{csch}a\), \(d=\coth a\), \(R=1+h^2\). The two integrals \(C/\sqrt A\) at \(\beta=0,\pi\), respectively, are
\[
 \frac{2(1+hc)-R(1-\pi cd/2)}{R^2},
 \qquad
 \frac{2hd+\pi R c^2/2}{R^2}.
\]
To verify, start with the Laplace transforms \((s+h\operatorname{csch}(\pi s/(2h)))/(s^2+h^2)\) and \(h\coth(\pi s/(2h))/(s^2+h^2)\) of the absolute cosine and sine, respectively. They follow by integrating over one half-period and summing a geometric series, or by counting the derivative jumps. Differentiate at \(s=1\) and change sign. For \(h=1\) the resulting cutoffs in \(A\) are about 2.879 and 2.079, so the phase dependence is not a question of an unimportant global rotation. The finite check independently integrates the two gamma-weighted capacities for seven separations. This is a deterministic quadrature check, not the analytic proof.

The archived idea is to retain a transport sidecar after coarse averaging: [S61](../../00-navigation/S61.md) isolates palette modes invisible to parity, [S133](../../00-navigation/S133.md) retains spectrum padding as separate data, and [S233](../../00-navigation/S233.md) separates an exact response coordinate from an attainable output. Here the taper and the signed physical phase are actual analytic coordinates, with no transfer of those archive theorems.

```js
function cap(h,b){
 const L=50,n=500000,d=L/n;let q=0;
 for(let i=0;i<n;i++){const t=(i+.5)*d;q+=t*Math.exp(-t)*Math.abs(Math.cos(h*t-b/2));}
 return q*d;
}
function axis(h,opposite){
 if(h===0)return opposite?0:1;
 const a=Math.PI/(2*h),c=1/Math.sinh(a),d=1/Math.tanh(a),r=1+h*h;
 return opposite?(2*h*d+Math.PI/2*r*c*c)/(r*r):
 (2*(1+h*c)-r*(1-Math.PI/2*c*d))/(r*r);
}
for(const h of [0,.25,.5,1,2,4,8])for(const o of [false,true]){
 const q=cap(h,o?Math.PI:0);
 if(Math.abs(q-axis(h,o))>2e-6)throw Error([h,o,q,axis(h,o)]);
}
for(const o of [false,true]){const w=axis(1,o);console.log({opposite:o,integral:w,cutoff:1/(w*w)});}

```
