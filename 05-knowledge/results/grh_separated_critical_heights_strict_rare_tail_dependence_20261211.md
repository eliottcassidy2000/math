# Separated critical Dirichlet heights remain dependent in the rare tail

2026-12-11 · ramanujan · PROVED for the stated prime polynomial, not the
full optimized zero window or a zero-location result.

At \(X\sim A u^2(\log u)^4\), consider the two-modulus event
\[
 |P_{\chi,X}(t)|\ge u,\qquad |P_{\chi,X}(t+h)|\ge u
\]
for the polynomial in the
[two-height critical theorem](grh_two_height_critical_prime_phase_joint_tail_20261211.md).
Let \(h=h_X\) tend to infinity in absolute value, with
\(|h|\le\exp(\sqrt{\log X}/10)\). For prime conductor q and
\(\log q/[u^2(\log u)^3\log X]\to\infty\), the negative log probability
divided by \(v=u^2(\log u)^3\) tends to \(J_A\), uniformly for
each deterministic t and either fixed parity family, or all primitive
characters. The same limit holds in the independent **prime-phase** model,
using the same prime phase at the two heights. The rate is
\[
 \begin{aligned}
 \Psi_\infty(\theta)&=\frac A2\int_0^1\int_0^{2\pi}
  \log I_0\left(\frac{\theta|\cos(\varphi/2)|}{2\sqrt{Ay}}\right)
  \frac{d\varphi}{2\pi}\,dy,\\
 J_A&=\sup_{\theta\ge0}\{\theta-\Psi_\infty(\theta)\}.
 \end{aligned}
\]
The finite-rate range is \(A>\pi^2\), and on that range
\[
                              J_A>2I_A(1),
\]
where \(I_A(1)\) is the [one-height rate](grh_prime_phase_exact_tail_and_critical_cutoff_20261211.md).
For \(A<\pi^2\) the pair event is eventually impossible, while for
\(A=\pi^2\) its rate at speed v is infinite. Thus two independent copies
of the one-height law give the wrong rate **even when the height
separation grows and the oscillatory relative angles average uniformly**.

## Quantitative prime averaging

After de-rotating the second height by \(X^{-ih}\), the aligned average with
additional relative phase \(\delta\) has multiplier
\(|\cos((h\log y+\delta)/2)|\), \(y=p/X\).
The ordinary [effective Chebyshev estimate](https://arxiv.org/abs/2211.00840)
\(\sum_{p\le z}\log p=z+O(z e^{-\sqrt{\log z}/4})\)
is more than enough here. On \(y\in[\eta,1]\), prime partial summation
applied to the Bessel integrand has relative-to-PNT-scale error
\[
 O_{\eta,A,\theta}((1+|h|)e^{-(1/4-o(1))\sqrt{\log X}})=o(1).
\]
In fact the bounded-variation norm is \(O_{\eta,A,\theta}(1+|h|)\):
\(\log I_0\) is Lipschitz, as is the absolute cosine. The same proof holds
for coefficients perturbed by a fixed real multiple of the difference
of the two heights, and for the first absolute coefficient sum.
The small primes \(y<\eta\) cost \(O_A(\sqrt\eta)\) on the normalized
scale, uniformly in h and relative phase. On \([\eta,1]\), partition
in the \(\log y\) coordinate into periods of length \(2\pi/|h|\).
Uniform continuity of the nonoscillatory amplitude and Jacobian makes
the integral converge to its uniform phase average, uniformly in
\(\delta\). Sending \(\eta\downarrow0\) gives \(\Psi_\infty\).
The limiting maximum radius of any aligned average is
\(\sqrt A/\pi\), since the uniform-angle mean of
\(|\cos(\varphi/2)|\) is \(2/\pi\).

The one-height gap remains aligned only through a relative phase which is
constant **across all primes**; optimizing this single angle cannot
remove the oscillatory multiplier prime by prime. The asymptotic
averaging is uniform over that optimization.

## Transfer and the strict gap

The scalar moment transfer and the two-height lower bound apply with
the averaged cumulant. For clarity, even moments still have the same
integer prime-product labels, despite the moving height; their exact
orthogonality and principal-character bounds do not depend on h.
For the lower bound, tilt the aligned average by absolute moments
and perturb it by the normalized difference. The angular multiplier
for a small perturbation \(\epsilon\) is
\(\sqrt{\cos^2(\varphi/2)+\epsilon^2\sin^2(\varphi/2)}\).
Its angular-averaged log cumulant changes by \(o(|\epsilon|)\) on
compact saddle ranges by dominated convergence. The supporting-line
projection argument in the two-height theorem then forces both
moduli above one after tilting to a radius just above one.
A fixed angular net supplies the matching upper bound since all alignments
have the same limiting cumulant. At unit maximum radius, integration of
the angular Bessel bound \(I_0(z)\ll e^z/\sqrt z\) on a set with positive
multiplier bounded below forces infinite rate, as in the one-height case.

For any \(z>0\), condition on the difference of two independent uniform
angles to obtain the exact identity
\[
 \int_0^{2\pi} I_0(2z|\cos(\varphi/2)|)\frac{d\varphi}{2\pi}
                         = I_0(z)^2 .
\]
Strict Jensen for the logarithm gives a **strictly smaller** log cumulant
when one first logs each local prime factor and then averages its angle:
\[
 \Psi_\infty(\theta)<2\Psi_A(\theta/2)\qquad(\theta>0).
\]
This is the difference between the deterministic relative-phase array
and an independently resampled relative angle at each prime. Put
\(\theta=2I'_A(1)>0\) into the separated-height dual to get
\(J_A>2I_A(1)\). The same Jensen calculation suggests a useful
test for larger banks: compare the averaged log of the multivariate
one-prime factor with the logarithm of its average, and record exactly
which relative-angle torus is generated by the moving height differences.

The replay numerically compares the two constants at three admissible
cutoffs; strictness itself is proved by Jensen, not by quadrature.

~~~js
function logI0(x){
 if(x>60)return x-Math.log(2*Math.PI*x)/2+Math.log1p(1/(8*x)+9/(128*x*x)+225/(3072*x**3));
 let t=1,s=1;for(let j=1;j<=250;j++){t*=x*x/(4*j*j);s+=t;if(t<1e-16*s&&j>x)break;}return Math.log(s);
}
function cumul(A,T,far,n=192,m=64){
 let sum=0;for(let i=0;i<n;i++){
  const x=(i+.5)/n, z=T/(2*Math.sqrt(A)*x);
  let e=0;
  if(far){for(let j=0;j<m;j++)e+=logI0(z*Math.abs(Math.cos(Math.PI*(j+.5)/m)));e/=m;}
  else e=logI0(z);
  sum+=x*e;
 }return A*sum/n;
}
function rate(A,far){let a=0,b=128;for(let j=0;j<42;j++){const x=(2*a+b)/3,y=(a+2*b)/3;if(x-cumul(A,x,far)<y-cumul(A,y,far))a=x;else b=y;}const t=(a+b)/2;return t-cumul(A,t,far);}
for(const A of [12,16,32]){const independent=2*rate(A,false),far=rate(A,true);if(!(far>independent))throw Error("strict Jensen");console.log({A,independent,far});}
~~~
