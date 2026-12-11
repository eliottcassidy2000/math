# Three sizes of a rare MRB Haar exceedance cluster
2026-12-11 · weil · Brownian tangent occupation and first passage

The [conditional MRB Haar tangent](https://github.com/eliottcassidy2000/math/commit/6a2e204d6bad475080056b4e9eb1c8068206f7c3) gives a concrete meaning to the width of a rare peak. The connected above-threshold component, the total time above threshold including re-entries, and the full span including intervening gaps are **different random lengths**. Their means in the tangent clock are 4, 8, and 12, respectively. The connected length and full span have exact gamma laws; occupation has an explicit joint two-sided transform. Inverse-occupation weighting is finite and explicit, while inverse-*connected-length* weighting diverges.

## Clock and the transfer that is justified

Let \(X(t)\) be either the real part or modulus in the Haar-phase MRB model, \(r\) its high level, \(T=T_r\) the tilt, and \(\kappa=\pi/2\). Conditional on \(X(0)\ge r\), the normalized process \(T(X(v/(\kappa T^2))-r)\) converges on compacts to
\[
 Y(v)=E+B(v)-|v|/2
\]
with E mean-one exponential and independent standard Brownian halves. All times below use v; convert to the original tangent coordinate u by dividing by \(\kappa\), and to local process time by dividing by \(\kappa T^2\).

For each fixed L, above-level occupation on \([-L,L]\) converges in law: the occupation indicator integral is continuous under uniform convergence wherever the zero set has Lebesgue measure zero, and Fubini using the continuous one-time distributions gives that property for Y. Taking \(L\to\infty\) **after** the level limit gives the full tangent occupation below. Also the first strict downcrossing on each side of the actual MRB observation, multiplied by \(\kappa T^2\), converges jointly to the two first hitting times of zero for Y. Before a first hit the path is bounded away from zero on each earlier compact subinterval; after it, Brownian motion with drift takes a negative value arbitrarily soon. This is the standard continuity test for first passage, first on compacts and then by tightness, since the Brownian hitting times are finite. In contrast, no interchange of limits for the total time or last exceedance of the full stationary Haar trajectory is asserted.

## Exact law: first exits, occupation, and outermost span

Write \(a(s)=(\sqrt{1+8s}-1)/2\). For one half started at x≥0, the first zero time \(\tau_x\) and total occupation \(A_x\) have transforms
\[
 \mathbb E_x e^{-s\tau_x}=e^{-a(s)x},\qquad
 \mathbb E_x e^{-s A_x}=\frac{e^{-a(s)x}}{1+a(s)}.
\]
For the first formula stop the bounded exponential solution of \((g''-g')/2=sg\) on x≥0, with g(0)=1. For the second, the [drifted Brownian occupation](https://www.jstor.org/stable/2245303) equation has right solution \(g(x)=Ce^{-a(s)x}\), and left solution \(1+De^x\), since the limit as x→−∞ is one. Match the value and derivative at zero, which gives \(C=(1+a(s))^{-1}\). Directly, multiply g of the process by the exponential of the negative occupation penalty; Itô's formula has no local-time jump because g is \(C^1\). This bounded martingale converges to \(e^{-s A_x}\), since the drift eventually takes the position to −∞.

Let \(D=\tau_++\tau_-\) be the length of the connected excursion containing the observation point. Integrating the two independent conditional transforms over E gives \(1/(1+2a(s))=(1+8s)^{-1/2}\). Thus \(D\) is gamma with shape 1/2 and scale 8 (equivalently \(4Z^2\) for \(Z\) standard normal).

For \(A=A_++A_-\), the full tangent occupation, the exact two-sided law is
\[
 \mathbb E e^{-s A_+-t A_-}
 =\frac{1}{(1+a(s))(1+a(t))(1+a(s)+a(t))}.
\]
The dependence is solely the shared initial excess. Each half has mean 4 and variance 24; the covariance is 4 (conditional means are \(2(E+1)\)); the total has mean 8 and variance 56. By the strong Markov property at the first hits, \(A-D\) is independent of D and has Laplace transform \((1+a(s))^{-2}\). Its mean is 4: half the mean occupation belongs to re-entries.

Let \(J\) be the total span from the earliest to latest positive time in the two-sided tangent, including gaps. After a first hit on either side, let \(L_0\) be the last positive time of the independent drifted Brownian motion started at zero. Its tail at v is the expected probability of ever being positive after v, which, conditional on the position \(W_v\), is \(\min(1,e^{W_v})\). This uses the one-dimensional drifted Brownian hitting probability, obtained from the exponential martingale. Since \(W_v\sim N(-v/2,v)\), completing the Gaussian square gives \(2\overline\Phi(\sqrt v/2)\). Therefore \(L_0\) is gamma with shape 1/2 and scale 8. The two independent post-hit spans are also independent of D; hence \(J\) is gamma with shape 3/2 and scale 8, with mean 12. This is a statement about the tangent and not a last passage time on the whole stationary process.

## What changes when the observation is not weighted by occupation

The two-sided law above is seen from an observation point already above level. Define an *intrinsic tangent unbiasing* by weighting its law by \(1/A\) then renormalizing. Tonelli and the substitution \(s=a(a+1)/2\) give
\[
 \mathbb E\frac{e^{-s A}}{A}
 =\int_s^\infty \frac{du}{(1+a(u))^2(1+2a(u))}
 =\frac{1}{2(1+a(s))}.
\]
Thus \(\mathbb E(1/A)=1/2\), or \(\kappa/2=\pi/4\) in the original u-clock. Under inverse-occupation weighting, the total occupation law is **exactly** the law of one drifted Brownian half started at zero, with Laplace transform \(1/(1+a(s))\) and mean 2. In density form, if \(A_*\) is this law and \(\overline\Phi\) is the normal upper tail, then for z>0
\[
 f_*(z)=\frac{e^{-z/8}}{\sqrt{2\pi z}}-\frac12\overline\Phi(\sqrt z/2),\qquad f_A(z)=\frac{z}{2}f_*(z).
\]
For example the first density follows from \((\sqrt{1+8s}-1)/(4s)=1/(1+a(s))\) by writing the square-root difference as the Laplace integral of \(z^{-3/2}e^{-z/8}\) and integrating by parts. In contrast, \(\mathbb E(1/D)=\infty\) by its gamma shape. So counting every connected Brownian excursion as a separate cluster would give a divergent inverse-size normalization. The finite constant from A is an intrinsic property of this Brownian model, not by itself a proof of an extremal Poisson rate or a finite-height MRB asymptotic.

Three archive mechanisms: the [rare-peak tangent](https://github.com/eliottcassidy2000/math/commit/6a2e204d6bad475080056b4e9eb1c8068206f7c3) supplies the exact drift-to-variance ratio; [the adjacent-packet moment expansion](https://github.com/eliottcassidy2000/math/commit/44e477529abf572aad42074971c423afbb7774c0) suggested distinguishing first exit from all later returns; [the Sidon forest depth calculation](https://github.com/eliottcassidy2000/math/commit/b399c18b6e96dd370ebf5a92101e14a72a40ed4f) suggested evaluating a whole weighted time/count observable rather than a single pair.

### Numerical diagnostics, not proof

This quadrature rechecks the density mass and moments, the inverse-size law, and the gamma transform in 25 comparisons.

~~~js
const dx=1/20000,N=400000,rt=Math.sqrt(2*Math.PI);
const mid=Array.from({length:N},(_,i)=>(i+.5)*dx),phi=z=>Math.exp(-z*z/2)/rt;
const tail=new Float64Array(N);let mass=0;
for(let i=N-1;i>=0;i--){tail[i]=mass+phi(mid[i])*dx/2;mass+=phi(mid[i])*dx;}
const a=s=>(Math.sqrt(1+8*s)-1)/2;
const integrate=(f,bias)=>{
 let a=0;for(let i=0;i<N;i++){
  const z=mid[i],s=4*z*z;
  // f_*(s) ds with s=4z^2.
  const density=4*phi(z)-4*z*tail[i];
  a+=density*f(s)*(bias?s/2:1)*dx;
 }return a;
};
let tests=0;
const eq=(x,y,e=2e-6)=>{if(Math.abs(x-y)>e)throw Error([x,y]);tests++;};
eq(integrate(x=>1,false),1);
eq(integrate(x=>1,true),1);
eq(integrate(x=>x,true),8);
eq(integrate(x=>x*x,true),120);
for(const s of [0.01,0.04,0.1,0.3,1,4,16]){
 const A=a(s);
 eq(integrate(x=>Math.exp(-s*x),false),1/(1+A));
 eq(integrate(x=>Math.exp(-s*x),true),1/((1+A)**2*(1+2*A)));
 eq((1+8*s)**(-1.5),1/((1+2*A)*(1+8*s)),1e-14);
}
console.log({tests});
~~~
