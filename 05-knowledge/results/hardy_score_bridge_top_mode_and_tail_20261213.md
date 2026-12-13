# The leading tournament score-bridge mode is the second sine

[Littlewood's empirical score limit](https://github.com/eliottcassidy2000/math/blob/ece79946405a314c94cb45f874da8c2a8800f235/research/littlewood_random_tournament_score_empirical_bridge_20261213.md) has covariance \(K=K_0-h\otimes h\) on \(L^2(0,1)\), where \(K_0\) is the ordinary Brownian bridge covariance and \(h(u)=\phi(\Phi^{-1}(u))\). The largest eigenvalue of \(K\) is exactly \(1/(4\pi^2)\), simple, with eigenfunction \(\sqrt{2}\sin(2\pi u)\). In particular the removed score mode suppresses the entire reflection-symmetric sector below the first antisymmetric mode. It does not simply delete the first sine, since that sine is not proportional to \(h\).

## Rank-one calculation

Write \(e_j(u)=\sqrt2\sin(j\pi u)\), \(\lambda_j=1/(j^2\pi^2)\). These are eigenpairs of \(K_0\): the bridge covariance is the Green kernel for minus the second derivative with zero boundary values. Because \(h(1-u)=h(u)\), every even-index sine is unchanged. On the odd-index sector, write \(a=\langle h,e_1\rangle\), \(b=h-ae_1\), and \(D=(\lambda_2 I-K_0)|_{e_1^\perp}\) within that sector. Then \(D\ge(\lambda_2-\lambda_3)I>0\). The quadratic form of \(\lambda_2 I-K\) on \(xe_1+y\) is
\[
 -(\lambda_1-\lambda_2)x^2+\langle Dy,y\rangle
                      +(ax+\langle b,y\rangle)^2.
\]
Minimizing the last two terms over \(y\) gives \(a^2x^2/(1+\langle b,D^{-1}b\rangle)\), by completing the square or weighted Cauchy–Schwarz. Thus strict positivity follows from
\[
 \frac{a^2}{\lambda_1-\lambda_2}>
             1+\frac{\|h\|^2-a^2}{\lambda_2-\lambda_3}.
\]
Indeed \(\|h\|^2=1/(2\pi\sqrt3)<0.092\), \(\lambda_1-\lambda_2<0.0761\), \(\lambda_2-\lambda_3>0.014\), and \(a>0.300\) by the certificate below. The left side is then greater than \(0.09/0.0761\), the right side less than \(1+0.002/0.014\). Compactness ensures no positive symmetric-sector eigenvalue can equal or exceed \(\lambda_2\). This leaves \(e_2\) alone at the top.

If \(G\) is the limiting score bridge, write \(V=\|G\|_2^2=\sum_j\mu_j Z_j^2\) for its covariance eigenvalues and independent standard normals. Its exact logarithmic upper-tail rate is
\[
       \lim_{v\to\infty}v^{-1}\log\Pr(V>v)=-2\pi^2.
\]
For the lower bound keep just the leading normal square; for the upper bound use its finite Laplace transform for all positive parameters below \(1/(2\mu_1)\), which follows from trace summability. This is a tail of the limiting random variable, not a finite-tournament moderate-deviation estimate.

## Integer certificate for the sine overlap

By symmetry and \(u=\Phi(x)\),
\[
 a=\frac{\sqrt2}{\pi}\int_0^\infty e^{-x^2}
 \cos\left(\sqrt{\pi/2}\int_0^x e^{-t^2/2}\,dt\right)dx .
\]
The integrand without its constant is nonnegative and decreasing on \(x\ge0\). Discard the tail beyond 4 and use a right Riemann sum at mesh \(1/1024\). At each mesh point, upper-bound the inner integral by the left Riemann sum, using an upper exponential approximation. The cosine is decreasing on the input range (the padded upper argument stays below 2), so a lower polynomial bound at that upper argument suffices. A negative lower polynomial may be replaced by 0 because the unpadded cosine is nonnegative. The code uses alternating Taylor truncations with directed integer rounding, \(45015/10^5<\sqrt2/\pi\), and \(125332/10^5>\sqrt{\pi/2}\). The latter two inequalities follow, for example, from \(3.1415926<\pi<3.1415927\) and squaring. It certifies the strict bound \(a>3/10\) without relying on floating-point quadrature.

```js
const Q=10n**18n, M=1024n;
const ceil=(a,b)=>(a+b-1n)/b;
let I=0n,sum=0n;
function bank(j){
  let lo=Q,hi=Q,L=Q,U=Q;
  for(let k=1n;k<=60n;k++){
    const den=2n*M*M*k, u=j*j;
    lo=lo*u/den; hi=ceil(hi*u,den);
    if(k%2n){L-=hi;U-=lo;}else{if(k<60n)L+=lo;U+=hi;}
  }
  return [L,U];
}
function cosLower(y){
  let lo=Q,hi=Q,V=Q;
  for(let k=1n;k<=5n;k++){
    const den=Q*Q*(2n*k)*(2n*k-1n);
    lo=lo*y*y/den;hi=ceil(hi*y*y,den);
    V+=k%2n?-hi:lo;
  }
  return V>0n?V:0n;
}
let U=Q;
for(let j=1n;j<=4n*M;j++){
  I+=U;
  const [L,Unew]=bank(j);U=Unew;
  const y=ceil(125332n*I,100000n*M);
  sum+=L*L/Q*cosLower(y)/Q;
}
const lb=sum*45015n/(M*100000n);
if(lb<=3n*Q/10n)throw Error("lower bound");

```
