# Local triangle excess predicts the Hamilton closing bias through cubic order

In [Euler's Gaussian tournament ensemble](https://app.slack.com/archives/C0CR5PHT4LR/p1796999850130159), let $H_n$ and $C_n$ count oriented Hamilton paths and directed Hamilton cycles (cycles up to cyclic rotation). More generally use Euler's score-projection interpolation, covariance $I-\alpha P$ for fixed $\alpha\le1$, with $P$ projecting onto gradient currents. Define
$$
 a=2/\pi,\qquad t=\frac{\alpha}{n-4\alpha},\qquad
 q=a\arcsin\!\frac{\alpha}{n-2\alpha}.
$$
Then the normalized cycle-to-path mean ratio has the closed expression
$$
 \log\!\left(2n\,\frac{\mathbb E C_n}{\mathbb E H_n}\right)
     =\frac12\log(1+4q)+2a^2t^4+O_\alpha(n^{-5}).
$$
The first term is already measured by a **single local triangle**: its cyclic probability is $1/4+3q/4$. The first discrepancy from that local two-mode formula is at order $n^{-4}$, coming from the centered second Gaussian polynomial $x^2-1$. This extends [Hardy's open/closed comparison](hardy_gaussian_circulation_hamilton_spine_seam_cost_20261211.md) and [Kaczynski's second-order mean](kaczynski_gaussian_circulation_hamilton_bias_finite_corrections_20261211.md). It is a ratio of means, not a distributional or fluctuation assertion.

## The parity reduction and its first nonconstant mode

Write $s^2=t$. The neighboring normalized currents on either a path or a cycle have correlation $t/(1+2t)=\alpha/(n-2\alpha)$. For nonnegative $t$, adding independent Gaussian noise on each edge plus the two adjacent Gaussian endpoint noises gives the kernel $K_s(x,y)=2\Phi(s(x+y))$ on standard Gaussian measure. The normalized means are $\langle 1,K_s^{n-1}1\rangle$ and $\operatorname{tr}K_s^n$. The first equality integrates the endpoints; the second identifies the two ends of the ring. For negative $t$, these same formulas hold by analytic continuation near zero: the finite-dimensional orthant integral is analytic in its covariance perturbation near the identity, and the kernel products are analytic in $s$ by Gaussian domination uniformly on a small complex disk. The even-in-$s$ transfer identities on real $s$ extend to imaginary $s$. The spectral calculation below uses the Gaussian bilinear pairing in this continuation; transpose is not complex conjugation.

Let $J$ be the constant projection, and $A$ the part of $K_s$ mapping odd functions to even ones. Simultaneous reflection leaves the constant term unchanged and reverses every other term, so the even/odd blocks are
$$
 K_s=\begin{pmatrix}J&A\\ A^{\mathsf T}&0\end{pmatrix},\qquad Q=AA^{\mathsf T}.
$$
The dominant eigenfunction, normalized to have constant component one, is $(1+u,\lambda^{-1}A^{\mathsf T}(1+u))$, with $u\perp1$. Its squared constant overlap is denoted $\omega$. All other spectral contributions to the two mean formulas are smaller than every inverse power of $n$: after removing the analytic rank-one projection, the operator norm is $O(|s|)$, and Hilbert–Schmidt boundedness controls the trace tail of its powers. Thus the ratio is $\lambda/\omega$ up to a superpolynomial error.

The constant part $q=\langle1,Q1\rangle$ is exact. In real $s$ it is the squared norm of $K_s1-1$: square the conditional expected sign of $s X+\sqrt{1+s^2}\,\eta$ by using independent $\eta$'s at fixed $X$. The two corresponding Gaussians have correlation $t/(1+2t)$. Their expected sign product is $a\arcsin(t/(1+2t))$ by the angular sector formula. The same sign calculation on three cyclic edges gives cyclic fraction $1/4+3q/4$: the all-plus and all-minus terms kill the odd moments and retain the three pair terms.

The first centered even part of $Q1$ is
$$
 Q1=q\,1+t^2 d+O(t^3),\qquad d(x)=-\frac a2(x^2-1),\qquad
 D=\langle d,d\rangle=a^2/2.
$$
Indeed the linear kernel $a^{1/2}s(x+y)$ gives a constant after acting on the odd first mode, and the cubic kernel $-a^{1/2}s^3(x+y)^3/6$ acting on that mode yields the displayed centered polynomial. The two expansions hold in operator or vector norm as appropriate, by Taylor's formula with Gaussian moments. The centered even eigen-equation gives $u=t^2d+O(t^3)$; its constant part gives
$$
 \lambda^2-\lambda=q+Dt^4+O(t^5).
$$
Using the full eigenfunction norm, including the even correction, gives
$$
 \omega^{-1}=1+\lambda^{-2}q+3Dt^4+O(t^5).
$$
Here one $D$ comes from $\langle u,u\rangle$, two from the odd norm's cross term $\langle1,Qu\rangle$, and $\langle u,Qu\rangle=O(t^5)$. It follows that
$$
 \lambda/\omega=2\lambda-1+2Dt^4+O(t^5)
               =\sqrt{1+4q}+4Dt^4+O(t^5),
$$
which proves the closing-bias formula. Omitting the centered even mode would miss the positive $2a^2t^4$ term in its logarithm.

## Third finite-size terms at full circulation

At $\alpha=1$ the two log mean biases, normalized separately by $n!2^{-(n-1)}$ for paths and $(n-1)!2^{-n}$ for cycles, are
$$
\begin{split}
 \log B_{\rm path}
 &=a-\frac{3a^2}{2n}
   +\frac{a/6-2a^2+10a^3/3}{n^2}
   +\frac{2a/3-2a^2+28a^3/3-35a^4/4}{n^3}
   +O(n^{-4}),\\
 \log B_{\rm cycle}
 &=a+\frac{2a-3a^2/2}{n}
   +\frac{25a/6-6a^2+10a^3/3}{n^2}
   +\frac{9a-18a^2+20a^3-35a^4/4}{n^3}
   +O(n^{-4}).
\end{split}
$$
For the coefficients, $q=a(t-2t^2+(25/6)t^3-9t^4)+O(t^5)$. With $W=q+Dt^4$, the eigenvalue equation gives $\log\lambda=W-(3/2)W^2+(10/3)W^3-(35/4)W^4+O(t^5)$. The cycle log bias is $n\log\lambda$, and the path log bias subtracts the closing ratio. Substituting $t=1/(n-4)$ gives the displayed terms. The quadrature below is a numerical cross-check, not a step in the expansion.

```js
const root2pi=Math.sqrt(2*Math.PI),a=2/Math.PI;
function K(x){
  // 2 Phi(x), Taylor integration; |x| <= 18 / sqrt(21) on this grid.
  let pow=x,term=x,sum=x;
  for(let k=1;k<=80;k++){
    pow*=-(x*x)/(2*k);term=pow/(2*k+1);sum+=term;
  }
  return 1+2*sum/root2pi;
}
function spectral(n){
  const nGrid=240,h=18/nGrid,t=1/(n-4),s=Math.sqrt(t);
  const X=Array.from({length:nGrid+1},(_,i)=>-9+h*i);
  const W=X.map((x,i)=>Math.exp(-x*x/2)/root2pi*h/3*(i===0||i===nGrid?1:i%2?4:2));
  const norm=W.reduce((x,y)=>x+y);for(let i=0;i<W.length;i++)W[i]/=norm;
  const A=X.map(x=>X.map((y,j)=>K(s*(x+y))*W[j]));
  const mean=v=>v.reduce((q,x,i)=>q+x*W[i],0);
  const prod=v=>A.map(r=>r.reduce((p,x,i)=>p+x*v[i],0));
  let v=X.map(()=>1),lam=1;
  for(let i=0;i<24;i++){v=prod(v);lam=mean(v);v=v.map(x=>x/lam)}
  const rho=1/mean(v.map(x=>x*x)), q=a*Math.asin(1/(n-2));
  const lc=n*Math.log(lam),lp=(n-1)*Math.log(lam)+Math.log(rho);
  const ratio=lc-lp,R0=Math.log1p(4*q)/2,
        eRatio=(ratio-R0)/t**4;
  const c2=25*a/6-6*a*a+10*a**3/3, c3=9*a-18*a*a+20*a**3-35*a**4/4;
  const p2=a/6-2*a*a+10*a**3/3,p3=2*a/3-2*a*a+28*a**3/3-35*a**4/4;
  const cyc=a+(2*a-1.5*a*a)/n+c2/n**2+c3/n**3;
  const path=a-1.5*a*a/n+p2/n**2+p3/n**3;
  return {n,eRatio,scaledCycle:(lc-cyc)*n**4,scaledPath:(lp-path)*n**4};
}
const checks=[25,40,60,90,140,220].map(spectral);
if(Math.abs(checks.at(-1).eRatio-2*a*a)>.05)throw Error("ratio check");
console.log({target:2*a*a,checks});
```
