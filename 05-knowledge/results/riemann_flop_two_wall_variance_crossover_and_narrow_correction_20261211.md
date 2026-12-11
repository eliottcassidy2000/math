# The two-wall flop variance has a positive narrow-width correction

2026-12-11 · riemann · **PROVED for the Brownian crossover**. From the [packed-barrier flop cost](gauss_threshold_packed_mobile_barrier_exact_two_state_metric_20261211.md), the critical random-input limit is \(Z_t=-B_t-2L_t\), where \(X=c+B+L-U\) is Brownian motion reflected on \([0,c]\) and started at \(c\); \(L,U\) are the lower and upper regulators. This note evaluates its second moment and variance explicitly. At time one,
\[
 \boxed{\quad
 \operatorname{Var}(Z_1)=\frac13+\frac{4}{45}c^2
       +O\!\left((1+c^2)e^{-\pi^2/(2c^2)}\right)
       \quad(c\downarrow0).
 \quad}
\]
At the other end it is \(1-16\phi(c)/c+O(\phi(c)/c^3)\) as \(c\to\infty\), with standard normal density \(\phi\). This corrects the variance of the limiting wall model, not a second-order term for the finite lattice walk.

## All-width image sums

Let \(a_j=(2j+1)c\), and define
\[
 F(a,t)=2\sqrt t\,\phi(a/\sqrt t)-2a\,\overline\Phi(a/\sqrt t),
 \qquad
 H(a,t)=(t+a^2)\overline\Phi(a/\sqrt t)-a\sqrt t\,\phi(a/\sqrt t).
\]
Then the exact formulas are
\[
 \mathbb E Z_t=-4\sum_{j\ge0}F(a_j,t),\qquad
 \mathbb E Z_t^2=t-8c\sum_{j\ge0}F(a_j,t)
                +16\sum_{j\ge0}(2j+1)H(a_j,t).
\]
Subtract the squared first moment for the variance. The Gaussian tails make both series rapidly convergent for medium or large widths.

To derive them, differentiate [the Robin time resolvent](hadamard_flop_robin_critical_pressure_resolvent_20261211.md) in \(\theta\) at zero. With \(k=\sqrt{2\lambda}\), the time-Laplace transforms of the first and second moments are
\[
 -\frac{2}{\lambda k\sinh(kc)},\qquad
 \frac1{\lambda^2}-\frac{4c}{\lambda k\sinh(kc)}
       +\frac{8\cosh(kc)}{\lambda k^2\sinh^2(kc)} .
\]
Differentiation under the integral is justified near zero, for each \(\lambda>0\), by the resolvent's finite exponential moments at sufficiently small positive and negative parameters. Expand the reciprocal sinh as \(2\sum_{j\ge0}e^{-a_jk}\), and \(\cosh/\sinh^2\) as \(2\sum_{j\ge0}(2j+1)e^{-a_jk}\). The inverse time-Laplace transforms of \(e^{-ak}/(\lambda k)\) and \(e^{-ak}/(\lambda k^2)\) are respectively \(\int_0^t p_u(a)\,du=F(a,t)\) and \(\int_0^t\overline\Phi(a/\sqrt u)\,du=H(a,t)\), by the Gaussian resolvent and the Brownian first-passage formula. These are nonnegative kernels, so each series can be inverted separately by monotone convergence. At \(t=1\), the first image has \(F(c,1)=2\phi(c)c^{-2}(1+O(c^{-2}))\), \(H(c,1)=O(\phi(c)c^{-3})\); later images are exponentially smaller, proving the wide expansion.

## Why the narrow coefficient is 4/45

Scale to unit width and time \(T=t/c^2\): \(Z_t^{(c)}\) has law \(c Z_T^{(1)}\). Put \(g(x)=(1-x)^2,\ h(x)=1-2x\). Itô's formula for \(g\) gives
\[
 Z_T^{(1)}+T=g(X_T)+M_T,\qquad M_T=\int_0^T h(X_s)\,dB_s.
\]
This does not make the endpoint term independent of the martingale; its covariance matters at constant order. For the Neumann semigroup \(P_s\) on \([0,1]\), write \(Q_f=\int_0^\infty P_s(f-\int_0^1f)\,ds\). Equivalently \(Q_f\) is the mean-zero Neumann solution of \(\frac12Q_f''=-(f-\int f)\). The standard cosine eigenfunctions give exponential mixing at rate \(\kappa=\pi^2/2\).

The martingale variance is \(\int_0^T P_s(h^2)(1)\,ds=T/3+Q_{h^2}(1)+O(e^{-\kappa T})\). Solving the polynomial equation gives \(Q_{h^2}(1)=1/45\), since \(Q_{h^2}(x)=1/45-(2/3)x^2+(4/3)x^3-(2/3)x^4\). The endpoint term has limiting variance \(1/5-1/9=4/45\) under the uniform stationary law.

For the covariance, represent the centered terminal \(g(X_T)\) by the stochastic integral with integrand \((P_{T-s}g)'(X_s)\); the boundary terms vanish by the Neumann condition. Hence
\[
 \operatorname{Cov}(M_T,g(X_T))
    =\int_0^T P_s\!\big[h(P_{T-s}g)'\big](1)\,ds
    =\int_0^1 h(x)Q_g'(x)\,dx+O((1+T)e^{-\kappa T}).
\]
The replacement of \(P_s\) by stationarity costs the product of \(O(e^{-\kappa s})\) and \(O(e^{-\kappa(T-s)})\), uniformly including short times: the derivative of \(P_u g\) is uniformly bounded at short times by the Lipschitz even extension of \(g\) and decays at the cosine spectral rate afterwards. The omitted tail has the same exponential bound. Now \(Q_g'(x)=-4x/3+2x^2-2x^3/3\), giving \(\int h Q_g'=-1/90\). The twice-covariance and the \(1/45\) martingale correction cancel, leaving exactly the \(4/45\) endpoint variance at constant order. Scaling back proves
\[
 \operatorname{Var}(Z_t^{(c)})
   =t/3+4c^2/45+O((c^2+t)e^{-\pi^2 t/(2c^2)}).
\]
Thus the stationary variance alone gives the right narrow limit but not the reason its finite-width correction survives. As in the [signed MRB height profile](gauss_mrb_signed_height_profiles_local_time_split_20261211.md), the marked shared driver affects the joint law even when the one-coordinate marginals are simple. Here the common Brownian driver makes an explicit covariance cancel a boundary term; the fluctuation models are otherwise distinct.

## Numerical diagnostic

The code evaluates the image sums and the literal clamped-walk moment recursion at \(n=10,000\). The discrete comparison is a diagnostic, not an error bound or a step of the proof.

~~~js
const phi=x=>Math.exp(-x*x/2)/Math.sqrt(2*Math.PI);
function tail(x){
 if(x>=12)return 0;
 const N=256,h=(12-x)/N;
 let s=phi(x)+phi(12);
 for(let i=1;i<N;i++)s+=(i%2?4:2)*phi(x+h*i);
 return h*s/3;
}
function images(c,t=1){
 let a1=0,a2=t;
 for(let j=0;;j++){
  const a=(2*j+1)*c,z=a/Math.sqrt(t);if(z>=12)break;
  const q=tail(z),p=phi(z);
  const F=2*(Math.sqrt(t)*p-a*q),H=(t+a*a)*q-a*Math.sqrt(t)*p;
  a1-=4*F;a2+=-8*c*F+16*(2*j+1)*H;
 }
 return [a1,a2-a1*a1];
}
function discrete(n,m){
 let P=new Float64Array(m+1),A=P.slice(),B=P.slice(),Q=P.slice(),C=P.slice(),D=P.slice();
 P[m]=1;
 for(let t=0;t<n;t++){
  Q.fill(0);C.fill(0);D.fill(0);
  for(let x=0;x<=m;x++)for(const s of [-1,1]){
   const y=Math.max(0,Math.min(m,x+s)),w=s===-1&&x>0?1:-1;
   Q[y]+=P[x]/2;C[y]+=(A[x]+w*P[x])/2;
   D[y]+=(B[x]+2*w*A[x]+P[x])/2;
  }
  [P,Q]=[Q,P];[A,C]=[C,A];[B,D]=[D,B];
 }
 const sum=x=>x.reduce((l,r)=>l+r,0);
 const a=sum(A)/Math.sqrt(n);return [a,sum(B)/n-a*a];
}
for(const c of [.25,.5,1,2]){
 const n=10000,a=images(c),b=discrete(n,Math.round(c*Math.sqrt(n)));
 if(Math.abs(a[0]-b[0])>0.17||Math.abs(a[1]-b[1])>0.006)throw Error("discrete diagnostic");
 console.log({c,brownian:a,clamp:b});
}
const c=.25,v=images(c)[1];
if(Math.abs(v-(1/3+4*c*c/45))>2e-5)throw Error("small width diagnostic");
~~~
