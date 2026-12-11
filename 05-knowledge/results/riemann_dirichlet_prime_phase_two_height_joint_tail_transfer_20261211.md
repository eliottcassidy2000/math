# The two-height Dirichlet prime tail transfers with an explicit correlation rate

2026-12-11 · riemann · **PROVED for first-prime-power polynomials.** The [one-height transfer](https://github.com/eliottcassidy2000/math/commit/61e5780ae4c0cb9bdb8fb9d12dbb378c2f09032e) compares real character moments to the independent model. At two deterministic heights separated by \(a/\log u\), mixed moments preserve the exact covariance mark. With \(a\ne0\), let \(K=\log X\), \(K/\log u\to\beta>2\) (including \(\infty\)), \(v=u^2\log^2u\), and define
\[
 J=\frac8{1-4/\beta^2},\qquad
 \rho=\frac{|\int_2^\beta e^{iax}x^{-3}\,dx|}
              {\int_2^\beta x^{-3}\,dx},\qquad R=\frac{2J}{1+\rho}.
\]
For \(P_{\chi,X}(t)=\sum_{p\le X}\chi(p)p^{it}/(\sqrt p\log p)\), if \(q\) tends through odd primes and \(\liminf\log q/(vK)>R\), then in either primitive parity family, or their union,
\[
 -\log\Pr_\chi\big(|P_{\chi,X}(t)|\ge u,\
              |P_{\chi,X}(t+a/\log u)|\ge u\big)\sim Rv
\]
uniformly at each deterministic \(t\). It is not a result for an adaptively selected pair of centers or for the optimized zero-window cost. In the full independent model, the short-separation rise in the rate is \(16a^2\log(1/|a|)+O(a^2)\) above the one-height baseline 8, rather than a pure quadratic rise.

## The correlated independent model

Let \(Y=(S_1,S_2)/u\), where \(S_1,S_2\) are the independent-prime polynomials but with the *same* phase at each prime and the second set of coefficients multiplied by \(e^{ia\log p/\log u}\). A complex linear test \(\Re(\overline\ell_1Y_1+\overline\ell_2Y_2)\) at speed \(v\) has limiting log mgf
\[
 \frac14\int_2^\beta
     |\overline\ell_1+\overline\ell_2e^{iax}|^2\,\frac{dx}{x^3}.
\]
To derive it, split at \(p=u^2(\log u)^3\) as in the [saturated scalar model](riemann_dirichlet_prime_phase_sharp_constant_and_critical_cutoff_20261211.md). The small-prime block has uniformly negligible absolute tilt for fixed \(\ell\). All remaining single-prime tilts are \(o(1)\), so use the quadratic part of \(\log I_0\). Stieltjes partial summation and the prime number theorem give the weighted integral, first on compact \(x\)-bands and then by the integrable \(x^{-3}\) tail. No independence between the two centers is asserted.

Normalize the quadratic form by its diagonal \(1/(4J)\). The resulting Hermitian matrix \(C\) has diagonal 1 and off-diagonal entry of modulus \(\rho\). It is positive definite, since a nonconstant \(e^{iax}\) cannot be almost everywhere the same phase on an interval. The vector rate is \(Jz^*C^{-1}z\): the upper bound follows by exponential testing and compact covering, with exponential tightness from the coordinate tails. For the matching lower bound around any given \(z\), tilt by the unique vector whose limiting log mgf gradient is \(z\). Under that tilt the same finite-dimensional Chernoff argument at nearby parameters concentrates the vector at \(z\). Minimizing over phases at prescribed radii yields the rate
\[
 \mathcal I(r_1,r_2)=
       \frac{J}{1-\rho^2}(r_1^2+r_2^2-2\rho r_1r_2).
\]
In particular the least cost when both radii exceed one is \(\mathcal I(1,1)=R\), since its two partial derivatives are positive there and the rate is convex.

## Mixed moment transfer and simultaneous lower bound

The model Mellin rate for \(b_1,b_2>0\) is
\[
 \Lambda(b_1,b_2)=\sup_{r_i>0}
       \left(\sum_i b_i\log r_i-\mathcal I(r_1,r_2)\right).
\]
This follows by binning the radii on compact subsets. Large radii are uniformly negligible in the upper bound by the scalar infinite-model tail applied to the maximum of the two radii; its Gaussian-rate upper bound dominates any fixed power at speed \(v\). On such bounded complements, radii near zero are negligible because both \(b_i>0\). The maximizer is unique by strict concavity. At \(b_1=b_2=R\) it is \((1,1)\), so \(\Lambda(R,R)=-R\). At a common \(b>R\) the maximizer is \((\sqrt{b/R},\sqrt{b/R})\), giving both components of \(\nabla\Lambda\) positive. The gradient is the pair of log radii; differentiability near these points follows from the negative definite Hessian of the objective at its unique interior maximizer.

At orders \(2s_i\) with \(s_i/v\to b_i/2\), expand the product of the two \(s_i\)-th powers before taking an absolute square. All positive integer labels are at most \(X^{s_1+s_2}\). If \(2X^{s_1+s_2}<q\), the fixed-parity trace retains exactly the same equal-product labels as the shared-prime model, including coincidences *across* heights. Removing the principal character, when needed, has normalized cost \(q^{-1}\exp((s_1+s_2)K+O(s_1+s_2))\) or less, superexponentially small on speed \(v\) with a strict margin. Thus the Mellin rate transfers throughout a neighborhood of \((R,R)\) under the stated budget.

Markov at \(b=(R,R)\) gives the upper bound for both radii being at least one. For the lower bound, tilt the character law by the product of absolute powers with common order \(b>R\) just above \(R\). The mixed Mellin limits at independent shifts of both orders show by exponential Markov that **both** log radii concentrate at their positive tilted gradient. Use even integers approximating each order, so no approximating argument for the character exponential of a value is needed. Undo the tilt on a small positive neighborhood and let \(b\downarrow R\); the rate tends to \(R\). Every comparison is uniform in the deterministic common height because orthogonality depends only on the labels, and the principal correction was bounded uniformly.

## Short-offset geometry

At \(\beta=\infty\), the normalized spectral measure has density \(8x^{-3}\) on \([2,\infty)\). Its first moment is finite but its second moment diverges logarithmically. Thus
\[
 1-\Re\widehat\mu(a)
 =8a^2\int_{2|a|}^\infty\frac{1-\cos y}{y^3}\,dy
 =4a^2\log(1/|a|)+O(a^2).
\]
The imaginary part is \(O(a)\) by the finite first moment, so replacing the real part by its modulus changes only \(O(a^2)\). Expanding \(16/(1+\rho)\) gives the asserted rate rise. At finite \(\beta\) the usual quadratic behavior instead follows from the finite variance of the normalized spectral measure. The mark that distinguishes these regimes is the common prime phase at a given log-scale position, not merely the marginal variance at each of two centers.

## Exact diagonal replay

Run in Node. Two different coefficient rows in a finite field model share prime labels. The replay verifies six corrected parity traces against the mixed equal-product sum. The analytic asymptotics do not use these finite calculations.

~~~js
const q=101,F=401,N=q-1;
const mod=x=>(x%F+F)%F;
function pow(a,n,m){let r=1;while(n){if(n&1)r=r*a%m;a=a*a%m;n>>=1;}return r;}
const g=2,w=pow(3,4,F),logs=new Map;
for(let i=0,x=1;i<N;i++,x=x*g%q)logs.set(x,i);
if(logs.size!==100||pow(w,50,F)!==400||pow(w,20,F)===1)throw Error("generators");
const P=[2,3],A=[[1,5],[7,2]],cases=[];
for(let s=1;s<=2;s++)for(let t=1;t<=2;t++){
 if(2*3**(s+t)>=q)continue;
 let C=new Map([[1,1]]);
 for(const [j,r] of [[0,s],[1,t]])for(let h=0;h<r;h++){
  const U=new Map;
  for(const [v,c] of C)for(let k=0;k<2;k++){
   const u=v*P[k];U.set(u,mod((U.get(u)||0)+c*A[j][k]));
  }
  C=U;
 }
 const diag=mod([...C.values()].reduce((l,r)=>l+r*r,0)),pc=mod([...C.values()].reduce((l,r)=>l+r,0)**2);
 for(let par=0;par<2;par++){
  let sum=0;
  for(let j=par||2;j<N;j+=2){
   let u=0,v=0;
   for(const [x,c] of C){
    const e=j*logs.get(x%q)%N;
    u=mod(u+c*pow(w,e,F));v=mod(v+c*pow(w,(N-e)%N,F));
   }
   sum=mod(sum+u*v);
  }
  if(sum!==mod(50*diag-(par?0:pc)))throw Error("mixed trace");
  cases.push([s,t,par]);
 }
}
console.log(cases);
~~~
