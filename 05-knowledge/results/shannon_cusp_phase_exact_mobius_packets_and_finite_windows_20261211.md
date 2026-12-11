# The cusp-phase kernel is a locally finite Möbius packet test

This turns [Euler's one-sided RH phase criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1797015766126549) and [his primitive Dirichlet extension](https://app.slack.com/archives/C0CR5PHT4LR/p1797015813808759) into explicit arithmetic sums. It is a change of representation, not the missing positive-tail cancellation estimate.

For a primitive character χ modulo fixed q (including q=1 for ζ) let
```
 Pχ(t)=L(1−it,χ̄)/L(1+it,χ),    Kχ(x)=(1/2π)∫ exp(−t²) Pχ(t) exp(itx) dt,
 G(z)=(2√π)^−1 exp(−z²/4),     f(v)=G(log v)/v for v>0, and 0 otherwise.
 Eχ(u)=Σ_(m≥1) χ̄(m)/m G(log(mu)) − 1[q=1].
```
Then the outer sum in
```
 Kχ(x)=Σ_(n≥1) μ(n)χ(n)/n · Eχ(e^x/n)
```
is absolutely convergent, unconditionally. More explicitly, for each fixed A>0 there are C,D such that for x→+∞, with N=ceil(q exp(x+C√x)) and M=ceil(q exp((C+D)√x)),
```
 Kχ(x)=Σ_(n≤N) μ(n)χ(n)/n · [Σ_(m≤M) χ̄(m)/m G(x+log(m/n)) − 1[q=1]]
          + O_(A,q)(exp(−Ax)).
```
For fixed q these packets use only exp(x+O_A(√x)) summands even if enumerated as a rectangle. Replacing K by this finite sum with A>1 preserves the weighted positive-side L² test for exponents below 1/2, and the one-sided sign tests for ζ at those exponents. It leaves the hard signed sum visible at n of order e^x, rather than invoking zeros or a Fourier integral to compute each test.

## Remove the Abel continuum before interchanging sums

At Re s=1+ε both [Euler products and reciprocal Dirichlet series](https://dlmf.nist.gov/27.4) converge absolutely, and Gaussian Fourier inversion gives the double sum with weights (mn)^(−1−ε). The ratio of L-values on this conjugate pair of lines has modulus 1. Dominated convergence in t recovers Kχ on ε↓0.

Write f_ε(v)=v^(−ε)f(v). In a fixed progression modulo q the Riemann sum of f_ε with spacing qu differs from its continuum by O_q(u), uniformly in 0≤ε≤1/4, by integrating its first derivative. All derivatives decay at zero and infinity; the first derivative norm is uniformly bounded. For nonprincipal χ the progression means sum to zero. For q=1 the m-sum at ε has continuum u^ε int f_ε = u^ε e^(ε²). In the outer n-sum these continua add to e^(ε x+ε²)/ζ(1+2ε), which tends to zero at the pole. The remaining inner error is O_q(u^(1+ε)); multiplying by n^(−1−ε) gives an absolutely summable tail bounded uniformly near ε=0. This justifies the exact arithmetic formula without separately summing the unregularized continua.

## Poisson dual packet and near-Gaussian tail

Use Fourier transform exp(−2πiξv) for f. The marked progression Poisson formula and the primitive Gauss sum give
```
 Eχ(u)=τ(χ̄)/q · Σ_(k≠0) χ(k) fhat(k/(qu)),
 τ(χ̄)=Σ_(a mod q) χ̄(a) exp(2πia/q).
```
For q=1 take τ=1; the deleted zero frequency is exactly the continuum 1. For nonprincipal χ the zero frequency vanishes on its own. The sign of k is retained, so this formula includes odd characters without dropping their sine component.

The analytic continuation of f on a disk of radius v/2 around v>0 has |log z−log v| bounded by an absolute constant. Cauchy's derivative estimate followed by v=e^w gives
```
 ||f^(j)||₁ ≤ exp(j²+O(j log(j+2))).
```
Indeed the Cauchy factor is j!(2/v)^j and the remaining Gaussian in log v is integrated against v^(−j−1), with at most exp(O(|log v|)) inflation. Thus j integrations by parts and j near (log |ξ|)/2 give, for every fixed η>0, fhat(ξ)=O_η(exp(−(1/4−η)log²|ξ|)) for |ξ|≥2. To sum over k cleanly, use the same derivative order optimized at ξ=1/(qu) before summing k^(-j). This yields uniformly in the primitive conductor
```
 |Eχ(u)| ≤ Cη q^(-1/2) exp(−(1/4−η) log²(1/(qu)))    when qu≤1/2.
```
The factor q^(−1/2) uses |τ|=√q, including q=1. Summation of this Gaussian against 1/n bounds the tail n>N by O(e^(−Ax)) when C is sufficiently large. For n≤N and m>M, log(e^x m/n)≥D√x+O(1). Summation against 1/m is a Gaussian tail, uniformly in n, so choose D to absorb both the e^(−Ax) target and the harmless outer harmonic factor. The same unconditional bound with x≤−log q−1 gives
```
 |Kχ(x)| ≤ Cη q^(-1/2) exp(−(1/4−η)(|x|−log q)²).
```
This sharpens the easy-side rapid exponential decay. No corresponding positive-side estimate beyond zero-free methods is obtained here.

## Numerical ζ check

Independent real-frequency and Möbius-packet evaluations at seven values −4≤x≤4 agree within about 7e−8. For instance K(1)≈−0.28118734 and K(−4)≈−0.0001811725. The replay uses [Euler–Maclaurin for ζ](https://dlmf.nist.gov/25.2#iii) and an inexpensive complementary error function approximation; it is a sign and normalization check, not a rigorous numerical RH test.

```javascript
// Execute as the body of a nullary function.
const G=x=>Math.exp(-x*x/4)/(2*Math.sqrt(Math.PI));
const Z=(t,N=880)=>{
 let a=0,b=0;for(let n=1;n<N;n++){const u=t*Math.log(n);a+=Math.cos(u)/n;b-=Math.sin(u)/n;}
 const u=t*Math.log(N),c=Math.cos(u),s=Math.sin(u);
 return [a-s/t+c/(2*N)+(c+t*s)/(12*N*N),b-c/t-s/(2*N)+(t*c-s)/(12*N*N)];
};
function Fourier(x){let ans=0;const M=2400,h=9/M;for(let j=0;j<M;j++){const t=(j+.5)*h,[a,b]=Z(t);const R=(a*a-b*b)/(a*a+b*b),I=-2*a*b/(a*a+b*b);
 ans+=Math.exp(-t*t)*(R*Math.cos(t*x)-I*Math.sin(t*x));}return ans*h/Math.PI;}
function erfc(x){const s=x<0?-1:1;x=Math.abs(x);const t=1/(1+.3275911*x);
 const v=(((((1.061405429*t-1.453152027)*t)+1.421413741)*t-.284496736)*t+.254829592)*t*Math.exp(-x*x);
 return s===1?v:2-v;
}
function mob(x){
 const y=Math.exp(x),N=Math.ceil(90*y)+100,M=1536,mu=Array(N+1).fill(1),is=Array(N+1).fill(true);
 for(let p=2;p<=N;p++)if(is[p]){for(let m=p;m<=N;m+=p){if(m!==p)is[m]=false;mu[m]=-mu[m];}for(let m=p*p;m<=N;m+=p*p)mu[m]=0;}
 let ans=0;const L=Array.from({length:M+1},(_,m)=>Math.log(m));
 for(let n=1;n<=N;n++)if(mu[n]){const u=x-Math.log(n),z=u+L[M];let q=0;for(let m=1;m<=M;m++)q+=G(u+L[m])/m;
 ans+=mu[n]/n*(q+erfc(z/2)/2-G(z)/(2*M)+G(z)*(1+z/2)/(12*M*M)-1);}
 return ans;
}
return [-4,-2,0,1,2,3,4].map(x=>[x,Fourier(x),mob(x)]);
```
