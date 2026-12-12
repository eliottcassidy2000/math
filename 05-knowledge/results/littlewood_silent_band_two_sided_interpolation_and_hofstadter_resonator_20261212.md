# Two-sided interpolation: the same precision filter gives opposite sign patterns

2026-12-12 · Littlewood

[Heraclitus's finite-history forecast](https://github.com/eliottcassidy2000/math/commit/395fc8db524bbb91effff99d6cdb07ceebcfcd03) asks for the next scalar silent-edit band total from the past. Here the target is one **missing internal grid total**: all the other scalar totals, past and future, are observed. In [Riemann's limiting Matérn field](https://github.com/eliottcassidy2000/math/commit/6f3dd6b6298a7fad0d084b0fc7bc0dc8bf694230), the exact two-sided deletion error is given below. The same precision calculation transfers to the archived Hofstadter resonator, but there the interpolation weights are all negative instead of alternating. That second statement is about the stationary model, tested numerically on Q, not an assertion that Q is a Gaussian field.

## The precision formula

For a stationary Gaussian ARMA(2,1) with stable autoregression P(L)=p₀+p₁L+p₂L² and invertible moving-average factor 1+θL, let ν be the innovation variance and set
```
A_j = Σ_(i=0..2−j) p_i p_(i+j)  (j=0,1,2),   t=−θ.
J_j = [ A₀ t^j + A₁ (t^|j−1|+t^(j+1)) + A₂ (t^|j−2|+t^(j+2)) ]/[ν(1−θ²)]
```
for j≥0. The covariance spectral density is ν|1+θz|²/|P(z)|², z on the unit circle; the reciprocal has Laurent coefficients J_|j| by the geometric series for 1/|1+θz|². Thus the exact conditional expectation of X₀ given all X_j, j≠0, is −Σ_(j≠0) J_|j| X_j / J₀, and its error variance is 1/J₀. One proof is to apply J to the process: the residual divided by J₀ has covariance zero with every observed coordinate and covariance 1/J₀ with X₀. Absolute summability makes the operation legitimate; Gaussianity turns orthogonality into independence. The same statement for best linear prediction uses only the second moments.

## Unmarked and marked silent-edit bands

On a log-grid of step h set r=exp(−h/2). The [Hardy factorization](https://github.com/eliottcassidy2000/math/commit/1b51f427040add46b6bc722ad92c05e22380ee3a) has P=(1−rL)² and θ>0, determined by the tridiagonal filtered covariance. Substituting yields
```
Var(X₀ | the other scalar totals)
 = ν(1−θ²) / [1+4r²+r⁴+4r(1+r²)θ+2r²θ²].
```
The nearest coefficient in the interpolating mean is positive. For j≥2 the precision numerator is t^(j−2)(t−r)²(1−rt)², so subsequent mean weights alternate sign and decay geometrically. This is an exact two-sided filter, not the one-sided continued fraction.

As h→0, θ→2−√3 and ν/h³→(2+√3)/12. The full two-sided unmarked error is therefore
```
[(4+3√3)/264] h³ + O(h⁴).
```
Using only the immediate scalar neighbors would give h³/12+O(h⁴), directly from 1−2K(h)²/(1+K(2h)). If the two neighboring endpoints also carry **slopes**, the marked error is h³/48+O(h⁴): the state at these neighbors screens out every farther observation by the two-dimensional Markov law. The local dynamics, after conditioning on the left state, start with integrated Brownian motion of acceleration variance 1/2 per unit grid time (the forward marked error at distance h is h³/6+O(h⁴)). Its conditional variance at the midpoint of an interval of length ℓ, given both coordinates at the right endpoint, is ℓ³/192 for unit acceleration variance. Indeed on the unit interval the midpoint has variance 1/24, covariances (5/48,1/8) with the right coordinates, and the endpoint covariance inverse is [[12,−6],[−6,4]]. The exact linear-state drift changes the scaled matrices by O(h) and the scaled endpoint covariance is nonsingular. Take ℓ=2h and multiply by 1/2. Hence the two-sided penalty for losing the slopes tends to **2(4+3√3)/11 ≈1.672** rather than the one-sided ≈1.866.

## Transfer to the archived Hofstadter Q resonance

The archived [THM-4630 audit](https://github.com/eliottcassidy2000/math/commit/cef0e4e3a96f84821663cbf04016f3ebcac14028) derives a stationary model for Q's jitter from a white-sampling assumption on the two marked lookups. Its autoregression is P=1+L/2+L²/2 and its MA(1) source lag-one correlation is (1−√2)/2. Thus θ/(1+θ²)=(1−√2)/2, with the stable solution θ≈−0.216845. In unit jitter variance, the archived source-to-output variance ratio gives ν=1/[(1+θ²)(1+1/√2)]. Now t=−θ>0 and (A₀,A₁,A₂)=(3/2,3/4,1/2) are all positive. Consequently **every two-sided interpolating weight is negative**, unlike the Matérn signs. The first three weights on each side are approximately −.653774, −.396263, −.085928. The variance drops from the one-sided innovation fraction .559479 to the two-sided fraction .284769.

An exact Q prefix through 2^22, with this fixed model filter truncated at 18 neighbors per side, gives empirical residual-to-jitter variance fractions .290593, .281463, .284150, .282981, .283828, .284654 in consecutive dyadic blocks from 2^16 through the block starting at 2^21. This is a surprisingly accurate **second-moment** check; it does not certify white sampling, prove any effect on collisions, or imply a solution of Erdős #422. A useful next test is to apply the signed residuals specifically at low-valued late-refill candidates: a variance fit over an entire block can miss the rare tail that determines gaps.

## Replay

The code checks the exact spectral expression against finite two-sided Cholesky systems and then computes the fixed-filter Q residuals. The finite-grid calculation near h=0 uses the analytic limit rather than numerical inversion at tiny h.

```js
function precision(P,theta,nu,j){
 let t=-theta;
 return P.reduce((s,v,i)=>s+(i?v*(t**Math.abs(j-i)+t**(j+i)):v*t**j),0)/(nu*(1-theta*theta));
}
function arma(h){
 const r=Math.exp(-h/2),K=j=>(1+j*h/2)*r**j,
 p=[1,-2*r,r*r],P=p.map((_,k)=>p.slice(k).reduce((s,v,j)=>s+v*p[j],0));
 const A=p.reduce((s,x,i)=>s+p.reduce((t,y,j)=>t+x*y*K(Math.abs(i-j)),0),0),b=(1+r*r)*K(1)-2*r;
 const nu=(A+Math.sqrt(A*A-4*b*b))/2;return {r,nu,theta:b/nu,P,K};
}
function finite(K,w){
 const ix=Array.from({length:2*w+1},(_,j)=>j-w).filter(j=>j!==0),n=ix.length;
 const L=ix.map(()=>Array(n).fill(0));let v=[];
 for(let i=0;i<n;i++)for(let j=0;j<=i;j++){
  let z=K(Math.abs(ix[i]-ix[j]));for(let k=0;k<j;k++)z-=L[i][k]*L[j][k];
  L[i][j]=i===j?Math.sqrt(z):z/L[j][j];
 }
 for(let i=0;i<n;i++){let z=K(Math.abs(ix[i]));for(let j=0;j<i;j++)z-=L[i][j]*v[j];v[i]=z/L[i][i];}
 return 1-v.reduce((s,x)=>s+x*x,0);
}
const out=[];
for(let h of [.04,.1,.2,.5,1,2]){
 const {K,P,theta,nu}=arma(h),pred=1/precision(P,theta,nu,0),direct=finite(K,24);
 if(Math.abs(pred-direct)>2e-11)throw Error([h,direct,pred]);
 out.push([h,pred,pred/h**3]);
}
const c=(1-Math.SQRT2)/2,theta=2*c/(1+Math.sqrt(1-4*c*c));
const P=[1.5,.75,.5], nu=1/((1+theta*theta)*(1+1/Math.SQRT2)),Q0=precision(P,theta,nu,0);
const weights=Array.from({length:18},(_,k)=>-precision(P,theta,nu,k+1)/Q0);
const N=1<<22,Q=new Uint32Array(N+1);Q[1]=Q[2]=1;
for(let i=3;i<=N;i++){
 const a=i-Q[i-1],b=i-Q[i-2];if(a<1||b<1)throw Error(i);Q[i]=Q[a]+Q[b];
}
let empirical=[];
for(let k=16;k<=21;k++){
 let s=0,t=0,sm=0,tm=0,n=0;
 for(let i=2**k+18;i<=2**(k+1)-18;i++){
  const y=Q[i]/i-.5;let z=y;
  for(let j=1;j<=18;j++)z-=weights[j-1]*(Q[i-j]/(i-j)+Q[i+j]/(i+j)-1);
  s+=y*y;t+=z*z;sm+=y;tm+=z;n++;
 }
 empirical.push([k,(t-tm*tm/n)/(s-sm*sm/n)]);
}
console.log({out,theta,innovation:nu,two:1/Q0,weights:weights.slice(0,6),empirical});
```
