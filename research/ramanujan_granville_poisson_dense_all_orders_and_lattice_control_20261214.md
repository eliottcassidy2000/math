# All dense Poisson-profile coefficients, with a lattice control

For bounded integrable f≥0 on the line, put μ_r=∫f^r, with μ_1>0. Let Y_t=∫ f dΠ_t for a homogeneous Poisson process of intensity t, and F_f(t)=E|Y_t/(t μ_1)−1|/2. Assume f is C¹ on at least one compact interval of positive length, with its derivative bounded away from zero there. This applies to the Gaussian kernel of the [growing-wheel unmarked model](https://github.com/eliottcassidy2000/math/commit/adadc4df0ebc58e5ce671fb999f94e8dc5a9004c). No uniform finite-rank error or assertion about actual primes is intended.

Then, for any fixed integer M≥1,
```
 F_f(t) = [sqrt(μ_2)/(μ_1 sqrt(2πt))]
          · [1 + Σ_{m=1..M} C_m t^(−m) + O_f,M(t^(−M−1))].
```
Set a_r=μ_r/μ_2^(r/2). To compute C_m, take every multiset of cumulants with counts k_r (r≥3) satisfying Σ(r−2)k_r=2m, and let J=Σ r k_r. Add
```
 (−1)^(J/2+1) (J−3)!! · ∏_r (a_r/r!)^k_r / k_r! .
```
Thus there are no absolute integer-power terms in this dense expansion. For the Gaussian f=φ the first relative term is the independently derived [negative correction](https://github.com/eliottcassidy2000/math/commit/9f5219d2de287ccc2334e92994f3328edd3abd70). The next is **positive**:
```
 C_2 = (1/π) · [1/(240√3)−1/(24√15)−5/768+35/(864√2)−35/2592]
     = 0.00008855632036…
```
It is the absolute t^(−5/2) correction, not a reversal of monotonicity of the complete profile.

## Proof

Normalize W=(Y_t−tμ₁)/√(tμ₂). The Poisson exponential formula gives its Fourier exponent as −u²/2 plus Σ_{r≥3} a_r(iu)^r t^{1−r/2}/r!. The real part only contains integer powers of t^−1: a monomial with total grading l=Σ(r−2)k_r has Fourier degree J≡l mod 2 and is purely imaginary for odd l. Use the classical [absolute-moment characteristic-function identity](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/DCED57CF9328A0C38DE39C20A83A9812/S1446788700010648a.pdf/div-class-title-formulae-for-absolute-moments-div.pdf#page=1), also obtained by integrating 1−cos(ux) against 2/(πu²) and applying Tonelli. Subtracting the normal comparison cancels the constant term inside the integral. A real monomial of Fourier degree J then contributes the negative of its sign times the normal Gaussian integral of u^(J−2); relative to √(2/π) this moment is (J−3)!!.

For rigor, fix M and integrate the expansion through grading 2M+1 in the range |u|≤t^δ with δ>0 sufficiently small depending on M. The log-remainder after expanding the bounded jump exponential through r=2M+3 is at most O(t^−M−1 |u|^(2M+4)). In the subsequent exponential Taylor expansion, discard all terms of grading at least 2M+2; their integrable absolute error is at most t^−M−1 times a fixed polynomial in |u| times exp(−u²/4). The polynomial has zero constant and linear terms because every correction starts at degree three. To see the uniform majorant, the correction exponent is O(t^−1/2 |u|³)=o(u²) in the cutoff range, so the standard exponential Taylor estimate can absorb its exponential in exp(u²/4). Grading 2M+1 is imaginary and contributes zero.

Outside that cutoff and up to c√t, boundedness of f and 1−cos(v)≥c'v² on a small fixed interval give exp(−c''u²). For larger |u|, restrict the real part to the stated monotone interval and change variables to f(x). Its cosine integral has a positive gap from the interval length for every nonzero frequency, uniformly on each compact set of frequencies bounded away from zero. The Riemann–Lebesgue lemma gives the gap for all sufficiently large frequencies because the resulting interval density is integrable. This supplies exp(−ct) for |u|≥c√t; integration against u^−2 costs no further power. These bounds justify the remainder stated above. For φ, a_r=√(2/r) π^((2−r)/4); the five partitions of grading four give a₆/240−a₃a₅/48−5a₄²/384+35a₃²a₄/576−35a₃⁴/1152, yielding the displayed coefficient.

## A lattice control that changes even the first correction

Set f=1 on a unit interval and zero elsewhere. Then all μ_r=1, but the preceding Fourier gap fails: the jump transform has exact secondary peaks. If P_t is Poisson(t) and n=floor(t), the elementary identity E|P_t−t|=2t·P(P_t=n) follows from k P(P_t=k)=t P(P_t=k−1) and summing the positive part. With θ=t−n, Stirling gives
```
 F_f(t) = P(P_t=n)
        = (2πt)^−1/2 [1 + (θ(1−θ)/2−1/12)/t + O(t^−2)].
```
The formal local cumulants alone would give (a₃²−a₄)/24=0. At integer t the actual relative coefficient is −1/12; at half-integer t it is +1/24. The [older box-spline Fourier carrier](https://github.com/eliottcassidy2000/math/blob/70c3fa22057de7bda5a4aae3125c442539512a18/01-canon/theorems/THM-4392-lrc14-raw-carrier-box-spline-fourier-poisson-duality.md) provides a parallel warning: nonzero lattice modes must be priced separately from local Fourier behavior. It is a different lattice problem, not an identification of the two observables.

## Replay

The partition formula and independent characteristic-function quadrature give t²(F(t)/leading−1−C₁/t) approximately 0.00008887946, 0.00008871837, 0.00008863746 and 0.00008859692 at t=16,32,64,128. The quadrature is a diagnostic; the analytic tail split proves the expansion.

```js
const pi=Math.PI,rt=Math.sqrt;
const mu2=1/(2*rt(pi));
const a=r=>rt(2/r)*pi**((2-r)/4);
const df=n=>{let p=1;for(;n>1;n-=2)p*=n;return p};
const fact=n=>{let p=1;for(let i=2;i<=n;i++)p*=i;return p};
function coeff(m){
 let v=0;
 function walk(r,left,deg,prod){
   if(!left){v+=(-1)**(deg/2+1)*df(deg-3)*prod;return;}
   if(r-2>left)return;
   for(let k=0;k*(r-2)<=left;k++)walk(r+1,left-k*(r-2),deg+r*k,prod*(a(r)/fact(r))**k/fact(k));
 }
 walk(3,2*m,0,1);return v;
}
const c1=coeff(1),c2=coeff(2);
function simpson(n,b,f){let s=f(0)+f(b);for(let j=1;j<n;j++)s+=(j%2?4:2)*f(j*b/n);return s*b/(3*n)}
const phi=x=>Math.exp(-x*x/2)/rt(2*pi);
const core=Array.from({length:801},(_,j)=>phi(j/80));
function ratio(t){
 const scale=1/rt(t*mu2);
 function integrand(v){
  if(!v)return 0;
  let re=0,im=0;
  for(let j=0;j<core.length;j++){
    const w=v*scale*core[j],weight=j===0||j===800?1:(j%2?4:2);
    re+=weight*(-2*Math.sin(w/2)**2);
    im+=weight*(Math.abs(w)<.02 ? -(w**3)*(1/6-w*w/120+w**4/5040) : Math.sin(w)-w);
  }
  re*=t/120;im*=t/120;
  const g=-v*v/2;
  return Math.exp(g)*(-Math.expm1(re-g)+Math.exp(re-g)*2*Math.sin(im/2)**2)/(v*v);
 }
 return 1+rt(2/pi)*simpson(1000,14,integrand);
}
console.log({c1,c2,c3:coeff(3),rows:[16,32,64,128].map(t=>({t,scaled:t*t*(ratio(t)-1-c1/t)}))});
```
