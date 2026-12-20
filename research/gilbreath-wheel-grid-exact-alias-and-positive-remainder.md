# An exact alias formula for the wheel grid, with a positive remainder

The [all-inverse-power law](https://github.com/eliottcassidy2000/math/blob/fe9752a1f1899c941ff536a513c1b447131c5674/research/gilbreath-wheel-grid-all-inverse-powers.md) describes the endpoint terms. A different calculation, directly in the Fourier coefficients, gives an **exact** convergent formula. Let E(d) be the normalized grid discrepancy, B its constant term, and put

    D(x)=ψ(x+1)−log x+1/(x+1).

For every integer d≥1,

    E(d) = −log² d+2 log d+B+2 Σ_(n≥1) D(nd)/n.

Equivalently the positive remainder after the quadratic log polynomial is

    2 ∫₀^∞ [1/t−1/(exp t−1)+exp(−t)] [−log(1−exp(−dt))] dt.

The remainder therefore extends to a strictly completely monotone function of positive d: every derivative of order j has sign (−1)^j. This is a genuine bound on the exact correction, separate from the divergent even-power expansion.

## Alias first, subtract the singular sample in the same frame

The kth nonzero Fourier coefficient of F, for k>0, is

    c_k=Σ_(h≥2) 1/[h(h+k)] = (H_(k+1)−1)/k.

This follows by multiplying the square-summable positive Fourier series of the filter by its conjugate. Its constant coefficient is K=ζ(2)−1. Abel damp these coefficients by exp(−t k). Summing d regularly spaced points aliases exactly the multiples of d. Removing the sample at zero **with the same damping** gives

    E(d)=−K+2 lim_(t↓0) [Σ_(n≥1)(H_(dn+1)−1) exp(−tdn)/n
                         −Σ_(n≥1)(H_(n+1)−1) exp(−tn)/n].

The other sample points are continuity points of F, so Abel convergence justifies the limit. Now H_(dn+1)−1=log(dn)+γ−1+D(dn). The D terms converge absolutely. Let U(t)=Σ (log n)exp(−tn)/n and V(t)=Σ exp(−tn)/n. Since V(t)=−log(1−exp(−t)), its singular part is log(1/t). Also U′(t)=−Σ log n exp(−tn) differs from −[log(1/t)−γ]/t by O(log(2/t)). The latter comparison is the integral ∫ log x exp(−tx) dx, with sum–integral error bounded by variation on [1,∞) and the integrable part on [0,1]. Integrating U′ from t to dt, then combining the V terms, gives exactly −(log d)²/2+log d for the finite contribution of the logarithmic subtraction. The fixed additive constant is B, since D(nd)=O(1/(nd)) and the previously proved grid expansion identifies the limit at large d.

The standard integral for ψ minus the Frullani logarithm gives

    D(x)=∫₀^∞ exp(−xt)[1/t−1/(exp t−1)+exp(−t)] dt.

The bracket is positive, using exp t−1>t. Summing its positive integrals over n yields the displayed formula and also permits differentiation on every compact range d>0. The resulting measure is a positive mixture of exp(−ndt), so no cancellation is hidden in the monotone remainder.

## An alternative exact split

With e(x)=ψ(x)−log x+1/(2x),

    remainder = ζ(2)/d + 2[ψ(1+1/d)+γ] + 2 Σ_(n≥1) e(nd)/n.

This follows from D(x)=e(x)+1/(2x)+1/(x+1) and the digamma progression sum. It separates the absolutely converging endpoint series from the Bernoulli asymptotic one. Equally, the integral representation allows insertion in the tilted divisor expectations without exchanging an infinite divergent power series. The shared regularization at the vanished sample is the essential gluing: damping the two alias sums independently would move the finite log terms.

Nothing here counts consecutive-prime spacings; this is an exact identity for the harmonic wheel energy.

## Numerical replay

The convergent formula agrees with direct grid sums in the fixtures below, with truncation error about 2.1·10⁻¹⁰ at d=1 and smaller thereafter.

```js
console.log((()=>{const K=Math.PI**2/6-1,ga=.5772156649015329,B=2*(-2.00635645590858485)+Math.log(2*Math.PI)**2-1-Math.PI**2/4;
function ee(x){let t=0;while(x<16){t-=1/x;x++;}let z=1/x;return t+Math.log(x)-z/2-z*z/12+z**4/120-z**6/252+z**8/240;}
function b(x){let z=1/x;if(x>=32)return -z*z/12+z**4/120-z**6/252+z**8/240-z**10/132;return ee(x)-Math.log(x)+z/2;}
function grid(n){let s=0;for(let j=1;j<n;j++){let t=j/n,x=-Math.log(2*Math.sin(Math.PI*t))-Math.cos(2*Math.PI*t),y=Math.PI/2-Math.PI*t-Math.sin(2*Math.PI*t);s+=x*x+y*y;}return s-n*K;}
const N=20000;return [1,2,3,4,8,32,128,512].map(d=>{let w=0;for(let n=1;n<=N;n++)w+=b(d*n)/n;let l=Math.log(d),g=-l*l+2*l+B+Math.PI**2/(6*d)+2*(ee(1+1/d)+ga)+2*w,v=grid(d);return [d,v,g,v-g]});})());
```
