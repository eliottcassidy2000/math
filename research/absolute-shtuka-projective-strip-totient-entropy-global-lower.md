# A uniform entropy floor for the determinant coefficient

Combining the [one-density Ferrers reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/31a3cdd98b4943acefb2ce09a98ad9735098451a/abstract-concepts/projective-strip-cheapest-rows-ferrers-scalar-reduction.md) with a weighted totient inequality improves the [local Euler floor](./absolute-shtuka-balanced-local-product-second-order-constant.md). For the unrestricted determinant-pair product optimum the asymptotic coefficient now lies in
```
[ −log(2π), log(π/6)−1 ] ≈ [ −1.837877, −1.647030 ].
```
The lower bound is uniform over all strip widths, not a finite-width trial. It uses the [thick–thin dichotomy](./absolute-shtuka-projective-incidence-tightness-and-strip-dichotomy.md).

## The scalar fill cost dominates entropy

At one slope, if g is the total density, fill the cheapest rows first. Let C(g) be the resulting height charge, with piecewise linear slopes 2log j and knots S_j=Σ_(h≤j) φ(h). Then C(g)≥g log g for every g≥0. Since g log g is convex, it suffices to prove this at the knots (and at zero). At a knot this says
```
2 Σ_(h≤j) φ(h) log h ≥ S_j log S_j.
```
The equalities at j=1,2 are immediate. All 1022 endpoints from 3 through 1024 are verified by the integer-interval replay below.

For j≥1024 put g=S_j and let H have mass φ(h)/g at h≤j. Counting ordered coprime pairs in a k by k square, but screening out only common factors 2 and 3, gives
```
2S_k − 1 ≤ k² − floor(k/2)² − floor(k/3)² + floor(k/6)².
```
In particular S_k≤ k²/3+5k/6+1/2 ≤ (7/20)k² for k≥64. Take A=7/20 and R=√(g/A)>64. For 1≤x≤64, Pr(H<x)≤1260/g; for x≥64, Pr(H<x)≤Ax²/g. The log-layer bound E log H ≥ log R − ∫_1^R Pr(H<x) dx/x gives
```
2 E log H − log g ≥ −log A − 1 − 2·1260·log 64/g > 0.
```
Indeed g≥318964, −log A>26/25 and log 64<21/5. Values S_64 and S_1024 and the two rational bounds are also certified below.

## Comparison with the line logarithmic inequality

For a probability density g on the slope line, the strip objective is at least
```
∫ g log g + ∬ g(u)g(v)log|u−v| du dv ≥ −log(2π).
```
The last step is sharp one-dimensional logarithmic HLS, equivalently the circle inequality by stereographic projection (see [Carlen–Loss](https://gdz.sub.uni-goettingen.de/download/pdf/PPN359089402_0002/PPN359089402_0002.pdf#page=95)); the normalized Cauchy density gives the displayed constant. For the finite strip minimizers the centered-interval reduction yields bounded compactly supported g, so all integrals in the argument exist. The pointwise entropy slack is not uniformly positive: there is equality at g=1,2. Thus this comparison alone cannot justify substituting the larger continuum radial charge or claiming the disk is optimal. It does replace the former all-prime numeric lower limit of approximately −2.070.

## Replay

All log bounds below use the positive atanh series with 0≤t≤1/3 after binary range reduction. The discarded tail at 20 terms is less than 1/Q; each evaluated term loses less than one unit at scale Q.

```js
const Q=10n**14n, m=20;
function mantissa(n,d){
 const x=n-d,y=n+d; let xx=x,yy=y,L=0n;
 for(let r=0;r<m;r++){
  L+=2n*Q*xx/((2n*BigInt(r)+1n)*yy);
  xx*=x*x; yy*=y*y;
 }
 return [L,L+BigInt(m)+1n];
}
const l2=mantissa(2n,1n);
function logInt(z){
 let d=1n,k=0n;while(2n*d<=z){d*=2n;k++}
 const [L,U]=mantissa(z,d);return [L+k*l2[0],U+k*l2[1]];
}
function logRat(n,d){
 const a=logInt(n),b=logInt(d);return [a[0]-b[1],a[1]-b[0]];
}
const phi=Array.from({length:1025},(_,i)=>BigInt(i));
for(let p=2;p<=1024;p++)if(phi[p]===BigInt(p))
 for(let j=p;j<=1024;j+=p)phi[j]-=phi[j]/BigInt(p);
let s=0n,t=0n;
for(let j=1;j<=1024;j++){
 s+=phi[j];t+=2n*phi[j]*logInt(BigInt(j))[0];
 if(j>=3&&t<=s*logInt(s)[1])throw new Error("endpoint "+j);
 if(j===64&&s!==1260n)throw new Error("S64");
}
if(s!==318964n||logRat(20n,7n)[0]*25n<=26n*Q||logInt(64n)[1]*5n>=21n*Q)throw new Error("tail");
console.log("Certified 1022 endpoints and tail constants.");
```
