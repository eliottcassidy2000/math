# Sharp read degrees at the first characteristic wall, r = 8191

On the marked Pell board with three labels 4,9,19, put p=8191. At precision p^p the sharp raw degrees are **1,596,972 with optimal distinct labels** and **1,597,011 with fixed labels**. In formulas these are 195(p−1)−78 and 195(p−1)−39. The old ladder loses exactly **195** degrees at this wall, and the optimal normalized residue of the third label remains 7797. This is a marked polynomial readout, not a descent result or an assertion about precision beyond p^p.

## Two leading coefficients of the first correction

Use the [exact trace compression](https://github.com/eliottcassidy2000/math/blob/38845049c612bc1f682ae52b135f26221f28a088/research/collatz-8191-exact-trace-compression-all-precisions-newton-ledger.md). It suffices to find the minimum trace degree and multiply by 39. The five trace nodes and labels are as in the [finite ladder](https://github.com/eliottcassidy2000/math/blob/main/research/hardy-collatz-8191-higher-precision-three-label-degree-ladder.md). Normalize the first two labels to 0,1; the third label is t (fixed t=3, if the original labels are required). Write H1,H2 for the degree-at-most-four indicator polynomials over Z_p, exactly 0 or 1 at the five distinguished integer disk centers a_i. At precision p^p the reduction of a response of degree below 5p must be the unique order-p Hermite interpolant, namely the reduction of F0=H1^p+t H2^p. Necessity of these jets follows by evaluation at a_i+pz for z=0,...,p−1, a unit Vandermonde in z. Sufficiency follows by expanding the jets with their p powers.

Write a response as F0+p C. To first order in the correction C, its jets through order p−2 are fixed modulo p. For H with H(a_i)=0, the contribution near this center is zero to these orders. If H(a_i)=1, write H(a_i+W)=1+u. For j<p the congruence binomial(p,j)/p ≡ (−1)^(j−1)/j (mod p) for j≥1 gives
`C(a_i+W) = −log(H(a_i+W)) mod (p,W^(p−1))`
for that indicator. The log is just the truncated formal series; its nonconstant coefficients are obtained by integrating H'/H, with all denominators units. F0 is constant with the correct value at each center, so the residual constant is zero. Alternatively, changing target lifts by multiples of p adds constants to the first correction jets. Such constants cannot affect either leading coefficient below.

Set m=p−1 and Q_i(Z)=∏_(j≠i)(Z−a_j). The unique order-m interpolation of the first correction multiplies each local residual by Q_i(a_i+W)^(-m) modulo W^m, shifts back, then multiplies by Q_i(Z)^m and sums. In characteristic p the reciprocal simplifies to Q_i(a_i+W)/Q_i(a_i), because Q_i(a_i+W)^p is constant modulo W^m. This computes the highest two coefficients from just the two highest local terms. Constant changes contribute degree at most 4m+4 < 5m−2. The leading coefficient rows, ordered by the two contrast indicators, at degrees 5m−1 and 5m−2 are (3201,2981) and (2428,1715). This is the first surviving two-row block in the [two-contrast lattice viewpoint](https://github.com/eliottcassidy2000/math/blob/96740a461b1dc9411f3ae80f5e3bb2aac9e16ef8/research/collatz-8191-newton-two-contrast-smith-test.md): fixed t=3 leaves 3953 at the top, and t=7797 cancels the top but leaves 6571 below it.

The lower bounds follow by uniqueness of the first correction at degree less than 5m and because deg(F0)≤4p<5m−2. For the upper bounds, take the interpolated first correction at the corresponding degree. Each later p^e correction, e≥2, interpolates jets of order less than p−e and has degree at most 5(p−e)−1; hence no later digit raises the cap. This proves both exact degrees over the full ring, rather than just over its residue field.

## Exact linear-time replay after fixing the five-node bank

```js
const p=8191,A=[6411,2392,2263,714,4602],L=[0,0,1,1,2],m=p-1;
const md=x=>(x%p+p)%p;
function inv(x){let y=1;for(let e=p-2;e;e>>=1,x=x*x%p)if(e&1)y=y*x%p;return y;}
function mul(a,b){let c=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=md(c[i+j]+a[i]*b[j]);return c;}
function shift(q,a){let f=[0];for(let j=q.length-1;j>=0;j--){f=mul(f,[a,1]);f[0]=md(f[0]+q[j]);}return f.slice(0,q.length);}
const Q=A.map((a,i)=>A.filter((_,j)=>j!==i).reduce((f,b)=>mul(f,[-b,1]),[1]));
const Qloc=Q.map((q,i)=>shift(q,A[i]));
const I=[1,2].map(l=>A.reduce((f,a,i)=>L[i]===l?f.map((x,k)=>md(x+Q[i][k]*inv(Qloc[i][0]))):f,Array(5).fill(0)));
let out=[];
for(let z=0;z<2;z++){
 let totals=[0,0,0];
 for(let i=0;i<5;i++){
  const h=shift(I[z],A[i]);
  if(h[0]!==+(L[i]===z+1))throw Error("indicator");
  if(h[0]===0)continue;
  const jlog=Array(m).fill(0),der=[];
  for(let n=0;n<m-1;n++){
   let d=(n+1)*(h[n+1]??0);
   for(let j=1;j<=Math.min(n,4);j++)d-=h[j]*der[n-j];
   der[n]=md(d); jlog[n+1]=md(-der[n]*inv(n+1));
  }
  const q=Qloc[i], recip=q.map(v=>md(v*inv(q[0])));
  const coeff=n=>md(recip.reduce((s,v,j)=>s+v*jlog[n-j],0));
  // Leading coefficients of Q_i(Z)^m (Z-a_i)^j, j=m-1,m-2
  const c1=md(m*Q[i][3]-(m-1)*A[i]);
  totals[0]=md(totals[0]+coeff(m-1));
  totals[1]=md(totals[1]+coeff(m-2)+c1*coeff(m-1));
 }
 out.push(totals.slice(0,2));
}
const t=md(-out[0][0]*inv(out[1][0]));
if (JSON.stringify(out)!=="[[3201,2428],[2981,1715]]" || t!==7797) throw Error("wall coefficients");
```
