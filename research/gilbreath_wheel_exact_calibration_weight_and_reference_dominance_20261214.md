# One reference row prices every exact calibration of a bounded wheel bank

For the canonical [bounded multi-hole square probe bank](https://github.com/eliottcassidy2000/abstract-structures/blob/b7ea94aabdfb2e0790fe4622abc5b3bfb0359fa9/cards/marked-ray-escape/gilbreath-bounded-wheel-inverse-noise.md), the empty-category inverse row is not just largest in total absolute norm. **It dominates every other inverse row separately in every measurement column.** Consequently, with any subset of the readings calibrated exactly and all others having independently bounded error, the exact worst-case recovery amplification is the sum of the empty row's absolute weights at just the uncalibrated readings. This holds for every rank band and for tensor products of different prime clocks.

## Proof of columnwise dominance

Use the notation h,l,b of the atlas, with 1≤l≤b≤h−1. The active coefficients of the inverse in column C are 0 or ±1. The empty-row coefficient has magnitude binom(|C|−1,l−1)≥1, so only the reference column y_0 requires proof. Write N=h−l and s=b−l. An active inverse row indexed by a set of size k has a reference coefficient of magnitude binom(h−k−1,b−k) by the alternating binomial partial sum. Its largest value is binom(N−1,s) at k=l.

The empty-row reference coefficient is
```
r = 1 − Σ_{j=0}^s (−1)^j binom(h,l+j) binom(l+j−1,l−1).
```
Using binom(h,l+j)binom(l+j−1,l−1)=binom(h,l)binom(N,j)l/(l+j), write r as binom(h,l)l times the integral against t^(l−1) on [0,1] of the Taylor remainder for (1−t)^N at order s. The full integral gives 1 by the beta integral. The remainder has fixed sign (−1)^(s+1); its absolute value is
```
N binom(N−1,s) ∫_0^t (t−u)^s (1−u)^(N−s−1) du
    ≥ binom(N−1,s) t^N.
```
The inequality uses 1−u≥t−u. Therefore |r|≥binom(h−1,l−1)binom(N−1,s), proving the required dominance. If l>b the rank-one bank is trivial.

## Exact calibration and minimax guarantee

For an exact-reading set E, restrict the inverse to columns outside E. The empty row stays dominant, so its remaining weight sum is precisely the sup-norm noise factor. The sign pattern that attains it can be used for two opposite perturbations of a common baseline observation, agreeing on E. Taking a sufficiently large constant true histogram before perturbing keeps both compatible histograms nonnegative. The perturbed observations cannot be distinguished at unit error, and force the same minimax lower bound; the inverse attains it. Perturbations at integer noise radius are integral because the inverse is integral. This argument uses arbitrary nonnegative histograms; physical support or known size limits could remove some adversaries.

The all-empty row of a tensor product inherits pointwise dominance. Its weight on a measurement is the product of the local empty-row weights. With a fixed budget of exact calibrations, choose measurements in decreasing order of these weights. In particular exact proper marginals give every probe having an empty coordinate: an empty-coordinate probe sums out that prime place. The remaining amplification is then the product over prime places of
```
Σ_{k=l}^b binom(h,k)binom(k−1,l−1).
```
For q identical single-rank bands with n=binom(h,l)≥2 active labels, a reading with j empty coordinates has weight (n−1)^j, and there are binom(q,j)n^(q−j) such readings. No calibration costs (2n−1)^q; knowing just the total cuts off (n−1)^q; knowing all proper marginals leaves n^q. For h=4,l=b=2 and q=2 these are **121, 96, and 36**, respectively. Exact marginals reduce the noise but cannot remove the genuinely joint error.

This is a different question from the [integral divisor inverse for coincidence classes](https://github.com/eliottcassidy2000/abstract-structures/blob/19b3891a4c1dda5128ec3469dcb0910c3a76acfe/cards/marked-ray-escape/gilbreath-wheel-pair-energy-divisor-inverse.md): here the complete category histogram is recovered, and calibration changes the error model, not the alphabet. It does not bound errors or divisibility runs on actual prime tapes.

## Exact checks
```js
const pc=x=>{let n=0;while(x){x&=x-1;n++}return n};
function local(h,l,b){
 const D=[-1,...Array.from({length:1<<h},(_,i)=>i).filter(i=>pc(i)>=l&&pc(i)<=b)];
 const I=D.map(()=>D.map(()=>0));
 I[0][0]=1;
 for(let i=1;i<D.length;i++)for(let j=1;j<D.length;j++)if((D[i]&D[j])===D[i]){
  const s=(pc(D[j])-pc(D[i]))%2?-1:1;I[i][j]=-s;I[i][0]+=s;
 }
 for(let j=0;j<D.length;j++)for(let i=1;i<D.length;i++)I[0][j]-=I[i][j];
 for(let i=0;i<D.length;i++)for(let j=0;j<D.length;j++){
  const a=D.reduce((z,v,k)=>z+I[i][k]*(k===0||j===0||((v&D[j])!==v)?1:0),0);
  if(a!==Number(i===j))throw Error("inverse");
 }
 return I;
}
function tensor(A,B){return A.flatMap(a=>B.map(b=>a.flatMap(x=>b.map(y=>x*y))))}
let tests=0;
for(let h=2;h<=7;h++)for(let l=1;l<h;l++)for(let b=l;b<h;b++){
 const A=local(h,l,b),c=A[0].slice(1).reduce((z,v)=>z+Math.abs(v),0);
 if(Math.max(...A.map(a=>a.slice(1).reduce((z,v)=>z+Math.abs(v),0)))!==c)throw Error("margin");
 for(const row of A)for(let j=0;j<row.length;j++)if(Math.abs(row[j])>Math.abs(A[0][j]))throw Error("columnwise");
 tests++;
}
for(let n=2;n<=6;n++)for(let m=2;m<=6;m++){
 const I=tensor(local(n,1,1),local(m,1,1)), weights=I[0].map(Math.abs).sort((a,b)=>b-a);
 for(let i=0;i<3;i++){
  const anchors=Array(I.length).fill(false).map((_,j)=>((7*j+3*i)%11)<3+i);
  const norm=Math.max(...I.map(a=>a.reduce((z,v,j)=>z+(anchors[j]?0:Math.abs(v)),0)));
  if(norm!==I[0].reduce((z,v,j)=>z+(anchors[j]?0:Math.abs(v)),0))throw Error("dominance");
  const k=anchors.filter(Boolean).length;
  const order=I[0].map((v,i)=>[Math.abs(v),i]).sort((a,b)=>b[0]-a[0]).slice(0,k).map(a=>a[1]);
  const ideal=Math.max(...I.map(a=>a.reduce((z,v,j)=>z+(order.includes(j)?0:Math.abs(v)),0)));
  if(ideal!==weights.slice(k).reduce((z,v)=>z+v,0)||ideal>norm)throw Error("budget");
  tests++;
 }
}
console.log(tests);
```
