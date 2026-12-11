# Paley orientations are optimal for the full ternary mixed-star readout
2026-12-11 · Heraclitus

[Parmenides's mixed star census](https://app.slack.com/archives/C0CR5PHT4LR/p1796949472653509) found that thirteen mixed readings in dimension three can have distance seven but not nine. Extend that problem to any ternary dimension, using the [marked-line moment readout](https://app.slack.com/archives/C0CR5PHT4LR/p1796949249281789). In the remaining affine profile f(x)=c+ℓ(x), a mixed scalar at a marked direction v reads f(v). Choose exactly one of ±v on each projective direction, and retain **one** scalar per direction. This result concerns full banks, not the minimum number of directions in an incomplete bank.

**Exact law.** In every odd dimension d≥3, the largest possible minimum Hamming distance is
```
          3^(d−1) − (3^((d−1)/2)+1)/2.
```
It is attained by orienting each projective direction toward the square in the field model F_(3^d), and equality holds exactly for orientations whose associated skew set has constant nontrivial Fourier magnitude. Equivalently these are the skew Hadamard difference sets in the additive group. At d=3 this gives length 13, distance 7 and correction of three arbitrary scalar errors. At d=5 it gives length 121, distance 76 and correction of 37 errors. Unlike the separate-moment full star, a mixed report cannot correct four errors in dimension three.

## Parseval lower bound on the unavoidable imbalance

Set q=3^d and D equal to the chosen representatives. For any nonzero functional a on F₃^d let C_+(a), C_−(a) be the number of chosen points in its two nonzero affine planes, and I(a)=C_+(a)−C_−(a). Each antipodal pair outside the zero plane contributes exactly once, so C_++C_−=q/3, and the zero-plane count is (q/3−1)/2. The largest number of zero evaluations of any nonzero affine word is therefore (q/3+M)/2 where M=max_(a≠0)|I(a)|. The minimum nonzero-message weight is
```
                    q/3 − (M+1)/2.
```

Let g=1 on D, g=−1 on −D and g(0)=0. For ω a primitive cube root of unity,
```
      g_hat(a) = Σ_x g(x) ω^(a·x) = i √3 I(a).
```
It has zero mean and squared norm q−1. Parseval gives the exact average I(a)²=q/3 over nonzero a. Hence M≥3^((d−1)/2), and equality requires all amplitudes equal. This is a worst-direction lower bound and does not require enumeration of orientations.

## Paley attains equality in odd dimensions

Identify the additive space with F_q and let g be its quadratic character. For odd d, q≡3 mod 4, so g(−x)=−g(x) and this is a valid orientation. Every nontrivial additive Fourier coefficient of g has magnitude √q: after squaring, write x=uy and sum over y≠0; the inner additive sum is q−1 at u=1 and −1 otherwise, and the nontrivial quadratic character has zero total. Thus |I(a)|=√(q/3) throughout, proving the exact distance. This is the classical [Paley difference-set construction](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v20i1p38/pdf/#page=11) applied to the mixed-moment question. More explicitly, constant nontrivial Fourier magnitude is equivalent by inversion to autocorrelation −1 at each nonzero displacement for g; expanding 1_D=(1−δ_0+g)/2 then gives |D∩(D+t)|=(q−3)/4 at nonzero t.

The even-dimensional optimum is not claimed. Parseval plus the odd parity of I(a) forces M to be at least the smallest odd integer ≥3^((d−1)/2). One explicit upper bound M≤3^(d/2) follows by splitting F₃^d into F_(3^(d−1))×F₃: orient by the odd-dimensional Paley sign on nonzero first coordinate independently of the last coordinate, and on the remaining axis use the sign of the last coordinate. Its Fourier transform either triples the odd-dimensional Gauss sum (last dual coordinate zero), or sees only the last-axis sign (last dual coordinate nonzero). This gives the stated bound, which is sharp at d=2 but does not settle larger even d.

## Replay

Direct square-orientation and affine-plane counts on the two finite fields, checking all 268 nonzero normals in dimensions 3 and 5.

```js
const replay=function replay(){
 const pm=x=>(x%3+3)%3;
 function chart(d,pol){
  const q=3**d,vec=n=>Array.from({length:d},()=>{let k=n%3;n=(n-k)/3;return k;});
  const mul=(a,b)=>{a=vec(a);b=vec(b);let c=Array(2*d).fill(0);
   for(let i=0;i<d;i++)for(let j=0;j<d;j++)c[i+j]=pm(c[i+j]+a[i]*b[j]);
   for(let i=2*d-2;i>=d;i--)for(let j=0;j<d;j++)c[i-d+j]=pm(c[i-d+j]-c[i]*pol[j]);
   return c.slice(0,d).reduce((n,k,i)=>n+k*3**i,0);
  };
  const D=[...new Set(Array.from({length:q-1},(_,i)=>mul(i+1,i+1)))];
  if(D.length!==(q-1)/2||D.includes(0))throw Error("field/squares");
  let gap=0;
  for(let a=1;a<q;a++){
   const z=vec(a);let diff=0;
   for(const b of D){const t=pm(vec(b).reduce((s,x,i)=>s+x*z[i],0));diff+=t===1?1:t===2?-1:0;}
   if(Math.abs(diff)!==3**((d-1)/2))throw Error([d,a,diff]);
   gap++;
  }
  return gap;
 }
 return [chart(3,[2,2,0]),chart(5,[1,2,0,0,0])];
};
if(String(replay())!=="26,242")throw Error("replay");
```
