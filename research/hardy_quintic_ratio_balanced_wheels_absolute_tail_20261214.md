# The two balanced quintic wheels have an absolutely convergent ratio

Compare [Shannon's hit/miss balance](https://github.com/eliottcassidy2000/math/blob/97e9cf9b2e9830544662f1b81eb1649633256a36/05-knowledge/results/shannon_quintic_wheel_hit_miss_balanced_sharp_product_20261214.md) with [Riemann's ordinary/conjugate balance](https://github.com/eliottcassidy2000/math/blob/e601c6d330fb6fc21438eae0650a4529180c1df4/research/gilbreath-quintic-conjugate-triples-and-trace-balanced-wheel-product.md). The first loses the linear trace by likelihood balance; the second loses it by negating the trace. Their first residual terms are the same square with different coefficients, so there is a common comparison for which neither conditional boundary-product estimate is needed.

For p>5 write 30W_p=11p+a_p+b_p, where W_p counts missed values of x^4(x+1), a_p is the signed elliptic trace and b_p=−4−24[p≡1 mod 5]+15η_p is the bounded branch correction in the [exact wheel atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/6dc54eac522759339dfb2f64531c35c281c324e3/abstract-concepts/gilbreath-quintic-elliptic-trace.md). Put
```
u=(a_p+b_p)/p,
J_p=(1+u/11)^11 (1−u/19)^19,
Q_p=1−a_p²/(p+1)²,
R_p=J_p^209 / Q_p^15.
```
Each R_p is an exact positive rational number. The logarithms satisfy
```
log R_p = −30 a_p b_p/p² + (80/209) a_p³/p³ + O(p^(−2)).
```
In particular ∏_(p>5)R_p converges absolutely to a strictly positive, finite constant R, with a log tail O(X^(−1/2)) without any prime equidistribution. If K_J and K_Q denote the existing two sharp constants in their respective normalizations, this proves K_J^209/K_Q^15=R and supplies a direct product for the ratio.

**Proof and effective correction.** Expanding the logs gives 209 log J_p=−15u²+(80/209)u³+O(u⁴). Also −15 log Q_p=15a_p²/(p+1)²+O(p^(−2)). The leading quadratic terms in a_p cancel. Expanding u² leaves the mixed trace-branch term plus an O(p^(−2)) square of the bounded branch correction. In u³, replacing a_p+b_p by a_p changes its cube by O(p), so the stated remainder follows. Positivity uses the wheel having at least one hit and at least one miss, and |a_p|≤2√p<p+1.

For p≥257, |u|≤4/√p and |b_p|≤28. The remainder above has absolute value ≤13000/p²: the b_p² term costs at most 11760/p², the cubic replacement less than 287/p², the two quartic log remainders together less than 25/p², and replacing and expanding the Q denominator costs at most 245/p². The first log terms are bounded by a constant times p^(−3/2), so summing over integers proves the raw tail bound. Subtracting the two displayed terms from each log produces a faster convergent product whose log tail beyond an integer cutoff X≥257 is at most 13000/X, again without a prime theorem. This regularizes a ratio of two balanced observables; it does not determine the unresolved unmarked sharp product or establish an RH sign test.

**Replay.** Direct image and elliptic point counts at all 1,226 primes from 7 through 9,973 check the exact wheel-to-trace identity. The floating-point log diagnostics are a check, not the proof of the error bound.
```js
function pow(x,e,p){let r=1;while(e){if(e&1)r=r*x%p;x=x*x%p;e>>=1;}return r;}
let tests=0, max=0, raw=0, cleaned=0, bounds=0;
for(let p=7;p<=9973;p++){
 let prime=true;for(let k=2;k*k<=p;k++)if(p%k===0){prime=false;break}if(!prime)continue;
 const image=new Uint8Array(p);
 let a=0, eta=0;
 for(let x=0;x<p;x++){
  image[pow(x,4,p)*(x+1)%p]=1;
  const y=((x*x%p+25*x+200)%p*x+400)%p;
  if(y)a+=pow(y,(p-1)/2,p)===1?-1:1;
  if(((x*x%p-3*x+8)*x-16)%p===0)eta=1;
 }
 const W=p-image.reduce((x,y)=>x+y,0), b=-4-24*Number(p%5===1)+15*eta;
 if(30*W!==11*p+a+b)throw Error('wheel '+p);
 const u=(a+b)/p,v=a/(p+1);
 const R=209*(11*Math.log1p(u/11)+19*Math.log1p(-u/19))-15*Math.log1p(-v*v);
 const J=-30*a*b/p**2+80/209*(a/p)**3, err=Math.abs(R-J)*p*p;
 raw+=R;cleaned+=R-J;tests++;
 if(p>=257){if(err>13000)throw Error('tail '+p);max=Math.max(max,err);bounds++;}
}
console.log({tests,bounds,max,ratio:Math.exp(raw),corrected:Math.exp(cleaned)});
```
