# The same erased switches give correlated prime-wheel factors

A [two-switch gap bank](https://github.com/eliottcassidy2000/math/commit/687fb11b9ee9e7d04cf153e3f7f6cff29b7959e8) gives exactly the same first-difference row for all four settings. The [one-wheel tree and independence polynomial](https://github.com/eliottcassidy2000/math/commit/f1e1a24a7132818c196c14935c7c18447c980ea7) determine admissibility and its single-prime distribution. A [two-tape singular-series comparison](https://github.com/eliottcassidy2000/math/commit/a4da26e47e4e3a635fdc72d1e897db3a80d0a468) computes individual weights. For the whole erased family, a different question remains: what is the correction when the same hidden switch bits are used at *all* primes rather than resampled for each wheel?

## Joint signed incidence

Represent each event (p,r), “residue r is missing modulo p”, as a partial assignment on the shared switch bits. Omit events ruled out by a fixed label or by a switch whose two options hit r. Otherwise whenever a switch has one option hitting r, force its other option. Thus a collection of missing events is possible exactly when no two partial assignments force conflicting values; then the joint probability under uniform switches is 2^(-u), where u is the size of the **union** of the forced domains. With independent biased switches, multiply the respective forced-bit probabilities on that union. Crucially, a switch used twice with the same requested value is paid for only once.

Write M_p for the number of missing residues. The full joint probability-generating function under fair switches is the sum over all compatible event sets I of

    2^(-size(union of forced domains)) · product_((p,r) in I) (z_p−1).

This follows by expanding the product of 1+(z_p−1) times the missing indicator over the events. At one prime the nonconflicting events have disjoint domains, giving the known single-wheel independence polynomial. Across primes the compatibility graph alone is not enough to recover the probability; the shared domain carries the weight. For one event at each of two primes the covariance is negative if they conflict, zero if their domains are disjoint, and positive if they share a bit compatibly. Higher moments follow by selecting one event per requested prime and summing the same weights.

## Exact correction on the span-54 bank

Take the fixed offsets 0,4,12,16,22,30,46,54 and the pairs (6,10), (36,40). Read settings in order 00,10,01,11, with the first switch varying fastest. All four give first-difference row 12111121. The only differing factors are:

| prime | M_p over the four settings |
|---:|:---|
| 11 | 2,3,2,3 |
| 13 | 4,5,4,4 |
| 17 | 8,8,9,8 |

The three products are to be multiplied **within each common setting**: the resulting four values are 64,120,72,96. Their mean is 88, whereas multiplying the three means gives 2805/32. The true mean singular-series weight is therefore **256/255 times** the product-of-mean approximation. For instance the covariance of M_11 and M_13 is +1/8, while that of M_11 and M_17 is −1/8. All p>54 see the same fixed number of labels with distinct residues in each setting, so the remaining factors cannot change the correction.

The normalization factors in the [standard singular series](https://annals.math.princeton.edu/wp-content/uploads/annals-v170-n2-p10-p.pdf#page=5) are constant across settings, since the number of offsets is fixed. The factor calculation is unconditional. It is not an unconditional statement about the frequencies of consecutive prime blocks. The example exhibits a loss in the transfer from a shared arithmetic clock to independent clocks, even though the difference dynamics already erased the bits.

## Replay

```js
const F=[0,4,12,16,22,30,46,54],S=[[6,10],[36,40]];
const prime=n=>n>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(n))-1)},(_,i)=>i+2).every(k=>n%k);
const choices=Array.from({length:4},(_,m)=>F.concat(S.map((A,i)=>A[(m>>i)&1])));
const missing=(w,p)=>p-new Set(w.map(x=>x%p)).size;
const moduli=Array.from({length:53},(_,i)=>i+2).filter(prime);
if(moduli.filter(p=>new Set(choices.map(w=>missing(w,p))).size>1).join()!=="11,13,17"
 ||choices.some(w=>moduli.some(p=>!missing(w,p))))throw Error("wheel table");
function events(p){
 const E=[];
 for(let r=0;r<p;r++){
  if(F.some(x=>x%p===r)||S.some(A=>A.every(x=>x%p===r)))continue;
  let mask=0,word=0;
  for(const [i,A]of S.entries()){
   if(A[0]%p===r){mask|=1<<i;word|=1<<i}
   if(A[1]%p===r)mask|=1<<i;
  }
  E.push([mask,word]);
 }return E;
}
function moment(P){
 const W=P.map(events);
 function walk(i,m,v){
  if(i===P.length)return 2**(S.length-m.toString(2).replaceAll("0","").length);
  let n=0;
  for(const [a,b]of W[i])if(!((v^b)&m&a))n+=walk(i+1,m|a,v|b);
  return n;
 }
 return walk(0,0,0);
}
const D=[11,13,17];
for(let m=1;m<8;m++){
 const P=D.filter((_,i)=>m>>i&1), brute=choices.reduce((a,w)=>a+P.reduce((b,p)=>b*missing(w,p),1),0);
 if(moment(P)!==brute)throw Error("joint expectation");
}
const J=moment(D),prod=D.reduce((a,p)=>a*moment([p]),1);
if(J*16*255!==prod*256)throw Error("exact correction factor");
const diff=w=>{w=w.slice().sort((a,b)=>a-b);const g=w.slice(1).map((x,i)=>(x-w[i])/2-1);
 return g.slice(1).map((x,i)=>Math.abs(x-g[i])).join("");};
if(choices.some(w=>diff(w)!=="12111121"))throw Error("erasure");

```
