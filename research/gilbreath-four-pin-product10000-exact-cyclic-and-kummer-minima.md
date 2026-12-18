# Product cap 10,000: exact cyclic order 352, exact physical order 354

[Euclid's 415 construction](https://github.com/eliottcassidy2000/abstract-structures/blob/1fcfad54aba17649d41ac68b7f94d13abd4397e2/abstract-concepts/gilbreath-multiface-all-thresholds-moment-dimension.md) reads four excess exponents on (2,3,5,7) with product at most 10,000 and accepts at most one positive exponent. The exact minimum **among cyclic quotients** is 352, with the unique normalized coefficient vector (1,122,192,283). But the minimum order of a **single auxiliary-prime character** is 354: at 352, the coefficient of the pin 2 must be even, since sqrt(2) lies in the cyclotomic field (8 divides 352). No 353 quotient works. One 354 certificate is (3,249,148,104).

This distinguishes algebraic report cost from physical Kummer realization. The even-order [quadratic criterion](https://github.com/eliottcassidy2000/math/blob/645173cd8e90934dd90e3029de60ea9addb4af41/research/gilbreath-signed-shell-even-kummer-exact-obstruction.md) tests subsets of supported pins whose squarefree product has discriminant dividing the report order. There are no such nonempty subsets at 354: its only prime factors are 2,3,59, its 2-adic valuation is one, and none of the odd supported-product discriminants divides 354. Thus the four listed 354 reports are realizable by Chebotarev after calibrating the generator. [Riemann gave an explicit selecting prime, 106,294,873,417](https://github.com/eliottcassidy2000/math/blob/6c8ad241186299fc0a632be7a06a1b0baa8b40b5/research/riemann-gilbreath-four-pin-order354-explicit-selecting-prime.md), for the row (6,28,123,265). No claim is made about optimality over noncyclic multi-prime alphabets. The cyclic search includes nonunit coefficients and does not require factoring through the square margins.

## Exact replay

Enumerate integer powers, not rounded logarithms. Compare every accepted with every rejected vector and normalize each difference to have positive last nonzero coordinate. Split differences by that coordinate; when choosing a coefficient, exactly the differences in its bucket first become testable. Each equation forbids all solutions of one linear congruence in the new coefficient. Scale the first coefficient by a unit to a positive divisor of the modulus, or to zero if it was zero. This normalization is complete: units modulo m map onto units modulo m/g for every g|m, by choosing a lift that avoids the other prime divisors. At 352, the first coefficient being one leaves no further unit freedom. At 354 the four rows below are normalized representatives, not a claim of four distinct orbits.

```js
const primes=[2,3,5,7],good=[],bad=[];
function gen(i,p,x){
  if(i===4){(x.filter(a=>a>0).length<=1?good:bad).push(x);return}
  for(let a=0;p<=10000;a++,p*=primes[i])gen(i+1,p,[...x,a]);
}
gen(0,1,[]);
const bags=Array.from({length:4},()=>new Map());
for(const x of good)for(const y of bad){
  let d=x.map((v,i)=>v-y[i]),k=d.findLastIndex(v=>v);
  if(d[k]<0)d=d.map(v=>-v);
  bags[k].set(d.join(","),d.slice(0,k+1));
}
const D=bags.map(x=>[...x.values()]);
if(String([good.length,bad.length,...D.map(x=>x.length)])!== "31,307,11,136,881,2209")throw Error("domain");
const result={};
for(let m=1;m<=354;m++){
  const maps=D.map((row,k)=>{
    const out=[];
    for(let d=1;d<=Math.max(...row.map(x=>x[k]));d++){
      out[d]=Array.from({length:m},()=>[]);
      for(let j=0;j<m;j++)out[d][j*d%m].push(j);
    }
    return out;
  });
  const w=[],mask=Array.from({length:4},()=>new Int32Array(m)),stamp=[0,0,0,0];
  function walk(k){
    if(k===4){(result[m]??=[]).push(w.slice());return}
    const t=++stamp[k],a=mask[k];
    for(const d of D[k]){
      let z=0;
      for(let j=0;j<k;j++)z-=w[j]*d[j];
      z=(z%m+m)%m;
      for(const j of maps[k][d[k]][z])a[j]=t;
    }
    for(let j=0;j<m;j++)if(a[j]!==t&&(k!==0||!j||m%j===0)){
      w[k]=j;walk(k+1);
    }
  }
  walk(0);
}
if(JSON.stringify(result)!=='{"352":[[1,122,192,283]],"354":[[3,249,148,104],[3,249,266,340],[6,28,123,265],[6,146,123,29]]}')throw Error(JSON.stringify(result));
```

This is a finite exact wheel-phase readout result, not a bound on runs of consecutive primes.
