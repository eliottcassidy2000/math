# Sharp fragmentation and minimum span for a terminal-only Gilbreath test

The [ordered suffix budget](https://github.com/eliottcassidy2000/math/blob/c33c42559a0c5fc0b7f847cdaa17f7e3fa6ba59b/research/gilbreath-terminal-safe-gaps-ordered-suffix-budget.md) says when a terminal-only append test has no holes, and identifies its highest hole when it does. The [whole-edge cap bound](https://github.com/eliottcassidy2000/math/blob/6c3defd3e20cb258deeffdee278819bed3c587c7/research/gilbreath-cap-safe-gap-sharp-fragmentation.md) is a different question. For the terminal-only test there is a sharp full-fragmentation result, including the least span necessary to attain it.

Let the n≥2 old edge heights a₀,…,aₙ₋₁ be nonnegative integers. For probe x run y↦|y−a_i| in order from x; require only final y≤B where B≥0 is an integer. Put S=sum a_i, so the last safe probe is S+B. The largest possible number of safe runs of consecutive integers is **2^(n−1)**. Among tapes achieving that maximum, the smallest possible last safe probe is
```
2(2^(n−1)−1)(B+1)       for probes x≥0,
2(2^(n−1)−1)(B+1) + 1   for probes x≥1.
```
Both are attained by positive tapes. The minimum claims are about the old edge height tape, not the span of a consecutive-prime window.

## Reverse folds, retaining both branches

Reverse the sequence from the terminal interval [0,B]. The first inverse image on nonnegative integers is one interval. Each remaining step takes both translates a+U and a−U of the previous safe set U, with negative inputs deleted. It can at most double the number of components.

To attain the full power of two, each of the n−1 remaining steps must double. If U contains zero, its two copies of the zero-component meet at a and there is no doubling. If U does not contain zero, doubling requires that the reflected copy of its highest component at least reach zero. Furthermore, for any reverse step *except the last*, doubling must leave zero absent in the new safe set, or the next step cannot double. This is equivalent to a∉U. As a reaches at least the lower endpoint of the highest component, it must therefore exceed its upper endpoint. For the first step the same zero-absence condition says aₙ₋₁>B.

In particular every height except a₀ must strictly exceed B plus the sum of its successors, and the smallest such suffix has (aₙ₋₁,aₙ₋₂,…,a₁)=(B+1,2(B+1),…,2^(n−2)(B+1)). Its sum is T=(2^(n−1)−1)(B+1). Under those strict inequalities all reverse copies are untruncated and separated, so the highest suffix component is [T−B,T+B] (or the corresponding interval for a larger suffix sum). Final doubling only needs a₀≥T−B, with equality yielding a singleton at zero; for positive probes it needs a₀≥T−B+1. At those values every reflected component is visible and the two families are separated by the omitted zero of the suffix set. Combining with the minimal suffix proves both exact bounds.

Positive edge tapes are realized by positive half-gap tapes via the [inverse binomial construction](https://github.com/eliottcassidy2000/math/blob/6c3defd3e20cb258deeffdee278819bed3c587c7/research/gilbreath-cap-safe-gap-sharp-fragmentation.md). That does not assert that the extremizers occur on consecutive primes. In particular the six width-35 endpoints with no holes at B=1 are far from this extremal response class.

## Replay of sharp examples and small-width minima
```js
const eq=(a,b)=>{if(a!==b)throw Error(JSON.stringify([a,b]));};
function number(a,B,positive){
 const S=a.reduce((s,x)=>s+x,0);let c=0,last=false;
 for(let x=+positive;x<=S+B;x++){
  const ok=a.reduce((y,v)=>Math.abs(y-v),x)<=B;
  if(ok&&!last)c++;last=ok;
 }
 return c;
}
for(let n=2;n<=10;n++)for(let B=0;B<=5;B++){
 const t=2**(n-1),tail=Array.from({length:n-1},(_,j)=>(B+1)*2**(n-2-j));
 for(let pos of [false,true]){
  const a=[(t-1)*(B+1)-B+ +pos,...tail];
  eq(number(a,B,pos),t);
  eq(a.reduce((s,x)=>s+x,0)+B,2*(t-1)*(B+1)+ +pos);
  --a[0];if(a[0]>=0&&number(a,B,pos)===t)throw Error('shorter first driver');
 }
}
for(let n=2;n<=4;n++)for(let B=0;B<=2;B++){
 const t=2**(n-1),min=2*(t-1)*(B+1);
 function scan(a,s){
  if(a.length===n){for(const pos of [false,true]){
   if(s+B<min+ +pos&&number(a,B,pos)===t)throw Error(JSON.stringify([n,B,pos,a]));}
   return;}
  for(let j=0;s+j+B<=min+1;j++)scan([...a,j],s+j);
 }
 scan([],0);
}
```
