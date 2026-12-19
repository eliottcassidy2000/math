# Sixth-moment all-prime alias at the sharp width ten

The [all-order Pascal obstruction](https://github.com/eliottcassidy2000/math/blob/126130d51ffe390f6622bdefa1ee5fa948845104/research/gilbreath-first-width-all-order-moment-pascal-parity-barrier.md) puts the same minimum width on moments three through six. The **sixth** moment can already be preserved at that minimum by all-prime rows:
```
2, 3, 149, 179, 211, 683, 727, 1289, 3917, 8941  → apex 1
2, 3, 151, 167, 241, 643, 757, 1277, 3919, 8941  → apex 3
```
The first two primes and endpoint are pinned; all signs and parities agree. With gaps indexed from zero, moments 0 through 6 give the common tuple (8939,64370,479746,3632042,27768034,213795050,1655059906). Both rows skip primes, so this is not a Gilbreath counterexample.

The top difference is 2X²(1−X)^6, giving a shifted seventh-difference gap packet. It annihilates all index powers through degree six. The two rows have matching parities, propagated automatically by XOR. The finite check below verifies primality, all signs, and both apices.

### Infinitely many conditional examples on the same ray

To both top rows add 30030t times
```
0, 0, 146, 176, 208, 680, 724, 1286, 3914, 8938
```
for nonnegative integer t. Every signed comparison has nonnegative slope in its prescribed direction, and all ties and apex values are constant. One can check this by subtraction at parameters 0 and 1 along the unscaled direction; the slope is the difference of those comparison values. Since each slope respects the initial sign, successive signed substitutions then hold at all larger parameters. The first two primes stay fixed, and the endpoint is common in each pair. The moment differences stay fixed as well.

There are 15 distinct nonconstant prime forms (seven moving sites in each row and their common terminal site). At primes p≤13, all slopes are multiples of p and none of the intercepts is a multiple of p. At larger p each form forbids at most one residue: the intercept is coprime to the unscaled slope, as certified below. Fifteen classes cannot cover p≥17. So Dickson implies infinitely many prime realizations in the stated ray, still with skipped primes. This extends [Gauss's third-moment admissible ray](https://github.com/eliottcassidy2000/math/blob/449ca768006a91632eecf640adbf0271c10faa56/research/gilbreath-third-gap-moment-sharp-width-ten-all-prime-alias.md) and the [width-six second-moment construction](https://github.com/eliottcassidy2000/math/blob/58573adf700e76ddaae61cbf00f724bd90da41b9/research/heraclitus-gilbreath-prime-two-second-moment-width-six.md). It exhibits the larger finite-difference register, not a new argument for actual consecutive primes.

```js
const A=[2,3,149,179,211,683,727,1289,3917,8941], B=[2,3,151,167,241,643,757,1277,3919,8941];
const V=[0,0,146,176,208,680,724,1286,3914,8938];
function ledger(a){
  let d=[];
  while(a.length>1){
    let b=a.slice(1).map((x,i)=>x-a[i]);d.push(...b);a=b.map(Math.abs);
  }
  return [a[0],d];
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
const moments=a=>Array.from({length:7},(_,k)=>a.slice(1)
  .reduce((s,x,i)=>s+BigInt(x-a[i])*BigInt(i)**BigInt(k),0n)).join();
const [a,s]=ledger(A),[b,t]=ledger(B);
if(a!==1||b!==3||s.some((x,i)=>Math.sign(x)!==Math.sign(t[i]))||
   moments(A)!==moments(B))throw Error("pair");
for(const w of [A,B]){
  for(let j=0;j<w.length;j++){
    for(let d=2;d*d<=w[j];d++)if(w[j]%d===0)throw Error("prime");
    if(j>=2&&gcd(w[j],V[j])!==1)throw Error("ray content");
  }
  const [p,x]=ledger(w),[q,y]=ledger(w.map((v,i)=>v+V[i]));
  if(p!==q||x.some((e,i)=>e===0?y[i]!==0:e*(y[i]-e)<0))throw Error("slope");
}
```
