# Joint shift budgets on the 62 surviving six-chunk words

The [three-shift theorem for the global all-nine histogram question](https://github.com/eliottcassidy2000/math/blob/c93fc3173b6db0607f4357fb490020438746bee9/research/gilbreath-six-chunk-global-veto-three-shifts-sharp.md) and the [named-prime erasure banks](https://github.com/eliottcassidy2000/math/blob/875fe32640e96c273eefa29b1fc6647eefdfc71b/research/gilbreath-six-chunk-two-and-three-erasure-exact-banks.md) ask different questions. Here a read consists of checking one common shift, at every selected prime. A prime counts once per starting word, no matter how many selected shifts it hits. Keep the 62 words of the fixed 576-word profile. Then the exact joint scan gives:

| Required distinct veto primes per word | Prime-bank class | Minimum common shifts | Optimal bank-shift pairs |
|---:|---|---:|---:|
|1|all six uncapped three-prime banks|8|4|
|2|size six, least ceiling 31|12|10|
|3|size nine, least ceiling 73|13|1|
|4|size fourteen, least ceiling 149|15|3|

The last three rows restrict the bank to the smallest ceiling at the given minimum size; they do not assert optimality on all uncapped banks. This is a concrete prime-divisor certificate for each fixed start, not a census of all words below 64^6 and not the all-nine histogram coverage test. It does not prove an infinite wall.

The unique 13-shift repair uses primes {11,17,19,29,31,41,53,59,73} and omits exactly {68,152,228}. At three erasures, the shift sets are all shifts except 42 (two compatible prime banks) or all except 152 (one bank). With no erasure all optimal 8-shift sets use {11,17,19}; the three-read all-nine test does not constrain this read model.

## Exact replay

Use E,H, maps, FULL, and the function `find` from the [uncapped erasure bank proof](https://github.com/eliottcassidy2000/math/blob/3db9de8f3e15a4ebe21ecf85860fb61a913fbaeb/research/gilbreath-six-chunk-two-and-three-erasure-exact-banks.md). Each one-shift mask is obtained directly by the literal divisibility tests at the 62 starts. Union selected shift masks separately per prime; only then update the cumulative distinct-prime coverage registers. Enumerate all 2^16 shift subsets for each eligible bank.
```js
const M=[...maps[0]].map(([p,m])=>[p,String(m)]);
const banks=[[[11,17,19],[11,17,23],[11,17,53],[11,17,181],[11,19,47],[11,23,29]],
 find(M,2,6,31,true).hit,find(M,3,9,73,true).hit,find(M,4,14,149,true).hit];
const P=[...new Set(banks.flat(2))];
const masks=new Map(P.map(p=>[p,H.map(h=>E.reduce((u,n,i)=>n+h!==p&&(n+h)%p===0?u|(1n<<BigInt(i)):u,0n))]));
const reports=[];
for(let D=1;D<=4;D++){
 let best=17,hit=[];
 for(const B of banks[D-1]){
  const all=B.map(p=>masks.get(p));
  for(let u=1;u<65536;u++){
   let s=0;for(let z=u;z;z&=z-1)s++;if(s>best)continue;
   const V=Array(D).fill(0n);
   for(const rows of all){
    let c=0n;for(let i=0;i<16;i++)if(u>>i&1)c|=rows[i];
    for(let j=D-1;j>=1;j--)V[j]|=V[j-1]&c;
    V[0]|=c;
   }
   if(V[D-1]!==FULL)continue;
   if(s<best){best=s;hit=[];}
   hit.push([B,H.filter((_,i)=>u>>i&1)]);
  }
 }
 reports.push([best,hit.length]);console.log(D,best,hit);
}
if(JSON.stringify(reports)!=="[[8,4],[12,10],[13,1],[15,3]]")throw Error("joint scan");
```
