# Quartic core: bounds on runs of prime-rich rows

Use the *original* eight offsets D=(0,2,6,8,30,32,36,38) at addresses b+j^4+3j. The [simultaneous-cover wheel](https://github.com/eliottcassidy2000/math/blob/452fb5d48fcaed01bce634019652b8c089512b5f/research/gilbreath-quartic-alias-sharp-checkpoint-waiting-times.md) asks when none survives. For prime runs the relevant threshold may be much higher: at least k distinct offsets must be prime at **each consecutive j**. When all tested values exceed 13, the following are global upper bounds for such runs. They are sharp for the wheel; the last four are also sharp for actual primes.

| k | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Longest run | 1154 | 89 | 14 | 11 | 2 | 2 | 1 | 1 |
| Wheel witness b | 13 | 43 | 13 | 4 | 1 | 1 | 1 | 1 |
| First j | 2308 | 12538 | 58 | 2539 | 19 | 31 | 10 | 415 |

**Actual witnesses.** For b=19, j=1,2 yield starting addresses 23 and 41. Each row contains exactly six primes, as verified by trial division in the replay. For k=7,8 the address 1006301 gives eight primes (trial division). These are runs on quartic addresses, not bounded-gap runs of consecutive primes or a penetration bound for the actual Gilbreath wall.

There is a stronger *named* statement: partition D into opposite pairs (d,d+30) with d in {0,2,6,8}. Even retaining **one** prime per pair cannot hold at two consecutive j, although four unnamed primes have wheel bound 11. Each pair shares a residue mod 5, so all four pairs can survive only if the address is 1 mod 5. The values of j^4+3j in order mod 5 are (0,4,2,0,3); no two cyclic neighbors are equal. This also proves the bound 1 for k≥7, since one lost pair leaves at most six primes. It is sharp for actual primes by the eight-prime address above.

**Proof of the remaining caps.** Mark the full survivor bitmask at each s mod 15015. Cyclically scan j for each b, recording the longest run with popcount at least k. The wrap is computed by joining the suffix and prefix; the all-pass case would be infinite. This certifies bounds for all integers b,j by period, not merely a search over prime sizes.

```js
const result=(()=>{
const W=15015,D=[0,2,6,8,30,32,36,38],P=[3,5,7,11,13];
const m=Array.from({length:W},(_,s)=>D.reduce((a,d,i)=>a|(P.every(p=>(s+d)%p!==0)?1<<i:0),0));
const f=Array.from({length:W},(_,j)=>Number((BigInt(j)**4n+3n*BigInt(j))%BigInt(W)));
const weights=Array.from({length:256},(_,m)=>m.toString(2).replaceAll("0","").length);
const cover=Uint8Array.from(m,x=>weights[x]);const paired=Uint8Array.from(m,x=>(x|(x>>4))&15);
const results=[];
for(const cond of [1,2,3,4,5,6,7,8,"pairs"]){const v=cond==="pairs"?paired:cover;const t=cond==="pairs"?15:cond;
 let max=0, arg=null;
 for(let b=0;b<W;b++){
  let first=0,last=-1,prev=-1;
  for(let j=0;j<W;j++){
   let s=b+f[j];if(s>=W)s-=W;
   if(v[s]>=t){if(prev+1!==j)first=j;prev=j;const n=j-first+1;if(n>max){max=n;arg=[b,first];}}else last=j;
  }
  if(last<0){max=Infinity;arg=[b,0];break}
  if(prev===W-1){let j=0;while(v[(b+f[j])%W]>=t)j++;const n=W-first+j;if(n>max){max=n;arg=[b,first];}}
 }results.push([cond,max,arg]);
}
return results;
})();
if(result.map(row=>row[1]).join()!=="1154,89,14,11,2,2,1,1,1")throw Error("wheel bounds");
const D=[0,2,6,8,30,32,36,38];
const prime=n=>n>=2&&Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).every(d=>n%d);
if([23,41].some(p=>D.filter(d=>prime(p+d)).length<6))throw Error("two-row witness");
if(!D.every(d=>prime(1006301+d)))throw Error("eight primes");
console.log(result);
```

Source mechanism: [shared-port anchor atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/4b5a82594defe853bf3e18e600e403f99c868308/abstract-concepts/frieze-port-anchor-image-and-isotropic-kernel.md). Keep a named support mask when counting choices at distinct ports can erase the one constraint that matters. Here that changes a wheel cap from 11 to 1.
