# The exact six-chunk initial-wheel veto is 2083 for the forward cap-42 pair

For the 16 offsets (0,2,42,54,68,80,120,144,150,152,194,200,222,228,270,294), no start below 64^6 has all sixteen sites prime, even with no digit or histogram restrictions. Exactly one such start survives all prime divisibility tests through 2081: **61,127,878,169**. Its offset 222 is **2083 × 29,346,077**. Thus 2083 is the exact initial-prime cutoff for this length and orientation. Direct trial division handles starts at most 2083, including the exceptional possibility that a marked value equals a sieving prime.

This prices the finite wheel certificate, not how far the pattern can be excluded: [Weil's much longer scan](https://github.com/eliottcassidy2000/math/blob/b0918e33b10f18bc0ebde9056340327b13f8acfb/research/weil-gilbreath-cap42-spacing150-unrestricted-scan-1e13.md) works through 10 trillion using trial division rather than insisting on an initial-prime wheel. The [cap-89 composite-guard certificate](https://github.com/eliottcassidy2000/math/blob/be1c096b64aeef86250494978f0f9071c2866e32/research/littlewood-gilbreath-cap42-spacing150-exact-guard-ceiling-89.md) is a different quantifier: it exhibits one progression that protects all marks and rules out intervening primes.

## Replay
```js
const H=[0,2,42,54,68,80,120,144,150,152,194,200,222,228,270,294],max=64**6;
function prime(n){if(n<2)return false;for(let p=2;p*p<=n;p++)if(n%p===0)return false;return true;}
const R=Array.from({length:4095},(_,x)=>x).filter(r=>[3,5,7,13].every(p=>H.every(h=>(r+h)%p)));
const P=Array.from({length:2082},(_,i)=>i+2).filter(p=>p>7&&p!==13&&prime(p));
const Q=P.map(p=>Uint8Array.from({length:p},(_,i)=>H.every(h=>(i+h)%p!==0)));
const stats=P.map(()=>0),prev=[],step=8190*11*17;
for(const r of R)for(let k=0;k<187;k++){
 const a=r+(r%2?0:4095)+8190*k;
 if(!Q[0][a%11]||!Q[1][a%17])continue;
 for(let n=a;n<max;n+=step){
  stats[0]++;stats[1]++;
  for(let i=2;i<P.length&&Q[i][n%P[i]];i++){
   stats[i]++;if(i===P.length-2)prev.push(n);
  }
 }
}
if(P.at(-1)!==2083||P.at(-2)!==2081||String(prev)!=="61127878169"||
 stats[P.indexOf(23)]!==582179||stats.at(-1)!==0||(prev[0]+222)/2083!==29346077)throw Error("high census");
for(let n=0;n<=2083;n++)if(H.every(h=>prime(n+h)))throw Error("low witness");
```
