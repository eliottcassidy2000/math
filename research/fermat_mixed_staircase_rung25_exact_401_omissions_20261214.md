# The mixed Fermat omission staircase is exact at rung 25

**Exact.** With all raw small-prime slots kept, the mixed-prime quotient of the 64 large-prime phase rows tolerates **68,338 wrong replies after omitting exactly 401 large slots**, including constant slot zero. No bank at this budget can omit 402. All twelve mandatory large slots are retained. The [construction through rung 24 and exclusion from rung 26](https://github.com/eliottcassidy2000/math/commit/d7823e5d0cd562e958239a2cb0f4ab3432c6a9c6) left only rung 25 unresolved. This closes that gap: the cut upper bound is attained through rung 25 and first breaks at 26. This concerns the mixed quotient, not full local phase recovery or primality.

## Close the boundary using interleaved short packets

A 400-cut saturation at lag 28 must spend 125 deletions on every critical edge: each nonzero slot cuts at least 20 of the 64 critical edges and the total budget is 8000. Those critical pairs have quotient labels that differ and can share their small-prime phase. Including the constant slot zero gives at most 401 omissions, by the same [critical-cycle bound](https://github.com/eliottcassidy2000/math/commit/5e8a5952f4f53e0a2a94cacc4b368a20da69acf2).

Use size-eight rotation packets: for a representative k omit its eight shifts by multiplication by 4⁸=65536 modulo 274177. Fifty such packets give 400 physical slots. Their exact identities are below. The earlier recipe of six complete size-64 rotation orbits plus two complementary size-eight packets is not required: allowing all fifty short-packet decisions jointly produces a witness. For discovery, one binary decision per packet and one row per named edge load modulo eight gave the bank. The replay contains no solver; it verifies the explicit deletion set.

| Cyclic lag | Full distance at 274177 | Maximum removed separations | Remaining minimum |
|---:|---:|---:|---:|
| 4 | 137056 | 207 | 136849 |
| 8 | 136848 | 170 | 136678 |
| 12 | 136892 | 215 | 136677 |
| 16 | 137060 | 224 | 136836 |
| 20 | 137034 | 207 | 136827 |
| 24 | 137412 | 216 | 137196 |
| 28 | 136802 | 125 | 136677 |
| 32 | 137176 | 202 | 136974 |

Every other lag joins different CRT residues and gains at least 1211 from the full small prime, by the [full-bank distance proof](https://github.com/eliottcassidy2000/math/commit/7d9b0a379e05561316b0bd2c5a5a0301cd48f39f). Even before applying exact omission loads, (136722+1211−400>136677). Thus the only tight lags are 12 and 28, and 136677=2·68338+1 suffices for unique quotient decoding.

## Exact replay

```js
const reps=[257,597,1028,1070,1724,2388,3641,4070,4112,4153,4280,4961,5187,8385,8906,9552,11206,11701,12771,13435,13735,13837,14564,16448,16612,17120,17163,25529,27584,27862,30387,31181,31203,37833,38208,41153,41605,46804,47307,52273,53963,54202,55025,55205,55348,57869,63037,67304,68480,76345];
const p=274177,old=new Set([230600,211838,113579,173483,50230,213198,267043,42555,155399,94949,133547,135026]);
const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
const R=Uint8Array.from(sq,(_,x)=>sq[((2+x)*(2+x)-2+p)%p]);
const C=Array.from({length:64},(_,j)=>{let c=2**19%p;while(j--)c=c*4%p;return c;});
const holes=[0];
for(let k of reps){
 let x=k;
 for(let t=0;t<8;t++){holes.push(x);x=x*65536%p;}
 if(x!==k)throw Error("packet");
}
if(holes.length!==401||new Set(holes).size!==401||holes.some(k=>old.has(k)))throw Error("slots");
const W=holes.map(k=>C.map(c=>R[c*k%p]));
let md=Infinity,vec=[];
for(let h=1,q=4;h<=32;h++,q=q*4%p){
 let d=0;for(let i=0,j=0;i<p;i++,j=(j+q)%p)d+=R[i]^R[j];
 const losses=C.map((_,i)=>W.reduce((s,b)=>s+(b[i]^b[(i+h)%64]),0));
 const m=Math.max(...losses);if(h%4===0)vec.push([h,d,m,d-m]);
 md=Math.min(md,d-m+(h%4?1211:0));
 if(h===28&&!losses.every(x=>x===125))throw Error("critical load");
}
if(md!==136677||String(vec.map(x=>x[2]))!=="207,170,215,224,207,216,125,202")throw Error("distance");
console.log({holes:holes.length,md,vec});

```
