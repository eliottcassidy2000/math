# Three early offsets reject all 24 residual prime-core candidates

On the **published residual starts**, after their original small-prime sieves, a single bank of three required offsets suffices for all three audited runs: test **6, 2, 14** in that order. Base-2 strong probable-prime tests find a compositeness witness on **19, 4, 1** candidates respectively. All three offsets lie in the first window's first four required sites. The bank is sharp even if permitted to choose any two offsets common to the residual core classes, or to choose the second offset after a first pass (there is only one nonrejecting outcome). This is a *terminal* audit of fixed survivor lists. Removing a required site from the original sieve could create new starts.

## Where the last witnesses sit

| Existing sweep | Residual start/core pairs | Largest offset needed when reading sites in order |
|---|---:|---:|
| Two free terminal half-gaps per window, through 10^15, sieve cap 1000 | 11 | 14 |
| Two free terminal half-gaps per window, through 10^16, sieve cap 3000 | 6 | 2 |
| One free terminal half-gap per window, through 10^17, sieve cap 3000 | 7 | 6 |

Inputs: [through 10^15](https://github.com/eliottcassidy2000/math/blob/15d2d7debba9838fd569f733026ea216814b5ce2/research/gilbreath-five-shared-cores-two-terminal-gaps-free.md), [through 10^16](https://github.com/eliottcassidy2000/math/blob/a76be34d9cfc18f781bea4424b2ac8f4763a8ff6/research/ramanujan-gilbreath-five-two-free-tail-cores-through-1e16.md), [through 10^17](https://github.com/eliottcassidy2000/math/blob/7ac003023a3425889c95d08a5c4eb23afa48d028/research/ramanujan-gilbreath-five-two-free-tail-cores-through-1e16.md#larger-bound-with-one-free-terminal-gap). Within every surviving row, an early read is genuine even if the published factor was later. For example the earlier survivor 768803923863887 passes offsets 0, 2 and 6 as primes; it first fails at 14. Thus the earliest *common physical prefix* must reach offset 14. For the two cap-3000 cohorts only, the two-site bank {2,6} suffices, as the independent check suggested. At the mixed cap, it fails on that earlier survivor.

The replay is deliberately split by proof burden. A single failed base-2 test proves compositeness without factoring or a deterministic primality assumption. Showing no two sites suffice uses exact primality for integers below 2^64, by the fixed-base test described by [Forišek and Jančina](https://ceur-ws.org/Vol-1326/020-Forisek.pdf#page=3). Only offsets that remain required in the common row bank are contenders; an off-core composite does not reject a row.

```js
const runs=[[[[0,2,6,14,30,62,66,74,90,212,216,224,480,482,486,494,510,632,636,644,660,692,696,704],[0,2,6,14,30,152,156,164,180,212,216,224,510,512,516,524,540,572,576,584,600,722,726,734],[0,2,6,14,30,62,156,164,180,212,216,224,240,272,930,932,936,944,960,992,996,1004,1020,1052,1146,1154,1170,1202],[0,2,6,14,30,62,156,164,180,212,216,224,240,272,990,992,996,1004,1020,1052,1056,1064,1080,1112,1206,1214,1230,1262],[0,2,6,14,30,62,66,74,90,122,486,494,510,542,690,692,696,704,720,752,1116,1124,1140,1172,1176,1184,1200,1232]],[["916958836459577","768803923863887","916303659667307","450909556756427"],["665088198507827","40981089762707","740937599535227","303392822425787","642987281960117","699778805709077","163228539106727"],[],[],[]]],[[[0,2,6,14,30,62,66,74,90,212,216,224,480,482,486,494,510,632,636,644,660,692,696,704],[0,2,6,14,30,152,156,164,180,212,216,224,510,512,516,524,540,572,576,584,600,722,726,734],[0,2,6,14,30,62,156,164,180,212,216,224,240,272,930,932,936,944,960,992,996,1004,1020,1052,1146,1154,1170,1202],[0,2,6,14,30,62,156,164,180,212,216,224,240,272,990,992,996,1004,1020,1052,1056,1064,1080,1112,1206,1214,1230,1262],[0,2,6,14,30,62,66,74,90,122,486,494,510,542,690,692,696,704,720,752,1116,1124,1140,1172,1176,1184,1200,1232]],[["5020605878153777"],["2641277331355757","2535676883592947","8617307625469637","6812667219180917","9963344029371827"],[],[],[]]],[[[0,2,6,14,30,62,66,74,90,212,216,224,240,480,482,486,494,510,632,636,644,660,692,696,704,720],[0,2,6,14,30,152,156,164,180,212,216,224,240,510,512,516,524,540,572,576,584,600,722,726,734,750],[0,2,6,14,30,62,156,164,180,212,216,224,240,272,276,930,932,936,944,960,992,996,1004,1020,1052,1146,1154,1170,1202,1206],[0,2,6,14,30,62,156,164,180,212,216,224,240,272,276,990,992,996,1004,1020,1052,1056,1064,1080,1112,1206,1214,1230,1262,1266],[0,2,6,14,30,62,66,74,90,122,486,494,510,542,546,690,692,696,704,720,752,1116,1124,1140,1172,1176,1184,1200,1232,1236]],[["27215125354783277"],["10978028437088807","82523573008349567","28367362000050167","53608424047161077","17797793033203277","34696041785718407"],[],[],[]]]];
function pow(a,d,n){let z=1n;for(;d;d>>=1n){if(d&1n)z=z*a%n;a=a*a%n}return z}
function prime(n){if(n<2n)return false;for(const p of [2n,3n,5n,7n,11n,13n,17n])if(n%p===0n)return n===p;
 let d=n-1n,s=0;while((d&1n)===0n){s++;d>>=1n;}
 for(let a of [2n,325n,9375n,28178n,450775n,9780504n,1795265022n]){
  a%=n;if(!a)continue;let z=pow(a,d,n);if(z===1n||z===n-1n)continue;
  let ok=false;for(let j=1;j<s;j++){z=z*z%n;if(z===n-1n){ok=true;break}}
  if(!ok)return false;
 }return true;}

const rows=runs.flatMap(([O,V])=>V.flatMap((L,i)=>L.map(s=>({s:BigInt(s),O:O[i]}))));
const common=rows[0].O.filter(x=>rows.every(r=>r.O.includes(x)));
const fail=(r,x)=>!prime(r.s+BigInt(x));
const bank=[6,2,14], counts=[0,0,0];
function base2(n){let d=n-1n;while((d&1n)===0n)d>>=1n;
 let z=pow(2n,d,n);if(z===1n)return true;
 for(;d<n-1n;d*=2n){if(z===n-1n)return true;z=z*z%n;}return false;}
for(const r of rows){const i=bank.findIndex(x=>!base2(r.s+BigInt(x)));if(i<0)throw Error("witness");counts[i]++;}
if(String(counts)!=="19,4,1")throw Error("first failure");
for(const x of common)for(const y of common)if(rows.every(r=>fail(r,x)||fail(r,y)))throw Error("two-site bank");
if(!rows.some(r=>r.s===768803923863887n&&[0,2,6].every(x=>!fail(r,x))&&fail(r,14)))throw Error("prefix bound");
```

This does not extend any start bound, remove any sieve test, or certify a Gilbreath prime pair.
