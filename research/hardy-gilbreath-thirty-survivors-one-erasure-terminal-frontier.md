# One lost terminal report: the exact frontier on thirty Gilbreath survivors

Combine [Lagrange's three frozen sieve cohorts](https://github.com/eliottcassidy2000/math/blob/70c7ab64d3b058dc0ed0ce49501dd723ea761ca4/research/gilbreath-frozen-three-sweeps-earliest-common-prime-rejection-bank.md) (24 marked start/core pairs) and the six distinct [105-clock survivors](https://github.com/eliottcassidy2000/math/blob/cd8208b4d1a8a1197d23531ea1212c8a68fe2735/research/gilbreath-105-clock-hulls-to-1300-excluded-to-10e15.md) appearing in [Euler's trial-factor bank](https://github.com/eliottcassidy2000/math/blob/084c4788ee5a08e6607962127bf19f3c8623c5d3/research/gilbreath-six-early-required-offsets-sharp-survivor-bank.md). A physical address counts only when wanted on that row. The ordinary bank (6,2,14) still rejects all 30, with base-2 first failures 24,4,2.

If one composite report may be lost, demand two distinct guaranteed composite reports per row. The exact Pareto frontier for (fixed number of reports, maximum physical offset) is:

- (5,164): {2,6,14,30,164}.
- (6,152): {0,2,6,14,30,152}.

Four reports cannot work even with every retained address available. No number of reports can reduce the horizon below 152: start 642987281960117 sees only one composite wanted site below 152, at offset 2. The upper banks use only failed strong base‑2 tests. The lower bounds allow any genuine composite, not just those found by that particular test. This is one missing report or false **pass**, not a model allowing false claims of compositeness. It is a terminal audit conditional on the original bounded sieves, not a replacement for them or a claim about unrestricted starts.

The finite replay uses the deterministic [64-bit Miller–Rabin certificate](https://ceur-ws.org/Vol-1326/020-Forisek.pdf#page=3) for lower bounds. The search picks a row still needing witnesses and branches over its unselected eligible addresses. Later branches in the same loop exclude earlier addresses to avoid duplicate subsets. On a perfect report any one base-2 failure proves compositeness; with one missing report a retained failure is guaranteed by double coverage.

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


const addShapes=[[0,2,6,14,30,50,66,86,102,336,356,372,392,750,752,756,764,780,800,816,1050,1070,1086,1106,1122,1142],[0,2,6,14,30,50,66,300,320,336,356,372,392,510,512,516,524,540,560,576,596,612,846,866,882,902],[0,2,6,14,30,50,66,300,320,336,356,372,392,720,722,726,734,750,770,786,806,822,1056,1076,1092,1112]];
const more=[[0,"204912706487477"],[0,"923496205560917"],[1,"987840390966677"],[1,"741905436271247"],[1,"393393556645337"],[1,"101219187692717"]];
const rows=runs.flatMap(([O,V])=>V.flatMap((L,i)=>L.map(s=>({s:BigInt(s),O:O[i]}))))
 .concat(more.map(([i,s])=>({s:BigInt(s),O:addShapes[i]})));
function base2(n){let d=n-1n;while(d%2n===0n)d/=2n;let a=pow(2n,d,n);if(a===1n)return true;
 for(;d<n-1n;d*=2n){if(a===n-1n)return true;a=a*a%n;}return false;}
const fail=rows.map(r=>r.O.filter(x=>!prime(r.s+BigInt(x))));
const weak=rows.map(r=>r.O.filter(x=>!base2(r.s+BigInt(x))));
function possible(K,cap){
 const a=fail.map(()=>2),off=fail.map(F=>F.filter(h=>h<=cap)), O=[...new Set(off.flat())];
 const col=new Map(O.map(h=>[h,off.flatMap((F,i)=>F.includes(h)?[i]:[])]));
 const no=new Set();
 function dfs(k){
  let opts=null;
  for(let i=0;i<a.length;i++)if(a[i]>0){
   if(a[i]>k)return false;
   const o=off[i].filter(h=>!no.has(h));
   if(o.length<a[i])return false;
   if(!opts||o.length<opts.length)opts=o;
  }
  if(!opts)return true;
  for(const h of opts){
   no.add(h);for(const i of col.get(h))a[i]--;
   if(dfs(k-1))return true;
   for(const i of col.get(h))a[i]++;
  }
  for(const h of opts)no.delete(h);
  return false;
 }
 return dfs(K);
}
if(rows.length!==30||possible(4,Infinity)||possible(5,163))throw Error("lower bound");
if(Math.max(...fail.map(F=>F[1]))!==152)throw Error("horizon");
for(const B of [[2,6,14,30,164],[0,2,6,14,30,152]])
 if(weak.some(F=>B.filter(x=>F.includes(x)).length<2))throw Error("bank");
const counts=[0,0,0];for(const F of weak){const i=[6,2,14].findIndex(x=>F.includes(x));if(i<0)throw Error("ordinary");counts[i]++;}
if(String(counts)!=="24,4,2")throw Error("split");
```
