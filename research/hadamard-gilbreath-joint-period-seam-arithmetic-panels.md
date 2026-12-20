# One arithmetic panel for 191 coarse Gilbreath seam windows

Combine the [period-three census](https://github.com/eliottcassidy2000/math/blob/df8a475160dd3170f5763ca5601d0d3f2e62e0ca/research/gilbreath-three-phase-seams-optimal-coarse-prime-panel.md), the [19 period-four seams](https://github.com/eliottcassidy2000/math/blob/268b2530a21bbd023bb4ff31bb2df6642837dfe8/research/gauss-gilbreath-period-four-five-test-optimal-common-wheel.md), and the [mixed-period six/eight seams](https://github.com/eliottcassidy2000/math/blob/82aff53275d99d956d5cc6ed37faaad9c1801a31/research/erdos-gilbreath-mixed-period-dyadic-extinction-and-coarse-seams.md). Retain each endpoint pair, every gap band and every parity; impose no periodicity on the alternatives. Divisibility tests reject only proper multiples. The bands admit 409, 174, 13 and 2 false-apex completions in the four families (598 total).

**Nineteen shared primes are necessary and sufficient**, and the least possible largest test prime is **2593**. A panel attaining both bounds is:
```
3, 5, 7, 11, 13, 23, 29, 31, 37, 41, 43, 59, 67, 229, 313, 859, 1259, 1567, 2593
```
In particular adding 229 and 1259 to one minimum three-phase panel suffices. The union of the separately optimal period-three and period-four panels would keep a redundant 47. Nineteen witnesses have disjoint full rejection lists, and one has smallest possible rejecting prime 2593. There are 12 minimum panels respecting the height limit 2593; the solver counts 9,216 with no height cap.

**One missed test raises the exact minimum to 61 tests**. The least possible largest prime is then **6,521,833**. Any complete list of exactly two rejecting primes makes both mandatory; there are 46 distinct mandatory primes from such lists. Remove these from all remaining requirements. The replay exhibits twelve disjoint residual lists with total demand 15, so at least 46+15=61 tests are necessary. The same panel reaches the two bounds:
```
3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 59, 67, 107, 113, 173, 193, 223, 229, 313, 367, 383, 439, 859, 1259, 1567, 2137, 2153, 2593, 2791, 2857, 4751, 10723, 17903, 21871, 31541, 41911, 59659, 84913, 85439, 98869, 129671, 232003, 269749, 274187, 310867, 660503, 681997, 689629, 694391, 844523, 1503037, 1556371, 1704919, 2291801, 2433727, 3913093, 6521833
```
The false completion with full rejection list {3,6521833} both forces the largest prime and excludes tolerance of two missed distinct tests. The robust result uses Euler's [period-four robustness formulation](https://github.com/eliottcassidy2000/math/blob/efa553a7bfc8ae24164371cb82aa06cd7a12ec39/research/euler-gilbreath-period-four-one-lost-test-optimal-panel.md) for the joint corpus, rather than certifying the full rooted row 110.

## Replay

```js
function census(){
const M=2e7,F=new Uint16Array(M+1),P=[];
for(let p=3;p*p<=M;p+=2)if(!F[p])for(let j=p*p;j<=M;j+=2*p)if(!F[j])F[j]=p;
for(let p=3;p<=M;p+=2)if(!F[p])P.push(p);
const g=Uint16Array.from(P.slice(1),(p,i)=>(p-P[i])/2),index=new Map(P.map((p,i)=>[p,i]));
const seams=[];
function apex(g){const z=g.slice();for(let t=z.length-1;t>0;t--)for(let i=0;i<t;i++)z[i]=Math.abs(z[i+1]-z[i]);return z[0];}
function coreDies(w,max){for(let k=0;k<=max;k++){if(w.every(x=>!x))return true;w=w.map((x,i)=>Math.abs(x-w[(i+1)%w.length]));}return false;}
for(const m of [3,4,6,8]){
 const [l,h]=({3:[8,18],4:[10,11],6:[9,13],8:[16,16]})[m];
 for(let n=l;n<=h;n++)for(let i=0;i+n<=g.length;i++){
  if(g[i]===g[i+m]||g[i+n-1]===g[i+1+(n-2)%m])continue;
  let j=m+1;while(j<n-1&&g[i+j]===g[i+j-m])j++;
  if(j!==n-1)continue;
  if(m===3&&g[i+1]===g[i+2]&&g[i+2]===g[i+3])continue;
  if(m===6||m===8){
   const w=g.slice(i+1,i+1+m);let strict=true;
   for(let d=1;d<m;d++)if(m%d===0&&w.every((x,k)=>x===w[k%d])){strict=false;break;}
   if(!strict||!coreDies(w,n-3))continue;
  }
  if(apex(g.slice(i,i+n))===1)seams.push([m,P[i],P[i+n]]);
 }
}
const seam4=[25763,1453877,2266427,5056673,5238007,6728047,7562777,9743653,10266241,15434851,15769517,16783043,17727727,19334057,19508077,19565393,192547,932521,12646891];
const W=seams.filter(([m,a])=>m!==4||seam4.includes(a));
const bad=[];
function pf(x,set){while(F[x]){let p=F[x];set.add(p);while(x%p===0)x/=p;}if(x>1)set.add(x);}
for(const [m,a,b] of W){
 const orig=g.slice(index.get(a),index.get(b)),L=Array.from(orig,x=>x<3?x:x-((x-3)&2)),z=[];
 function rec(j,n){
  if(j===orig.length){if(n===b&&apex(z)!==1){const S=new Set();for(let k=0,p=a;k<z.length-1;k++){p+=2*z[k];if(F[p])pf(p,S);}if(!S.size)throw Error("bad all-prime");bad.push([m,a,b,z.slice(),[...S].sort((a,b)=>a-b)]);}return;}
  for(let v=L[j];v<=L[j]+2*(orig[j]>=3);v+=2)if(n+2*v<=b){z[j]=v;rec(j+1,n+2*v);}
 }
 rec(0,a);
}
return {W,bad};
}
function panels(Y,cap=Infinity){
 let keys=new Map();
 for(let i=0;i<Y.length;i++){
  const L=Y[i][4].filter(k=>k<=cap);
  keys.set(L.join(","),[L,i]);
 }
 const A=[...keys.values()].sort((a,b)=>a[0].length-b[0].length||b[0][0]-a[0][0]),M=[];
 for(const x of A)if(!M.some(y=>y[0].every(p=>x[0].includes(p))))M.push(x);
 function disjoint(B){
  const S=new Set(),ids=[];
  for(const [L,i] of B)if(L.every(x=>!S.has(x))){ids.push(i);for(const x of L)S.add(x);}
  return ids;
 }
 let best=Infinity,ans=[],nodes=0,witness=disjoint(M);
 function recurse(B,P){
  nodes++;
  if(!B.length){if(P.length<best){best=P.length;ans=[];}if(P.length===best)ans.push(P.slice().sort((a,b)=>a-b));return;}
  if(!B[0][0].length||P.length+disjoint(B).length>best)return;
  let freq={};for(const [L] of B)for(const p of L)freq[p]=(freq[p]??0)+1;
  for(const p of B[0][0].slice().sort((a,b)=>freq[b]-freq[a]||a-b))recurse(B.filter(([L])=>!L.includes(p)),[...P,p]);
 }
 recurse(M,[]);
 return {nodes,unique:keys.size,minimal:M.length,best,ans:[...new Map(ans.map(x=>[x.join(","),x])).values()],witness};
}
const {W,bad}=census();
const counts=[3,4,6,8].map(m=>[W.filter(w=>w[0]===m).length,bad.filter(w=>w[0]===m).length]);
if(JSON.stringify(counts)!=="[[162,409],[19,174],[9,13],[1,2]]")throw Error("census");
const ordinary=[3,5,7,11,13,23,29,31,37,41,43,59,67,229,313,859,1259,1567,2593];
const narrow=panels(bad,2593),wide=panels(bad);
if(narrow.best!==19||narrow.ans.length!==12||wide.best!==19||wide.ans.length!==9216)throw Error("panel census");
const witness=[155,156,60,193,508,178,50,13,32,59,376,19,15,230,80,34,288,252,416];
const ls=witness.flatMap(i=>bad[i][4]);
if(witness.length!==19||new Set(ls).size!==ls.length||Math.max(...bad.map(b=>b[4][0]))!==2593)throw Error("ordinary lower");
const forced=new Set(bad.filter(b=>b[4].length===2).flatMap(b=>b[4]));
if(forced.size!==46||!bad.some(b=>b[4].join(",")==="3,6521833"))throw Error("must-run tests");
const blocks=[252,288,416,146,197,302,327,411,549,586,362,166].map(i=>bad[i][4]);
const flattened=blocks.flatMap(list=>list.filter(x=>!forced.has(x)));
if(new Set(flattened).size!==flattened.length||
   blocks.reduce((s,list)=>s+2-list.filter(x=>forced.has(x)).length,0)!==15)throw Error("robust lower");
const robust=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,59,67,107,113,173,193,223,229,313,367,383,439,859,1259,1567,2137,2153,2593,2791,2857,4751,10723,17903,21871,31541,41911,59659,84913,85439,98869,129671,232003,269749,274187,310867,660503,681997,689629,694391,844523,1503037,1556371,1704919,2291801,2433727,3913093,6521833];
if(robust.length!==61||Math.max(...robust)!==6521833||
   bad.some(b=>b[4].filter(x=>robust.includes(x)).length<2)||
   bad.some(b=>!b[4].some(x=>ordinary.includes(x))))throw Error("upper certificate");
```
